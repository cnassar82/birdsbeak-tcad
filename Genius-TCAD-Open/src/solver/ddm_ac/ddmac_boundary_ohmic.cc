/********************************************************************************/
/*     888888    888888888   88     888  88888   888      888    88888888       */
/*   8       8   8           8 8     8     8      8        8    8               */
/*  8            8           8  8    8     8      8        8    8               */
/*  8            888888888   8   8   8     8      8        8     8888888        */
/*  8      8888  8           8    8  8     8      8        8            8       */
/*   8       8   8           8     8 8     8      8        8            8       */
/*     888888    888888888  888     88   88888     88888888     88888888        */
/*                                                                              */
/*       A Three-Dimensional General Purpose Semiconductor Simulator.           */
/*                                                                              */
/*                                                                              */
/*  Copyright (C) 2007-2008                                                     */
/*  Cogenda Pte Ltd                                                             */
/*                                                                              */
/*  Please contact Cogenda Pte Ltd for license information                      */
/*                                                                              */
/*  Author: Gong Ding   gdiso@ustc.edu                                          */
/*                                                                              */
/********************************************************************************/


// C++ includes
#include <numeric>

#include "ddm_ac/ddmac_utils.h"
#include "asinh.hpp" // for asinh

// Local includes
#include "simulation_system.h"
#include "semiconductor_region.h"
#include "conductor_region.h"
#include "insulator_region.h"
#include "boundary_condition_ohmic.h"
#include "parallel.h"
#include "mathfunc.h"
#include "petsc_utils.h"

using PhysicalUnit::kb;
using PhysicalUnit::e;





/*---------------------------------------------------------------------
 * build AC matrix for DDMAC solver
 */
void OhmicContactBC::DDMAC_Fill_Matrix_Vector( Mat A, Vec b, const Mat J, const PetscScalar omega, InsertMode & add_value_flag )
{
  // the DDM AC matrix of Ohmic boundary condition is processed here

  // for AC scan, the electrode should always be voltage driven
  assert (this->ext_circuit()->is_voltage_driven());

  PetscInt bc_global_offset_re = this->global_offset();
  PetscInt bc_global_offset_im = this->global_offset()+1;

  const PetscScalar Heat_Transfer = this->scalar("heat.transfer");

  // impedance at frequency omega
  std::complex <PetscScalar> j(0.0, 1.0);

  // for 2D mesh, z_width() is the device dimension in Z direction; for 3D mesh, z_width() is 1.0
  PetscScalar current_scale = this->z_width();


  // we set Jacobian entries for ohmic boundary condition
  BoundaryCondition::const_node_iterator node_it;
  BoundaryCondition::const_node_iterator end_it = nodes_end();
  for(node_it = nodes_begin(); node_it!=end_it; ++node_it )
  {
    // skip node not belongs to this processor
    if( (*node_it)->processor_id()!=Genius::processor_id() ) continue;

    std::vector<const SimulationRegion *> regions;
    std::vector<const FVM_Node *> fvm_nodes;

    // search all the fvm_node which has *node_it as root node
    BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin(*node_it);
    BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end(*node_it);
    for(unsigned int i=0 ; rnode_it!=end_rnode_it; ++i, ++rnode_it  )
    {
      regions.push_back( (*rnode_it).second.first );
      fvm_nodes.push_back( (*rnode_it).second.second );

      const FVM_NodeData * node_data = fvm_nodes[i]->node_data();

      switch ( regions[i]->type() )
      {
          // Semiconductor Region of course owns OhmicContactBC
          case SemiconductorRegion:
          {
            // semiconductor region should be the first region

            const SemiconductorSimulationRegion * semi_region = dynamic_cast<const SemiconductorSimulationRegion *>(regions[i]);

            // find the node variable offset
            unsigned int n_node_var      = semi_region->ebm_n_variables();
            unsigned int node_psi_offset = semi_region->ebm_variable_offset(POTENTIAL);
            unsigned int node_n_offset   = semi_region->ebm_variable_offset(ELECTRON);
            unsigned int node_p_offset   = semi_region->ebm_variable_offset(HOLE);
            unsigned int node_Tl_offset  = semi_region->ebm_variable_offset(TEMPERATURE);
            unsigned int node_Tn_offset  = semi_region->ebm_variable_offset(E_TEMP);
            unsigned int node_Tp_offset  = semi_region->ebm_variable_offset(H_TEMP);

            //the indepedent variable number, we only need n_node_var plus electrode potential here.
            adtl::AutoDScalar::numdir = n_node_var + 1;
            //synchronize with material database
            semi_region->material()->set_ad_num(adtl::AutoDScalar::numdir);
            semi_region->material()->mapping(fvm_nodes[i]->root_node(), node_data, SolverSpecify::clock);

            AutoDScalar V = node_data->psi();  V.setADValue(node_psi_offset, 1.0);  // psi of this node
            AutoDScalar n = node_data->n();    n.setADValue(node_n_offset, 1.0);  // electron density
            AutoDScalar p = node_data->p();    p.setADValue(node_p_offset, 1.0);  // hole density

            AutoDScalar T  =  T_external();
            AutoDScalar Tn =  T_external();
            AutoDScalar Tp =  T_external();

            // lattice temperature if required
            if(semi_region->get_advanced_model()->enable_Tl())
            {
              T =  node_data->T();
              T.setADValue(node_Tl_offset, 1.0);
            }

            // electron temperature if required
            if(semi_region->get_advanced_model()->enable_Tn())
            {
              AutoDScalar nTn = node_data->n()*node_data->Tn();
              nTn.setADValue(node_Tn_offset, 1.0);
              Tn = nTn/n;
            }

            // hole temperature if required
            if(semi_region->get_advanced_model()->enable_Tp())
            {
              AutoDScalar pTp = node_data->p()*node_data->Tp();
              pTp.setADValue(node_Tp_offset, 1.0);
              Tp = pTp/p;
            }

            // the electrode potential in current iteration
            genius_assert( local_offset()!=invalid_uint );
            // the matrix is the derivative at the DC solution
            AutoDScalar Ve = this->ext_circuit()->potential();           Ve.setADValue(n_node_var, 1.0);

            // the insert position
            std::vector<PetscInt> row_re, col_re;
            std::vector<PetscInt> row_im, col_im;
            for(unsigned int nv=0; nv<n_node_var; ++nv)
            {
              row_re.push_back(fvm_nodes[i]->global_offset() + nv);
              row_im.push_back(fvm_nodes[i]->global_offset() + n_node_var + nv);
            }

            col_re = row_re;
            col_im = row_im;

            col_re.push_back(bc_global_offset_re);
            col_im.push_back(bc_global_offset_im);

            AutoDScalar nie = semi_region->material()->band->nie(p, n, T);
            AutoDScalar Nc  = semi_region->material()->band->Nc(T);
            AutoDScalar Nv  = semi_region->material()->band->Nv(T);
            AutoDScalar Eg  = semi_region->material()->band->Eg(T);


            //governing equation of pis/n/p for Ohmic contact boundary
            AutoDScalar ff1,ff2,ff3;
            if(semi_region->get_advanced_model()->Fermi) //Fermi
            {
              // same equations as in the DC solver
              AutoDScalar Ec =  -(e*V + node_data->affinity() + semi_region->material()->band->EgNarrowToEc(p, n, T));
              AutoDScalar Ev =  -(e*V + node_data->affinity() + Eg - semi_region->material()->band->EgNarrowToEv(p, n, T));

              AutoDScalar gap  = (Ec-Ev)/kb/T;
              AutoDScalar etan = neutral_fermi_level(node_data->Net_doping(), Nc, Nv, gap);
              AutoDScalar etap = -etan-gap;

              ff1 =  -1.0*(Ec+kb*T*etan)/e - Ve;
              ff2 =  n - Nc*fermi_half(etan);
              ff3 =  p - Nv*fermi_half(etap);
            }
            else //Boltzmann
            {

              ff1 = V - kb*T/e*adtl::asinh(node_data->Net_doping()/(2*nie))
                    + Eg/(2*e)
                    + kb*T*log(Nc/Nv)/(2*e)
                    + node_data->affinity()/e
                    - Ve;

              AutoDScalar  electron_density;
              AutoDScalar  hole_density;
              PetscScalar  net_dpoing = node_data->Net_doping();
              if( net_dpoing <0 )   //p-type
              {
                hole_density = (-net_dpoing + sqrt(net_dpoing*net_dpoing + 4*nie*nie))/2.0;
                electron_density = nie*nie/hole_density;
              }
              else                               //n-type
              {
                electron_density = (net_dpoing + sqrt(net_dpoing*net_dpoing + 4*nie*nie))/2.0;
                hole_density = nie*nie/electron_density;
              }

              ff2 =  n - electron_density;  //governing equation for electron density
              ff3 =  p - hole_density;      //governing equation for hole density
            }

            // set Jacobian of governing equations of psi/n/p
            MatSetValues(A, 1, &row_re[node_psi_offset], col_re.size(), &col_re[0], ff1.getADValue(), ADD_VALUES);
            MatSetValues(A, 1, &row_im[node_psi_offset], col_im.size(), &col_im[0], ff1.getADValue(), ADD_VALUES);

            MatSetValues(A, 1, &row_re[node_n_offset],   col_re.size(), &col_re[0], ff2.getADValue(), ADD_VALUES);
            MatSetValues(A, 1, &row_im[node_n_offset],   col_im.size(), &col_im[0], ff2.getADValue(), ADD_VALUES);

            MatSetValues(A, 1, &row_re[node_p_offset],   col_re.size(), &col_re[0], ff3.getADValue(), ADD_VALUES);
            MatSetValues(A, 1, &row_im[node_p_offset],   col_im.size(), &col_im[0], ff3.getADValue(), ADD_VALUES);


            //governing equation of T
            if(regions[i]->get_advanced_model()->enable_Tl())
            {
              // fill A with J
              regions[i]->DDMAC_Fill_Nodal_Matrix_Vector(fvm_nodes[0], TEMPERATURE, A, b, J, omega, add_value_flag);

              // heat of the carriers that arrive at the contact
              const OhmicContactHeat::Layout l = OhmicContactHeat::Layout::ebm3(regions[i]);
              PetscScalar dEg_dT;
              const OhmicContactHeat::Energy energy = contact_energy(fvm_nodes[i], regions[i], l, V.getValue(), Ve.getValue(), T.getValue(), dEg_dT);
              DDMAC::add_row(J, row_re[l.n], row_im[l.n], A, row_re[l.Tl], row_im[l.Tl], energy.n);
              DDMAC::add_row(J, row_re[l.p], row_im[l.p], A, row_re[l.Tl], row_im[l.Tl], energy.p);
              if( l.Tn >= 0 ) DDMAC::add_row(J, row_re[l.Tn], row_im[l.Tn], A, row_re[l.Tl], row_im[l.Tl], 1.0);
              if( l.Tp >= 0 ) DDMAC::add_row(J, row_re[l.Tp], row_im[l.Tp], A, row_re[l.Tl], row_im[l.Tl], 1.0);
              const OhmicContactHeat::Flow in = _contact_heat.flow(fvm_nodes[i]);
              adtl::AutoDScalar::numdir = n_node_var + 1;
              semi_region->material()->set_ad_num(adtl::AutoDScalar::numdir);
              const AutoDScalar fQ = e*(in.n - in.p)*(Ve - V) + OhmicContactHeat::temperature_slope(l, in, dEg_dT)*T;
              MatSetValues(A, 1, &row_re[node_Tl_offset], col_re.size(), &col_re[0], fQ.getADValue(),  ADD_VALUES);
              MatSetValues(A, 1, &row_im[node_Tl_offset], col_im.size(), &col_im[0], fQ.getADValue(),  ADD_VALUES);
            }

            // if this ohmic bc is external boundary, set heat flux here
            if(regions[i]->get_advanced_model()->enable_Tl() && (node_on_boundary(*node_it) || has_associated_region(*node_it, VacuumRegion)) )
            {
              PetscScalar S  = cooled_area(fvm_nodes[i]);
              AutoDScalar fT = Heat_Transfer*(T_external()-T)*S;
              MatSetValues(A, 1, &row_re[node_Tl_offset], col_re.size(), &col_re[0], fT.getADValue(),  ADD_VALUES);
              MatSetValues(A, 1, &row_im[node_Tl_offset], col_im.size(), &col_im[0], fT.getADValue(),  ADD_VALUES);
            }

            // electron temperature if required
            if(regions[i]->get_advanced_model()->enable_Tn())
            {
              AutoDScalar fTn = (n*(Tn - T));
              MatSetValues(A, 1, &row_re[node_Tn_offset], col_re.size(), &col_re[0], fTn.getADValue(),  ADD_VALUES);
              MatSetValues(A, 1, &row_im[node_Tn_offset], col_im.size(), &col_im[0], fTn.getADValue(),  ADD_VALUES);
            }

            // hole temperature if required
            if(regions[i]->get_advanced_model()->enable_Tp())
            {
              AutoDScalar fTp = (p*(Tp - T));
              MatSetValues(A, 1, &row_re[node_Tp_offset], col_re.size(), &col_re[0], fTp.getADValue(),  ADD_VALUES);
              MatSetValues(A, 1, &row_im[node_Tp_offset], col_im.size(), &col_im[0], fTp.getADValue(),  ADD_VALUES);
            }

            break;
          }
          // insulator region. if a corner where semiconductor region, insulator region and  conductor region meet.
          // the boundary for the corner point may be Ohmic.
          case InsulatorRegion:
          // conductor region which has an interface with OhmicContact boundary to semiconductor region
          case MetalRegion:
          case ElectrodeRegion:
          {

            //let psi and T of node in this region equal to psi(T) of node in the insulator region
            regions[i]->DDMAC_Force_equal(fvm_nodes[i], POTENTIAL, A, add_value_flag, regions[0], fvm_nodes[0]);

            // the T of this node is equal to corresponding T of insulator node
            if(regions[i]->get_advanced_model()->enable_Tl())
            {
              regions[i]->DDMAC_Fill_Nodal_Matrix_Vector(fvm_nodes[i], TEMPERATURE, A, b, J, omega, add_value_flag, regions[0], fvm_nodes[0]);
              regions[i]->DDMAC_Force_equal(fvm_nodes[i], TEMPERATURE, A, add_value_flag, regions[0], fvm_nodes[0]);
            }


            break;
          }
          case VacuumRegion:
          break;
          default: genius_error(); //we should never reach here
      }
    }

  }


  // the extra equation of ohmic boundary
  // For ac scan
  //
  //          _____  (Z1)          Ve
  //    -----|_____|----/\/\/\/\-------> to ohmic electrode (Ve, I)
  //    |       R          L       |
  //   Vac                      C === (Y2)
  //    |__________________________|
  //           GND
  //

  // we should set matrix entries related with obmic electrode current
  // which is required by external electrode circuit
  {
    const std::complex<PetscScalar> scale = ext_circuit()->mna_ac_scaling(omega)*current_scale;

    BoundaryCondition::const_node_iterator node_it;
    BoundaryCondition::const_node_iterator end_it = nodes_end();
    for(node_it = nodes_begin(); node_it!=end_it; ++node_it )
    {
      // only process nodes belong to this processor
      if( (*node_it)->processor_id() != Genius::processor_id() ) continue;

      // search all the fvm_node which has *node_it as root node, these fvm_nodes have the same location in geometry,
      // but belong to different regions in logic.
      BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin(*node_it);
      BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end(*node_it);
      for(; rnode_it!=end_rnode_it; ++rnode_it  )
      {
        const SimulationRegion * region = (*rnode_it).second.first;
        const FVM_Node *  fvm_node = (*rnode_it).second.second;

        switch( region->type() )
        {
          case SemiconductorRegion:
          {
            // conduction current: electron flux minus hole flux
            const PetscInt row_re = fvm_node->global_offset(), row_im = row_re + region->ebm_n_variables();
            const PetscInt n = region->ebm_variable_offset(ELECTRON), p = region->ebm_variable_offset(HOLE);
            DDMAC::add_row(J, row_re+n, row_im+n, A, bc_global_offset_re, bc_global_offset_im,  scale);
            DDMAC::add_row(J, row_re+p, row_im+p, A, bc_global_offset_re, bc_global_offset_im, -scale);
          }
          // displacement current, in every region with Poisson's equation: a contact's edge also lies in the oxide
          case InsulatorRegion:
          case ElectrodeRegion:
            DDMAC::add_electric_flux(A, bc_global_offset_re, bc_global_offset_im, region, fvm_node, j*omega*scale);
            break;
          default: break;
        }
      }
    }
  }


  if(Genius::is_last_processor())
  {
    // here we process the external circuit, we do not use AD here

    std::complex <PetscScalar> K = this->ext_circuit()->mna_ac_jacobian(omega);

    MatSetValue(A, bc_global_offset_re, bc_global_offset_re,  K.real(), ADD_VALUES);
    MatSetValue(A, bc_global_offset_re, bc_global_offset_im, -K.imag(), ADD_VALUES);
    MatSetValue(A, bc_global_offset_im, bc_global_offset_re,  K.imag(), ADD_VALUES);
    MatSetValue(A, bc_global_offset_im, bc_global_offset_im,  K.real(), ADD_VALUES);

    VecSetValue(b, bc_global_offset_re, this->ext_circuit()->Vac(), ADD_VALUES);
    VecSetValue(b, bc_global_offset_im, 0.0, ADD_VALUES);
  }

  // the last operator is ADD_VALUES
  add_value_flag = ADD_VALUES;

}


void OhmicContactBC::DDMAC_Update_Solution(const PetscScalar * lxx, const PetscScalar * lJx, const PetscScalar omega)
{

  std::complex<PetscScalar> Iac(0.0, 0.0);
  std::complex<PetscScalar> j(0.0, 1.0);


  // for 2D mesh, system().z_width() is the device dimension in Z direction; for 3D mesh, system().z_width() is 1.0
  std::complex<PetscScalar> current_scale = system().z_width();

  BoundaryCondition::const_node_iterator node_it;
  BoundaryCondition::const_node_iterator end_it = nodes_end();
  for(node_it = nodes_begin(); node_it!=end_it; ++node_it )
  {
    // skip node not belongs to this processor
    if( (*node_it)->processor_id()!=Genius::processor_id() ) continue;

    // search all the fvm_node which has *node_it as root node, these fvm_nodes have the same location in geometry,
    // but belong to different regions in logic.
    BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin(*node_it);
    BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end(*node_it);
    for(; rnode_it!=end_rnode_it; ++rnode_it  )
    {
      const SimulationRegion * region = (*rnode_it).second.first;
      const FVM_Node *  fvm_node = (*rnode_it).second.second;

      switch( region->type() )
      {
        case SemiconductorRegion:
        {
          const PetscScalar * flux_re = lJx + fvm_node->local_offset(), * flux_im = flux_re + region->ebm_n_variables();
          const unsigned int n = region->ebm_variable_offset(ELECTRON), p = region->ebm_variable_offset(HOLE);
          Iac += std::complex<PetscScalar>(flux_re[n]-flux_re[p], flux_im[n]-flux_im[p])*current_scale;
        }
        case InsulatorRegion:
        case ElectrodeRegion:
          Iac += DDMAC::electric_flux(lxx, region, fvm_node)*j*omega*current_scale;
          break;
        default: break;
      }
    }
  }

  Parallel::sum(Iac);

  this->ext_circuit()->current_ac() = Iac;
  this->ext_circuit()->potential_ac() = std::complex<PetscScalar>(lxx[this->local_offset()], lxx[this->local_offset()+1]);
}

