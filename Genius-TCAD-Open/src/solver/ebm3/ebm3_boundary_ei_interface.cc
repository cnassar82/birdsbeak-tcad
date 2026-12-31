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


#include "simulation_system.h"
#include "conductor_region.h"
#include "insulator_region.h"
#include "boundary_condition_ei.h"
#include "petsc_utils.h"

using PhysicalUnit::kb;
using PhysicalUnit::e;


///////////////////////////////////////////////////////////////////////
//----------------Function and Jacobian evaluate---------------------//
///////////////////////////////////////////////////////////////////////


/*---------------------------------------------------------------------
 * do pre-process to function evaluation for EBM3 solver
 */
void ElectrodeInsulatorInterfaceBC::EBM3_Function_Preprocess(PetscScalar *,Vec, std::vector<PetscInt> &src_row,
    std::vector<PetscInt> &dst_row, std::vector<PetscInt> &clear_row)
{
  // search for all the node with this boundary type
  BoundaryCondition::const_node_iterator node_it = nodes_begin();
  BoundaryCondition::const_node_iterator end_it = nodes_end();
  for(; node_it!=end_it; ++node_it )
  {
    // skip node not belongs to this processor
    if( (*node_it)->processor_id()!=Genius::processor_id() ) continue;

    // buffer for saving regions and fvm_nodes this *node_it involves
    std::vector<const SimulationRegion *> regions;
    std::vector<const FVM_Node *> fvm_nodes;

    // search all the fvm_node which has *node_it as root node, these fvm_nodes have the same location in geometry,
    // but belong to different regions in logic.
    BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin(*node_it);
    BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end(*node_it);
    for(unsigned int i=0 ; rnode_it!=end_rnode_it; ++i, ++rnode_it  )
    {
      regions.push_back( (*rnode_it).second.first );
      fvm_nodes.push_back( (*rnode_it).second.second );

      switch ( regions[i]->type() )
      {
        // Electrode-Insulator interface at Insulator side
        case InsulatorRegion:
        {
          clear_row.push_back(fvm_nodes[i]->global_offset()+0);
          if(regions[i]->get_advanced_model()->enable_Tl())
            clear_row.push_back(fvm_nodes[i]->global_offset()+1);
          break;
        }
          // Electrode-Insulator interface at Conductor side
        case MetalRegion:
        case ElectrodeRegion:
        {
          // the heat of every insulator here goes to the metal. Not its electric flux, as in DDML1: that ends on the metal's surface
          // charge, and in the metal's own equation it would make a dielectric of it, with a voltage drop inside
          for(unsigned int k=0; k<i; ++k)
          {
            if( regions[k]->type() != InsulatorRegion ) continue;
            if(regions[i]->get_advanced_model()->enable_Tl())
            {
              src_row.push_back(fvm_nodes[k]->global_offset()+1);
              dst_row.push_back(fvm_nodes[i]->global_offset()+1);
            }
          }
          break;
        }
        case VacuumRegion:
          break;

          default: genius_error(); //we should never reach here
      }
    }
  }
}


/*---------------------------------------------------------------------
 * build function and its jacobian for EBM3 solver
 */
void ElectrodeInsulatorInterfaceBC::EBM3_Function(PetscScalar * x, Vec f, InsertMode &add_value_flag)
{
  // Electrode-Insulator interface is processed here

  // note, we will use ADD_VALUES to set values of vec f
  // if the previous operator is not ADD_VALUES, we should assembly the vec
  if( (add_value_flag != ADD_VALUES) && (add_value_flag != NOT_SET_VALUES) )
  {
    VecAssemblyBegin(f);
    VecAssemblyEnd(f);
  }

  // buffer for Vec location
  std::vector<PetscInt> iy;

  // buffer for Vec value
  std::vector<PetscScalar> y_new;

  // search for all the node with this boundary type
  BoundaryCondition::const_node_iterator node_it = nodes_begin();
  BoundaryCondition::const_node_iterator end_it = nodes_end();
  for(; node_it!=end_it; ++node_it )
  {

    // skip node not belongs to this processor
    if( (*node_it)->processor_id()!=Genius::processor_id() ) continue;

    // buffer for saving regions and fvm_nodes this *node_it involves
    std::vector<const SimulationRegion *> regions;
    std::vector<const FVM_Node *> fvm_nodes;

    // search all the fvm_node which has *node_it as root node, these fvm_nodes have the same location in geometry,
    // but belong to different regions in logic.
    BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin(*node_it);
    BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end(*node_it);
    for(unsigned int i=0 ; rnode_it!=end_rnode_it; ++i, ++rnode_it  )
    {
      regions.push_back( (*rnode_it).second.first );
      fvm_nodes.push_back( (*rnode_it).second.second );

      switch ( regions[i]->type() )
      {
        // Electrode-Insulator interface at Insulator side
        case InsulatorRegion:
        {
          // the node of the metal; other insulators may meet here too
          const FVM_Node * ghost_fvm_node = conductor_fvm_node(*node_it);


          // the governing equation of this fvm node

          PetscScalar V = x[fvm_nodes[i]->local_offset()+0]; // psi of this node


          // since the region is sorted, we know region[0] is Insulator region
          // as a result, x[fvm_nodes[0]->local_offset()] is psi for Insulator region
          // and x[ghost_fvm_node->local_offset()] is psi for corresponding conductor region
          PetscScalar V_elec = x[ghost_fvm_node->local_offset()+0];


          // the psi of this node is equal to corresponding psi of conductor node
          // since psi should be continuous for the interface
          PetscScalar ff1 = V - V_elec;
          // record the source row
          iy.push_back(fvm_nodes[i]->global_offset()+0);
          y_new.push_back(ff1);

          if(regions[i]->get_advanced_model()->enable_Tl())
          {
            PetscScalar T = x[fvm_nodes[i]->local_offset()+1]; // T of this node
            PetscScalar T_elec = x[ghost_fvm_node->local_offset()+1];
            // the T of this node is equal to corresponding T of conductor node
            // by assuming no heat resistance between 2 region
            PetscScalar ff2 = T - T_elec;
            // record the source row
            iy.push_back(fvm_nodes[i]->global_offset()+1);
            y_new.push_back(ff2);
          }
          break;
        }
        // Electrode-Insulator interface at Conductor side
        case MetalRegion:
        case ElectrodeRegion:
        {
          break;
        }
        case VacuumRegion:
          break;
          default: genius_error(); //we should never reach here
      }
    }

  }

  // do insert here
  if( iy.size() )
    VecSetValues(f, iy.size(), &(iy[0]), &(y_new[0]), ADD_VALUES);

  add_value_flag = ADD_VALUES;
}








/*---------------------------------------------------------------------
 * do pre-process to jacobian matrix for EBM3 solver
 */
void ElectrodeInsulatorInterfaceBC::EBM3_Jacobian_Preprocess(PetscScalar * ,SparseMatrix<PetscScalar> *jac, std::vector<PetscInt> &src_row,
    std::vector<PetscInt> &dst_row, std::vector<PetscInt> &clear_row)
{
 // search for all the node with this boundary type
  BoundaryCondition::const_node_iterator node_it = nodes_begin();
  BoundaryCondition::const_node_iterator end_it = nodes_end();
  for(; node_it!=end_it; ++node_it )
  {
    // skip node not belongs to this processor
    if( (*node_it)->processor_id()!=Genius::processor_id() ) continue;

    // buffer for saving regions and fvm_nodes this *node_it involves
    std::vector<const SimulationRegion *> regions;
    std::vector<const FVM_Node *> fvm_nodes;

    // search all the fvm_node which has *node_it as root node, these fvm_nodes have the same location in geometry,
    // but belong to different regions in logic.
    BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin(*node_it);
    BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end(*node_it);
    for(unsigned int i=0 ; rnode_it!=end_rnode_it; ++i, ++rnode_it  )
    {
      regions.push_back( (*rnode_it).second.first );
      fvm_nodes.push_back( (*rnode_it).second.second );

      switch ( regions[i]->type() )
      {
        // Electrode-Insulator interface at Insulator side
        case InsulatorRegion:
        {
          clear_row.push_back(fvm_nodes[i]->global_offset()+0);
          if(regions[i]->get_advanced_model()->enable_Tl())
            clear_row.push_back(fvm_nodes[i]->global_offset()+1);
          break;
        }
          // Electrode-Insulator interface at Conductor side
        case MetalRegion:
        case ElectrodeRegion:
        {
          // the heat of every insulator here goes to the metal. Not its electric flux, as in DDML1: that ends on the metal's surface
          // charge, and in the metal's own equation it would make a dielectric of it, with a voltage drop inside
          for(unsigned int k=0; k<i; ++k)
          {
            if( regions[k]->type() != InsulatorRegion ) continue;
            if(regions[i]->get_advanced_model()->enable_Tl())
            {
              src_row.push_back(fvm_nodes[k]->global_offset()+1);
              dst_row.push_back(fvm_nodes[i]->global_offset()+1);
            }
          }
          break;
        }
        case VacuumRegion:
          break;

          default: genius_error(); //we should never reach here
      }
    }
  }
}



/*---------------------------------------------------------------------
 * build function and its jacobian for EBM3 solver
 */
void ElectrodeInsulatorInterfaceBC::EBM3_Jacobian(PetscScalar * x, SparseMatrix<PetscScalar> *jac, InsertMode &add_value_flag)
{
  // after that, set new Jacobian entrance to source rows
  BoundaryCondition::const_node_iterator node_it = nodes_begin();
  BoundaryCondition::const_node_iterator end_it = nodes_end();
  for(node_it = nodes_begin(); node_it!=end_it; ++node_it )
  {
    // skip node not belongs to this processor
    if( (*node_it)->processor_id()!=Genius::processor_id() ) continue;

    // buffer for saving regions and fvm_nodes this *node_it involves
    std::vector<const SimulationRegion *> regions;
    std::vector<const FVM_Node *> fvm_nodes;

    // search all the fvm_node which has *node_it as root node, these fvm_nodes have the same location in geometry,
    // but belong to different regions in logic.
    BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin(*node_it);
    BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end(*node_it);
    for(unsigned int i=0 ; rnode_it!=end_rnode_it; ++i, ++rnode_it  )
    {
      regions.push_back( (*rnode_it).second.first );
      fvm_nodes.push_back( (*rnode_it).second.second );

      switch ( regions[i]->type() )
      {
        // Insulator-Semiconductor interface at Insulator side, we should add the rows to semiconductor region
        case InsulatorRegion:
        {

          //the indepedent variable number, we need 2 here.
          adtl::AutoDScalar::numdir=2;

          // the node of the metal; other insulators may meet here too
          const FVM_Node * ghost_fvm_node = conductor_fvm_node(*node_it);

          genius_assert(fvm_nodes[i]->root_node()->processor_id() == ghost_fvm_node->root_node()->processor_id() );

          // psi of this node
          AutoDScalar  V = x[fvm_nodes[i]->local_offset()]; V.setADValue(0,1.0);

          // since the region is sorted, we know region[0] is Insulator region
          // as a result, x[fvm_nodes[0]->local_offset()] is psi for Insulator region
          // and x[ghost_fvm_node->local_offset()] is psi for corresponding conductor region
          AutoDScalar V_elec = x[ghost_fvm_node->local_offset()]; V_elec.setADValue(1,1.0);

          // the psi of this node is equal to corresponding psi of conductor node
          // since psi should be continuous for the interface
          AutoDScalar ff1 = V - V_elec;

          // set Jacobian of governing equation ff
          jac->add( fvm_nodes[i]->global_offset(),  fvm_nodes[i]->global_offset(),  ff1.getADValue(0) );
          jac->add( fvm_nodes[i]->global_offset(),  ghost_fvm_node->global_offset(),  ff1.getADValue(1) );

          if(regions[i]->get_advanced_model()->enable_Tl())
          {
            // T of this node
            AutoDScalar  T = x[fvm_nodes[i]->local_offset()+1]; T.setADValue(0,1.0);

            // T for corresponding conductor region
            AutoDScalar  T_elec = x[ghost_fvm_node->local_offset()+1]; T_elec.setADValue(1,1.0);

            // the T of this node is equal to corresponding T of conductor node
            // we assuming T is continuous for the interface
            AutoDScalar ff2 = T - T_elec;

            // set Jacobian of governing equation ff2
            jac->add( fvm_nodes[i]->global_offset()+1,  fvm_nodes[i]->global_offset()+1,  ff2.getADValue(0) );
            jac->add( fvm_nodes[i]->global_offset()+1,  ghost_fvm_node->global_offset()+1,  ff2.getADValue(1) );
          }
          break;

        }
        // Electrode-Insulator interface at Conductor side
        case MetalRegion:
        case ElectrodeRegion:
        {
          //do nothing
          break;
        }
        case VacuumRegion:
          break;
          default: genius_error(); //we should never reach here
      }
    }

  }

  // the last operator is ADD_VALUES
  add_value_flag = ADD_VALUES;
}

