// Displacement current that reaches a contact's metal through the insulators beside it (Open_TCAD addition, 2026-12-31).
//
// A contact's own code sums the current of its semiconductor nodes. In a transient its metal also takes the displacement
// current of the oxide it touches: the gate's field that ends on the source and drain metal, or on the metal over a thick
// oxide. Without it the terminal currents do not add up to zero, and Cgd of the metal is missing. (The AC solver has it in
// DDMAC::add_electric_flux and DDMACSolver, with the same nodes; gate contacts and resistive metal have it in their own code.)

#include <map>
#include <set>
#include <vector>

#include "boundary_condition_collector.h"
#include "ddm_solver.h"
#include "insulator_displacement.h"
#include "electrical_source.h"
#include "simulation_region.h"
#include "simulation_system.h"
#include "sparse_matrix.h"

namespace
{
  typedef BoundaryCondition::const_node_iterator NodeIt;
  typedef BoundaryCondition::const_region_node_iterator RegionIt;

  /// insulator nodes of a boundary on this processor (with `metal`: only those next to one of its electrode regions)
  void insulator_nodes(const BoundaryCondition * bc, const std::set<const SimulationRegion *> * metal, std::vector<const FVM_Node *> & nodes)
  {
    for(NodeIt it = bc->nodes_begin(); it != bc->nodes_end(); ++it)
    {
      if( (*it)->processor_id() != Genius::processor_id() ) continue;
      bool own = (metal == NULL);
      for(RegionIt r = bc->region_node_begin(*it); !own && r != bc->region_node_end(*it); ++r)
        own = metal->count((*r).second.first);
      if( !own ) continue;
      for(RegionIt r = bc->region_node_begin(*it); r != bc->region_node_end(*it); ++r)
        if( (*r).second.first->type() == InsulatorRegion ) nodes.push_back((*r).second.second);
    }
  }


  std::set<const SimulationRegion *> electrode_regions(const BoundaryCondition * bc)
  {
    std::set<const SimulationRegion *> regions;
    for(NodeIt it = bc->nodes_begin(); it != bc->nodes_end(); ++it)
      for(RegionIt r = bc->region_node_begin(*it); r != bc->region_node_end(*it); ++r)
        if( (*r).second.first->type() == ElectrodeRegion ) regions.insert((*r).second.first);
    return regions;
  }


  /// the present time step's weight of (V - V_nb) in its time derivative; `past` is the part known from the last steps
  PetscScalar time_derivative(const FVM_NodeData * a, const FVM_NodeData * b, PetscScalar & past)
  {
    using namespace SolverSpecify;
    if( TS_type == BDF2 && BDF2_LowerOrder == false )
    {
      const PetscScalar r = dt_last/(dt_last + dt), h = dt_last + dt;
      past = ( - 1.0/(r*(1-r))*(a->psi() - b->psi()) + (1-r)/r*(a->psi_last() - b->psi_last()) )/h;
      return (2-r)/(1-r)/h;
    }
    past = -(a->psi() - b->psi())/dt;
    return 1.0/dt;
  }
}


void contact_insulators(BoundaryConditionCollector * bcs, std::vector<ContactInsulator> & contacts)
{
  contacts.clear();
  std::set<const SimulationRegion *> taken;        // an electrode with contacts to two semiconductors counts once
  for(unsigned int n=0; n<bcs->n_bcs(); ++n)
  {
    BoundaryCondition * bc = bcs->get_bc(n);
    if( !bc->is_electrode() || !(bc->bc_type() == OhmicContact || bc->bc_type() == SchottkyContact) ) continue;

    contacts.push_back(ContactInsulator());
    contacts.back().bc = bc;
    insulator_nodes(bc, NULL, contacts.back().edge);
    std::set<const SimulationRegion *> metal = electrode_regions(bc), own;
    for(std::set<const SimulationRegion *>::const_iterator it = metal.begin(); it != metal.end(); ++it)
      if( taken.insert(*it).second ) own.insert(*it);
    if( !own.empty() )
      for(unsigned int m=0; m<bcs->n_bcs(); ++m)
        if( bcs->get_bc(m)->bc_type() == IF_Electrode_Insulator ) insulator_nodes(bcs->get_bc(m), &own, contacts.back().faces);
  }
}


void DDMSolverBase::insulator_displacement(const PetscScalar * lxx, Vec f, SparseMatrix<PetscScalar> * jac)
{
  if( SolverSpecify::TimeDependent == false ) return;

  std::vector<ContactInsulator> contacts;
  contact_insulators(_system.get_bcs(), contacts);
  for(size_t n=0; n<contacts.size(); ++n)
  {
    BoundaryCondition * bc = contacts[n].bc;
    std::vector<const FVM_Node *> nodes = contacts[n].edge;
    nodes.insert(nodes.end(), contacts[n].faces.begin(), contacts[n].faces.end());

    // the unknown of the contact is its external circuit, or a node of the SPICE circuit (in A)
    const bool spice = bc->is_spice_electrode();
    const PetscScalar z = bc->z_width();
    const PetscScalar scale = spice ? 1.0/PhysicalUnit::A
                            : bc->is_inter_connect_bc() ? bc->ext_circuit()->inter_connect_resistance()
                            : bc->ext_circuit()->mna_scaling(SolverSpecify::dt);
    PetscScalar I = 0.0;
    for(size_t i=0; i<nodes.size(); ++i)
    {
      const FVM_Node * node = nodes[i];
      const FVM_NodeData * data = node->node_data();
      FVM_Node::fvm_neighbor_node_iterator it = node->neighbor_node_begin();
      for(; it != node->neighbor_node_end(); ++it)
      {
        const FVM_Node * nb = (*it).first;
        PetscScalar past;
        const PetscScalar c = z*data->eps()*node->cv_surface_area(nb)/node->distance(nb);
        const PetscScalar w = time_derivative(data, nb->node_data(), past);
        // the potential is the first unknown of an insulator node in every solver
        I += c*(w*(lxx[node->local_offset()] - lxx[nb->local_offset()]) + past);
        if( !jac ) continue;
        jac->add(bc->global_offset(), node->global_offset(),  scale*c*w);
        jac->add(bc->global_offset(), nb->global_offset(),   -scale*c*w);
      }
    }
    if( jac ) continue;
    VecSetValue(f, bc->global_offset(), scale*I, ADD_VALUES);
    if( spice ) bc->current() += I;
    else        bc->ext_circuit()->current() += I;
  }
}
