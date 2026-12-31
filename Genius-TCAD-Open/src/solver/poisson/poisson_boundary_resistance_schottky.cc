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


// Local includes
#include "simulation_system.h"
#include "semiconductor_region.h"
#include "resistance_region.h"
#include "insulator_region.h"
#include "boundary_condition_resistance_schottky.h"
#include "schottky_barrier.h"


using PhysicalUnit::kb;
using PhysicalUnit::e;

/*---------------------------------------------------------------------
 * set scaling constant
 */
void IF_Metal_SchottkyBC::Poissin_Fill_Value(Vec , Vec L)
{

  BoundaryCondition::const_node_iterator node_it = nodes_begin();
  BoundaryCondition::const_node_iterator end_it = nodes_end();
  for(; node_it!=end_it; ++node_it )
  {
    // skip node not belongs to this processor
    if( (*node_it)->processor_id()!=Genius::processor_id() ) continue;

    BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin ( *node_it );
    BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end ( *node_it );
    for ( ; rnode_it!=end_rnode_it; ++rnode_it )
    {
      const SimulationRegion * region = ( *rnode_it ).second.first;
      switch ( region->type() )
      {
        case SemiconductorRegion:
        {
          const FVM_Node * fvm_node = ( *rnode_it ).second.second;
          VecSetValue(L, fvm_node->global_offset(), 1.0, INSERT_VALUES);
          break;
        }
        case InsulatorRegion:
        {
          const FVM_Node * fvm_node = ( *rnode_it ).second.second;
          VecSetValue(L, fvm_node->global_offset(), 1.0, INSERT_VALUES);
          break;
        }
        default: break;
      }
    }
  }

}


///////////////////////////////////////////////////////////////////////
//----------------Function and Jacobian evaluate---------------------//
///////////////////////////////////////////////////////////////////////


/*---------------------------------------------------------------------
 * do pre-process to function for poisson solver
 */
void IF_Metal_SchottkyBC::Poissin_Function_Preprocess(PetscScalar *, Vec f, std::vector<PetscInt> &src_row,
    std::vector<PetscInt> &dst_row, std::vector<PetscInt> &clear_row)
{
  BoundaryCondition::const_node_iterator node_it = nodes_begin();
  BoundaryCondition::const_node_iterator end_it = nodes_end();
  for ( ; node_it!=end_it; ++node_it )
  {
      // skip node not belongs to this processor
    if ( ( *node_it )->processor_id() !=Genius::processor_id() ) continue;

    const SimulationRegion * _r1 = bc_regions().first;
    const FVM_Node * semiconductor_node  = get_region_fvm_node ( ( *node_it ), _r1 );

    clear_row.push_back ( semiconductor_node->global_offset() );

    if ( has_associated_region ( ( *node_it ), InsulatorRegion ) )
    {
      BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin ( *node_it );
      BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end ( *node_it );
      for ( ; rnode_it!=end_rnode_it; ++rnode_it )
      {
        const SimulationRegion * region = ( *rnode_it ).second.first;
        if ( region->type() != InsulatorRegion ) continue;
        const FVM_Node * insulator_node  = ( *rnode_it ).second.second;
        clear_row.push_back ( insulator_node->global_offset() );
      }
    }
  }

}


/*---------------------------------------------------------------------
 * build function and its jacobian for Poissin solver
 */
void IF_Metal_SchottkyBC::Poissin_Function ( PetscScalar * x, Vec f, InsertMode &add_value_flag )
{
  // Ohmic boundary condition is processed here.

  const PetscScalar T = T_external();
  const SchottkyBarrier::Options tunnel(this->flag("tunneling"), this->scalar("tunnel.mn"), this->scalar("tunnel.mp"), this->boundary_id());

  // note, we will use ADD_VALUES to set values of vec f
  // if the previous operator is not ADD_VALUES, we should assembly the vec
  if( (add_value_flag != ADD_VALUES) && (add_value_flag != NOT_SET_VALUES) )
  {
    VecAssemblyBegin(f);
    VecAssemblyEnd(f);
  }


  // search and process all the boundary nodes
  BoundaryCondition::const_node_iterator node_it = nodes_begin();
  BoundaryCondition::const_node_iterator end_it = nodes_end();
  for ( ; node_it!=end_it; ++node_it )
  {
    // skip node not belongs to this processor
    if ( ( *node_it )->processor_id() !=Genius::processor_id() ) continue;

    const SimulationRegion * _r1 = bc_regions().first;
    const FVM_Node * semiconductor_node  = get_region_fvm_node ( ( *node_it ), _r1 );
    const SemiconductorSimulationRegion * semiconductor_region = dynamic_cast<const SemiconductorSimulationRegion *>(_r1);

    const SimulationRegion * _r2 = bc_regions().second;
    const FVM_Node * resistance_node = get_region_fvm_node ( ( *node_it ), _r2 );
    const FVM_NodeData * resistance_node_data = resistance_node->node_data();


    const PetscScalar V_resistance = x[resistance_node->local_offset() ];
    const PetscScalar V_semiconductor  = x[semiconductor_node->local_offset() ];

    // process semiconductor region

    // barrier lowering by image force and tunnelling, see schottky_barrier.h
    const PetscScalar WF = resistance_node_data->affinity()/e;
    const PetscScalar deltaVB = SchottkyBarrier::poisson_state(semiconductor_node, semiconductor_region, tunnel, WF, V_semiconductor, T,
                                                               V_resistance + WF, x, false).D;
    PetscScalar f_phi =  V_semiconductor - V_resistance - deltaVB;
    VecSetValue ( f, semiconductor_node->global_offset(), f_phi, ADD_VALUES );


    // if we have insulator node?
    if ( has_associated_region ( ( *node_it ), InsulatorRegion ) )
    {
      BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin ( *node_it );
      BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end ( *node_it );
      for ( ; rnode_it!=end_rnode_it; ++rnode_it )
      {
        const SimulationRegion * region = ( *rnode_it ).second.first;
        if ( region->type() != InsulatorRegion ) continue;

        const FVM_Node * insulator_node = ( *rnode_it ).second.second;
        const PetscScalar V_insulator  = x[insulator_node->local_offset() ];
        PetscScalar f_phi =  V_insulator - V_resistance;
        VecSetValue ( f, insulator_node->global_offset(), f_phi, ADD_VALUES );
      }
    }
  }

  // the last operator is ADD_VALUES
  add_value_flag = ADD_VALUES;

}





/*---------------------------------------------------------------------
 * do pre-process to jacobian matrix for poisson solver
 */
void IF_Metal_SchottkyBC::Poissin_Jacobian_Preprocess(PetscScalar *, SparseMatrix<PetscScalar> *jac, std::vector<PetscInt> &src_row,
    std::vector<PetscInt> &dst_row, std::vector<PetscInt> &clear_row)
{
    BoundaryCondition::const_node_iterator node_it = nodes_begin();
    BoundaryCondition::const_node_iterator end_it = nodes_end();
    for ( ; node_it!=end_it; ++node_it )
    {
      // skip node not belongs to this processor
      if ( ( *node_it )->processor_id() !=Genius::processor_id() ) continue;

      const SimulationRegion * _r1 = bc_regions().first;
      const FVM_Node * semiconductor_node  = get_region_fvm_node ( ( *node_it ), _r1 );

      clear_row.push_back ( semiconductor_node->global_offset() );

      if ( has_associated_region ( ( *node_it ), InsulatorRegion ) )
      {
        BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin ( *node_it );
        BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end ( *node_it );
        for ( ; rnode_it!=end_rnode_it; ++rnode_it )
        {
          const SimulationRegion * region = ( *rnode_it ).second.first;
          if ( region->type() != InsulatorRegion ) continue;
          const FVM_Node * insulator_node  = ( *rnode_it ).second.second;
          clear_row.push_back ( insulator_node->global_offset() );
        }
      }
    }

}




/*---------------------------------------------------------------------
 * build function and its jacobian for Poissin solver
 */
void IF_Metal_SchottkyBC::Poissin_Jacobian ( PetscScalar * x, SparseMatrix<PetscScalar> *jac, InsertMode &add_value_flag )
{
  const PetscScalar T = T_external();
  const SchottkyBarrier::Options tunnel(this->flag("tunneling"), this->scalar("tunnel.mn"), this->scalar("tunnel.mp"), this->boundary_id());

  adtl::AutoDScalar::numdir=2;

  // search and process all the boundary nodes
  BoundaryCondition::const_node_iterator node_it = nodes_begin();
  BoundaryCondition::const_node_iterator end_it = nodes_end();
  for ( ; node_it!=end_it; ++node_it )
  {
    // skip node not belongs to this processor
    if ( ( *node_it )->processor_id() !=Genius::processor_id() ) continue;

    const SimulationRegion * _r1 = bc_regions().first;
    const FVM_Node * semiconductor_node  = get_region_fvm_node ( ( *node_it ), _r1 );
    const SemiconductorSimulationRegion * semiconductor_region = dynamic_cast<const SemiconductorSimulationRegion *>(_r1);

    const SimulationRegion * _r2 = bc_regions().second;
    const FVM_Node * resistance_node = get_region_fvm_node ( ( *node_it ), _r2 );
    const FVM_NodeData * resistance_node_data = resistance_node->node_data();

    AutoDScalar V_resistance = x[resistance_node->local_offset() ];  V_resistance.setADValue ( 0,1.0 );
    AutoDScalar V_semiconductor  = x[semiconductor_node->local_offset() ]; V_semiconductor.setADValue ( 1,1.0 );

    // process semiconductor region

    const PetscScalar WF = resistance_node_data->affinity()/e;
    const SchottkyBarrier::State barrier = SchottkyBarrier::poisson_state(semiconductor_node, semiconductor_region, tunnel, WF,
                                                                          V_semiconductor.getValue(), T, V_resistance.getValue() + WF, x, true);
    SchottkyBarrier::add_neighbors(jac, semiconductor_node->global_offset(), barrier, -1.0);
    AutoDScalar f_phi =  V_semiconductor - V_resistance - barrier.dV*(V_semiconductor - V_semiconductor.getValue())
                         - barrier.dVe*(V_resistance - V_resistance.getValue());
    jac->add(semiconductor_node->global_offset(), resistance_node->global_offset(), f_phi.getADValue ( 0 ) );
    jac->add(semiconductor_node->global_offset(), semiconductor_node->global_offset(), f_phi.getADValue ( 1 ) );

    // process resistance region

    // if we have insulator node?
    if ( has_associated_region ( ( *node_it ), InsulatorRegion ) )
    {
      BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin ( *node_it );
      BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end ( *node_it );
      for ( ; rnode_it!=end_rnode_it; ++rnode_it )
      {
        const SimulationRegion * region = ( *rnode_it ).second.first;
        if ( region->type() != InsulatorRegion ) continue;
        const FVM_Node * insulator_node  = ( *rnode_it ).second.second;
        AutoDScalar V_insulator  = x[insulator_node->local_offset() ]; V_insulator.setADValue ( 1, 1.0 );
        AutoDScalar f_phi =  V_insulator - V_resistance;
        jac->add(insulator_node->global_offset(), resistance_node->global_offset(), f_phi.getADValue ( 0 ) );
        jac->add(insulator_node->global_offset(), insulator_node->global_offset(), f_phi.getADValue ( 1 ) );
      }
    }
  }

  // the last operator is ADD_VALUES
  add_value_flag = ADD_VALUES;

}


/*---------------------------------------------------------------------
 * update
 */
void IF_Metal_SchottkyBC::Poissin_Update_Solution ( PetscScalar * )
{
  // the depletion layer's carriers, for a drift-diffusion solve that starts from this solution
  SchottkyBarrier::poisson_carriers(bc_regions().first,  T_external());
  SchottkyBarrier::poisson_carriers(bc_regions().second, T_external());
}
