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


void ElectrodeInsulatorInterfaceBC::DDMAC_Fill_Matrix_Vector( Mat A, Vec b, const Mat J, const PetscScalar omega, InsertMode & add_value_flag )
{
  // after that, set new Jacobian entrance to source rows
  BoundaryCondition::const_node_iterator node_it = nodes_begin();
  BoundaryCondition::const_node_iterator end_it = nodes_end();
  for(node_it = nodes_begin(); node_it!=end_it; ++node_it )
  {
    // skip node not belongs to this processor
    if( (*node_it)->processor_id()!=Genius::processor_id() ) continue;

    // the metal of this node, and any number of insulators that meet it here
    const SimulationRegion * metal = NULL;
    const FVM_Node * metal_node = NULL;
    BoundaryCondition::region_node_iterator  rnode_it     = region_node_begin(*node_it);
    BoundaryCondition::region_node_iterator  end_rnode_it = region_node_end(*node_it);
    for(; rnode_it!=end_rnode_it; ++rnode_it)
      if( (*rnode_it).first == ElectrodeRegion || (*rnode_it).first == MetalRegion )
      {
        metal = (*rnode_it).second.first;
        metal_node = (*rnode_it).second.second;
        break;
      }
    genius_assert( metal );

    // the metal has its own equations: the insulator's electric flux ends on its surface charge, as in the DC solvers
    metal->DDMAC_Fill_Nodal_Matrix_Vector(metal_node, POTENTIAL, A, b, J, omega, add_value_flag);
    if(metal->get_advanced_model()->enable_Tl())
      metal->DDMAC_Fill_Nodal_Matrix_Vector(metal_node, TEMPERATURE, A, b, J, omega, add_value_flag);

    for(rnode_it = region_node_begin(*node_it); rnode_it!=end_rnode_it; ++rnode_it)
    {
      if( (*rnode_it).first != InsulatorRegion ) continue;
      const SimulationRegion * region = (*rnode_it).second.first;
      const FVM_Node * fvm_node = (*rnode_it).second.second;

      region->DDMAC_Force_equal(fvm_node, POTENTIAL, A, add_value_flag, metal, metal_node);
      if(region->get_advanced_model()->enable_Tl())
      {
        // its heat goes to the metal
        region->DDMAC_Fill_Nodal_Matrix_Vector(fvm_node, TEMPERATURE, A, b, J, omega, add_value_flag, metal, metal_node);
        region->DDMAC_Force_equal(fvm_node, TEMPERATURE, A, add_value_flag, metal, metal_node);
      }
    }

  }

  // the last operator is ADD_VALUES
  add_value_flag = ADD_VALUES;
}
