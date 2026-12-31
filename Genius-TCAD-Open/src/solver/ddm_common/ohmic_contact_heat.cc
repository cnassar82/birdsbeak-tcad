#include "boundary_condition_ohmic.h"
#include "semiconductor_region.h"
#include "solver_specify.h"


OhmicContactHeat::Energy OhmicContactBC::contact_energy(const FVM_Node * node, const SimulationRegion * region, const OhmicContactHeat::Layout & l,
                                                        PetscScalar V, PetscScalar Ve, PetscScalar T, PetscScalar & dEg_dT) const
{
  Material::MaterialSemiconductor * mt = dynamic_cast<const SemiconductorSimulationRegion *>(region)->material();
  const FVM_NodeData * data = node->node_data();
  mt->mapping(node->root_node(), data, SolverSpecify::clock);

  adtl::AutoDScalar::numdir = 1;
  mt->set_ad_num(adtl::AutoDScalar::numdir);
  AutoDScalar Tl = T;  Tl.setADValue(0, 1.0);
  const AutoDScalar Eg = mt->band->Eg(Tl);
  dEg_dT = Eg.getADValue(0);
  return OhmicContactHeat::Energy(l, V, Ve, T, data->affinity(), Eg.getValue());
}


void OhmicContactBC::read_contact_heat(const FVM_Node * node, const SimulationRegion * region, const OhmicContactHeat::Layout & l,
                                       const PetscScalar * x, PetscScalar Ve, Vec f)
{
  if( l.Tl < 0 ) return;
  PetscScalar dEg_dT;
  const PetscScalar * v = x + node->local_offset();
  _contact_heat.read_function(node, l, contact_energy(node, region, l, v[l.psi], Ve, v[l.Tl], dEg_dT), f);
}


void OhmicContactBC::read_contact_heat(const FVM_Node * node, const SimulationRegion * region, const OhmicContactHeat::Layout & l,
                                       const PetscScalar * x, PetscScalar Ve, SparseMatrix<PetscScalar> * jac)
{
  if( l.Tl < 0 ) return;
  PetscScalar dEg_dT;
  const PetscScalar * v = x + node->local_offset();
  const OhmicContactHeat::Energy energy = contact_energy(node, region, l, v[l.psi], Ve, v[l.Tl], dEg_dT);
  _contact_heat.read_jacobian(node, l, energy, dEg_dT, this->global_offset(), jac);
}
