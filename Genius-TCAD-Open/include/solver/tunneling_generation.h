#ifndef __tunneling_generation_h__
#define __tunneling_generation_h__

#include "bbt_hurkx.h"
#include "tat_hurkx.h"
#include "advanced_model.h"
#include "fvm_node_info.h"
#include "fvm_node_data.h"
#include "material.h"
#include "solver_specify.h"

/**
 * @return electron-hole pairs per volume and time that tunneling generates at a node: the local band-to-band rate
 * (BBT=local, or BBT=hurkx with its factor) less the trap-assisted recombination (TAT=hurkx). For the solvers with a
 * lattice temperature: \p T is the one of the node, its derivative goes into the Jacobian. \p F is the size of the
 * field in the cell and must not be 0. Maps the material database to the node.
 */
template <typename Scalar>
inline Scalar tunneling_pair_generation(const AdvancedModel * model, Material::MaterialSemiconductor * mt,
                                        const FVM_Node * node, const FVM_NodeData * data,
                                        const Scalar & n, const Scalar & p, const Scalar & T, const Scalar & F)
{
  using PhysicalUnit::kb;

  mt->mapping(node->root_node(), data, SolverSpecify::clock);

  // classical-equivalent densities (remove van Dort/strain band shifts so pc*nc = nie^2 at equilibrium)
  Scalar nc = n, pc = p;
  if(data->dEcStrain() != 0.0) nc = nc*exp( data->dEcStrain()/(kb*T));
  if(data->dEvStrain() != 0.0) pc = pc*exp(-data->dEvStrain()/(kb*T));

  Scalar G(0.0);
  if(model->BandBandTunneling)
  {
    G = mt->band->BB_Tunneling(T, F);
    if(model->BandBandHurkx) G = G*bbt_hurkx_factor<Scalar>(pc, nc, mt->band->nie(pc, nc, T));
  }
  if(model->TrapAssistedTunneling)
    G = G - tat_hurkx_recombination<Scalar>(mt->band, pc, nc, F, T);
  return G;
}

#endif
