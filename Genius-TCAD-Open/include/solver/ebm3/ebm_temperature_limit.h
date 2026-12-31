/********************************************************************************/
/*  Limits of the temperature update in the energy-balance Newton iteration     */
/********************************************************************************/

#ifndef __ebm_temperature_limit_h__
#define __ebm_temperature_limit_h__

#include <algorithm>
#include <cmath>

#include "simulation_region.h"
#include "fvm_node_info.h"
#include "physical_unit.h"

/**
 * Density added to n and p in the energy relaxation term 1.5 k (n + n_min) (Tn - T)/tau. The energy equation of a carrier
 * with a density below the rounding error of the linear solver (1e-16 of the 1e20 cm^-3 in the contacts) has no meaning
 * and does not converge: with n_min the temperature of such a carrier goes to the lattice temperature. The same amount is
 * given to the lattice, so the energy is conserved.
 */
inline double ebm_relaxation_min_density() { return 1e10*std::pow(PhysicalUnit::cm, -3); }


/**
 * The unknowns of the carrier energy equations are n*Tn and p*Tp. A Newton step that changes n and n*Tn by large and
 * nearly equal factors leaves a temperature that is the difference of two large numbers, so the step is limited in the
 * temperature itself: a carrier temperature changes at most by a factor of two and stays above 90% of the external
 * temperature, the lattice temperature changes at most by 10 K (as in DDML2) and stays above T_external - 50 K.
 *
 * \p old_x  last iterate, \p raw(i)  unknown i after the full step (before any damping), \p new_x  damped iterate,
 * its temperatures are set here from the densities it holds
 */
template <typename Raw>
inline void ebm_limit_temperature(const SimulationRegion * region, const FVM_Node * fvm_node, double T_external,
                                  const PetscScalar * old_x, const Raw & raw, PetscScalar * new_x, bool limit_step)
{
  using PhysicalUnit::K;

  const unsigned int offset = fvm_node->local_offset();

  if(region->get_advanced_model()->enable_Tl())
  {
    const unsigned int i = offset + region->ebm_variable_offset(TEMPERATURE);
    double T = raw(i);
    if(limit_step) T = std::min(std::max(T, old_x[i] - 10*K), old_x[i] + 10*K);
    new_x[i] = std::max(T, std::max(1*K, T_external - 50*K));
  }

  for(int carrier=0; carrier<2; ++carrier)
  {
    if( !(carrier==0 ? region->get_advanced_model()->enable_Tn() : region->get_advanced_model()->enable_Tp()) ) continue;

    const unsigned int in = offset + region->ebm_variable_offset(carrier==0 ? ELECTRON : HOLE);
    const unsigned int iw = offset + region->ebm_variable_offset(carrier==0 ? E_TEMP : H_TEMP);

    const double n0 = old_x[in];
    const double T0 = old_x[iw]/n0;
    // the temperature after the full step: W/n if the density grows, linearized around the last iterate if it falls
    const double n1 = raw(in);
    double T = T0 + (raw(iw) - T0*n1)/std::max(n0, n1);
    if(limit_step) T = std::min(std::max(T, 0.5*T0), 2.0*T0);
    new_x[iw] = std::max(T, 0.9*T_external)*new_x[in];
  }
}

#endif
