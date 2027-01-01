#ifndef __carrier_level_h__
#define __carrier_level_h__

#include <cmath>
#include "adolc.h"
#include "mathfunc.h"

/**
 * (Fermi level - band edge)/kT at the density u (in units of the density of states) as in the carrier fluxes: ln(u/gamma_f(u)),
 * without the limit of gamma_f at very high densities, which intermediate solutions reach
 */
inline AutoDScalar reduced_level(const AutoDScalar & u, bool fermi)
{
  if( !fermi ) return log(u);
  if( u < 12.0 ) return log(u) - log(gamma_f(u));
  return sqrt(adtl::pow(0.75*std::sqrt(M_PI)*u, 4.0/3.0) - M_PI*M_PI/6.0);
}

#endif
