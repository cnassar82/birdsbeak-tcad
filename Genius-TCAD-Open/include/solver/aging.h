// Aging of the gate interface: src/solver/ddm_common/aging.cc

#ifndef __aging_h__
#define __aging_h__

#include <string>

class SimulationSystem;

/**
 * carriers that reach the interface with enough energy to break a bond: \p energy (eV), \p lambda_n and \p lambda_p: mean free
 * path of electrons and of holes (cm), \p reach: distance over which they get to the interface (cm), \p relax: distance over which
 * they take up the energy of the field and lose it again (cm), 0: at once
 */
struct HotCarriers { double energy, lambda_n, lambda_p, reach, relax; };

/**
 * what the damage follows from, E: the field of the insulator at the semiconductor in MV/cm, only where it pulls holes to the surface
 * (negative bias stress), or with positive_bias only where it pulls electrons there: the fixed charge is then that of electrons. K: hot
 * carriers of the stressed device that reach the interface, per width in A/cm
 *
 *   fixed charge     Nf E^Nf_power
 *   interface traps  Nit E^Nit_power (1 nm/t)^Nit_tox + hot K^hot_power      cm^-2; t: to the gate
 *
 * with hot_peak > 0 the hot carriers make this many traps where most of them arrive, whatever their number: hot then is
 * hot_peak/K^hot_power at that place. Two stresses can so be compared at damage of the same size
 */
struct AgingLaw
{
  double Nf, Nf_power, Nit, Nit_power, Nit_tox;
  double hot, hot_power, hot_max;                             // the second term is at most hot_max (cm^-2)
  double hot_peak;                                            // cm^-2, 0: hot is given
  bool positive_bias;
  bool makes_traps() const { return Nit > 0 || hot > 0 || hot_peak > 0; }
};

/// keeps the stress of every gate interface and writes it to \p file. @return false: an error
bool aging_stress(SimulationSystem & system, const HotCarriers & hot, const std::string & file);

/// replaces the damage of every gate interface. @return false: an error
bool aging_damage(SimulationSystem & system, const AgingLaw & law, const std::string & file);

#endif
