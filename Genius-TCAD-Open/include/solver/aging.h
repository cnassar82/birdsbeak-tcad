// Aging of the gate interface: src/solver/ddm_common/aging.cc

#ifndef __aging_h__
#define __aging_h__

#include <string>

class SimulationSystem;

/**
 * carriers that reach the interface with enough energy to break a bond: \p energy (eV), \p lambda: mean free path (cm),
 * \p reach: distance over which they get to the interface (cm)
 */
struct HotCarriers { double energy, lambda, reach; };

/**
 * what the damage follows from, E: the field of the insulator in MV/cm, only where it pulls holes to the surface; K: hot
 * carriers of the stressed device that reach the interface, per width in A/cm
 *
 *   fixed charge     Nf E^Nf_power
 *   interface traps  Nit E^Nit_power (1 nm/t)^Nit_tox + hot K^hot_power      cm^-2
 */
struct AgingLaw
{
  double Nf, Nf_power, Nit, Nit_power, Nit_tox;               // t: thickness of the insulator
  double hot, hot_power, hot_max;                             // the second term is at most hot_max (cm^-2)
};

/// keeps the stress of every gate interface and writes it to \p file. @return false: an error
bool aging_stress(SimulationSystem & system, const HotCarriers & hot, const std::string & file);

/// replaces the damage of every gate interface. @return false: an error
bool aging_damage(SimulationSystem & system, const AgingLaw & law, const std::string & file);

#endif
