// Aging of the gate interface: src/solver/ddm_common/aging.cc

#ifndef __aging_h__
#define __aging_h__

#include <string>

class SimulationSystem;

/**
 * what the damage follows from, E: the field of the insulator in MV/cm, only where it pulls holes to the surface; K: current
 * of the stressed device per width in A/cm; F: heating field of the carriers along the interface in V/cm
 *
 *   fixed charge     Nf E^Nf_power
 *   interface traps  Nit E^Nit_power (1 nm/t)^Nit_tox + hot (K exp(-hot_energy/(hot_lambda F)))^hot_power      cm^-2
 */
struct AgingLaw
{
  double Nf, Nf_power, Nit, Nit_power, Nit_tox;               // t: thickness of the insulator
  double hot, hot_power, hot_energy, hot_lambda, hot_max;     // ..., eV, cm, cm^-2: the second term is at most hot_max
};

/// keeps the stress of every gate interface, with the current of \p electrode, and writes it to \p file. \p length: over which
/// carriers relax their energy, 0: the heating field is the local one. @return false: an error
bool aging_stress(SimulationSystem & system, const std::string & electrode, const double length, const std::string & file);

/// replaces the damage of every gate interface. @return false: an error
bool aging_damage(SimulationSystem & system, const AgingLaw & law, const std::string & file);

#endif
