/*****************************************************************************/
/*                                                                           */
/*              8888888         88888888         88888888                    */
/*            8                8                8                            */
/*           8                 8                8                            */
/*           8                  88888888         88888888                    */
/*           8      8888                8                8                   */
/*            8       8                 8                8                   */
/*              888888         888888888        888888888                    */
/*                                                                           */
/*       A Two-Dimensional General Purpose Semiconductor Simulator.          */
/*                                                                           */
/*  GSS material database Version 0.4                                        */
/*  Last update: May 27, 2007                                                */
/*                                                                           */
/*  Gong Ding                                                                */
/*  gdiso@ustc.edu                                                           */
/*  NINT, No.69 P.O.Box, Xi'an City, China                                   */
/*                                                                           */
/*****************************************************************************/
//
// Material Type: TiSi2


#include <algorithm>
#include "PMI.h"

class GSS_TiSi2_BasicParameter : public PMIC_BasicParameter
{
private:

  PetscScalar PERMITTI;      // The relative dielectric permittivity.
  PetscScalar PERMEABI;      // The relative megnetic permeability.
  PetscScalar AFFINITY;      // The electron affinity for the material.
  PetscScalar DENSITY;       // Specific mass density for the material.
  PetscScalar IONDENSITY;    // Specific ion (free electron) density for the material.
  PetscScalar CONDUCTANCE;   // Specific conductance for the material at 300 K.
  PetscScalar TCR;           // Temperature coefficient of the resistivity.

  void   Basic_Init()
  {
    PERMITTI = 10.0;//approx?
    PERMEABI = 1.0;
    // work function: silicon affinity 4.17 eV + 0.60 eV barrier on n-Si (Aboelfotoh and Tu, PRB 34, 2311 (1986),
    // as quoted in Electronics 14, 762 (2025)).
    // Up to v0.5.1 this was 0.97 eV, a placeholder: a TiSi2 region could not be used as a contact metal.
    AFFINITY = 4.77*eV;
    DENSITY  = 4.040000e-03*kg*std::pow(cm,-3);//TiSi2
    IONDENSITY  = 1.000000e+23*std::pow(cm,-3);
    // C54 phase: 12.4 (Bell Labs, 1987) to 22 uOhm*cm in films. C49, before the second anneal (above ~700 C), is 60-80.
    // Up to v0.5.1: 37, a mix of both.
    CONDUCTANCE = 1.0/(16e-6*V/A*cm);
    TCR         = 3.8e-03/K;  // 0.082 uOhm*cm/K at 21.7 uOhm*cm: C54 film, 125 nm, 200-297 K, arXiv:2012.13679 Fig. S4A

#ifdef __CALIBRATE__
    parameter_map.insert(para_item("PERMITTI",    PARA("PERMITTI",    "The relative dielectric permittivity", "-", 1.0, &PERMITTI)) );
    parameter_map.insert(para_item("PERMEABI",  PARA("PERMEABI",  "The relative megnetic permeability", "-", 1.0, &PERMEABI)) );
    parameter_map.insert(para_item("AFFINITY", PARA("AFFINITY", "The electron affinity for the material", "eV", eV, &AFFINITY)) );
    parameter_map.insert(para_item("DENSITY", PARA("DENSITY", "Specific mass density for the material", "kg*cm^-3", kg*std::pow(cm,-3), &DENSITY)) );
    parameter_map.insert(para_item("IONDENSITY", PARA("IONDENSITY", "Specific ion density for the material", "cm^-3", std::pow(cm,-3), &IONDENSITY)) );
    parameter_map.insert(para_item("CONDUCTANCE", PARA("CONDUCTANCE", "Specific conductance for the material", "(ohmic*m)^-1", A/V/m, &CONDUCTANCE)) );
    parameter_map.insert(para_item("TCR", PARA("TCR", "Temperature coefficient of the resistivity at 300 K", "1/K", 1.0/K, &TCR)) );
#endif
  }

  // metallic: resistivity linear in temperature, not below 1/5 of its 300 K value (residual)
  PetscScalar conductance(PetscScalar T) const
  {
    if( T <= 0.0 ) return CONDUCTANCE;
    return CONDUCTANCE/std::max(0.2, 1.0 + TCR*(T - 300.0*K));
  }
  AutoDScalar conductance(const AutoDScalar &T) const
  {
    if( T.getValue() <= 0.0 ) return CONDUCTANCE;
    AutoDScalar f = 1.0 + TCR*(T - 300.0*K);
    return f.getValue() > 0.2 ? CONDUCTANCE/f : AutoDScalar(CONDUCTANCE/0.2);
  }

public:

  PetscScalar Density       (const PetscScalar &Tl) const { return DENSITY;     }
  PetscScalar IonDensity    (const PetscScalar &Tl) const { return IONDENSITY;  }
  PetscScalar Permittivity  ()                      const { return PERMITTI;    }
  PetscScalar Permeability  ()                      const { return PERMEABI;    }
  PetscScalar Affinity      (const PetscScalar &Tl) const { return AFFINITY;    }
  PetscScalar Conductance   ()                      const { return conductance(_T_device); }
  PetscScalar ThermalVn     (const PetscScalar &Tl) const { return 1e6*cm/s;    }
    
  PetscScalar CurrentDensity(const PetscScalar &E, const PetscScalar &Tl) const
  { return E*conductance(Tl); }
  
  AutoDScalar CurrentDensity(const AutoDScalar &E, const AutoDScalar &Tl) const
  { return E*conductance(Tl); }
  
  void G4Material(std::vector<Atom> &atoms, std::vector<double> & fraction) const
  {
    atoms.push_back(Atom("Titanium",  "Ti", 22, 47.9));//Titanium
    atoms.push_back(Atom("Silicon",   "Si", 14, 28.086));//Silicon

    fraction.push_back(1.0);
    fraction.push_back(2.0);
  }

public:
  GSS_TiSi2_BasicParameter(const PMIC_Environment &env):PMIC_BasicParameter(env)
  {
    Basic_Init();
  }
  ~GSS_TiSi2_BasicParameter()
  {
  }
}
;

extern "C"
{
  DLL_EXPORT_DECLARE  PMIC_BasicParameter* PMIC_TiSi2_BasicParameter_Default (const PMIC_Environment& env)
  {
    return new GSS_TiSi2_BasicParameter(env);
  }
}
