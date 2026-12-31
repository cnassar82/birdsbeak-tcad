// Material Type: CoSi2 (Cobalt Disilicide)
// References: K. Maex & M. Van Rossum (eds.), Properties of Metal Silicides (EMIS No. 14, 1995);
// S. P. Murarka, Mater. Sci. Eng. R 19, 87 (1997).

#include <algorithm>
#include "PMI.h"

class GSS_CoSi2_BasicParameter : public PMIC_BasicParameter
{
private:

  PetscScalar PERMITTI;      // The relative dielectric permittivity.
  PetscScalar PERMEABI;      // The relative magnetic permeability.
  PetscScalar AFFINITY;      // Effective metal work function (eV; phi_Bn ~ 0.65 eV vs Si chi=4.17 eV).
  PetscScalar DENSITY;       // Specific mass density for the material.
  PetscScalar IONDENSITY;    // Specific ion (free electron) density for the material.
  PetscScalar CONDUCTANCE;   // Specific conductance for the material.
  PetscScalar TCR;           // Temperature coefficient of the resistivity at 300 K.

  void   Basic_Init()
  {
    PERMITTI    = 10.0;
    PERMEABI    = 1.0;
    AFFINITY    = 4.820000e+00*eV;                // Phi_Bn = 0.65 eV on n-Si (Si affinity 4.17 eV)
    DENSITY     = 4.950000e-03*kg*std::pow(cm,-3);// CoSi2 fluorite X-ray density (a = 5.365 A)
    IONDENSITY  = 1.000000e+23*std::pow(cm,-3);
    CONDUCTANCE = 1.0/(15e-6*V/A*cm);             // 15 uOhm*cm (literature range 14-20 uOhm*cm)
    TCR         = 3.7e-03/K;                       // 0.058 uOhm*cm/K at 15.6 uOhm*cm: CoSi2/Si(111), 105 nm, 200-295 K, arXiv:2401.17601 Fig. 3a

#ifdef __CALIBRATE__
    parameter_map.insert(para_item("PERMITTI",    PARA("PERMITTI",    "The relative dielectric permittivity", "-", 1.0, &PERMITTI)) );
    parameter_map.insert(para_item("PERMEABI",    PARA("PERMEABI",    "The relative magnetic permeability", "-", 1.0, &PERMEABI)) );
    parameter_map.insert(para_item("AFFINITY",    PARA("AFFINITY",    "The work function / affinity for the material", "eV", eV, &AFFINITY)) );
    parameter_map.insert(para_item("DENSITY",     PARA("DENSITY",     "Specific mass density for the material", "kg*cm^-3", kg*std::pow(cm,-3), &DENSITY)) );
    parameter_map.insert(para_item("IONDENSITY",  PARA("IONDENSITY",  "Specific ion density for the material", "cm^-3", std::pow(cm,-3), &IONDENSITY)) );
    parameter_map.insert(para_item("CONDUCTANCE", PARA("CONDUCTANCE", "Specific conductance for the material", "(ohmic*m)^-1", A/V/m, &CONDUCTANCE)) );
    parameter_map.insert(para_item("TCR",         PARA("TCR",         "Temperature coefficient of the resistivity at 300 K", "1/K", 1.0/K, &TCR)) );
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
    atoms.push_back(Atom("Cobalt",  "Co", 27, 58.933));
    atoms.push_back(Atom("Silicon", "Si", 14, 28.086));

    fraction.push_back(1.0);
    fraction.push_back(2.0);
  }

public:
  GSS_CoSi2_BasicParameter(const PMIC_Environment &env):PMIC_BasicParameter(env)
  {
    Basic_Init();
  }
  ~GSS_CoSi2_BasicParameter() {}
};

extern "C"
{
  DLL_EXPORT_DECLARE  PMIC_BasicParameter* PMIC_CoSi2_BasicParameter_Default (const PMIC_Environment& env)
  {
    return new GSS_CoSi2_BasicParameter(env);
  }
}
