// Material Type: CoSi (Cobalt Monosilicide)
// The first phase of the cobalt silicide process; it normally reacts on to CoSi2 before the contacts are made.

#include <algorithm>
#include "PMI.h"

class GSS_CoSi_BasicParameter : public PMIC_BasicParameter
{
private:

  PetscScalar PERMITTI;      // The relative dielectric permittivity.
  PetscScalar PERMEABI;      // The relative magnetic permeability.
  PetscScalar AFFINITY;      // Effective metal work function (eV; phi_Bn ~ 0.68 eV vs Si chi=4.17 eV).
  PetscScalar DENSITY;       // Specific mass density for the material.
  PetscScalar IONDENSITY;    // Specific ion (free electron) density for the material.
  PetscScalar CONDUCTANCE;   // Specific conductance for the material.
  PetscScalar TCR;           // Temperature coefficient of the resistivity at 300 K.

  void   Basic_Init()
  {
    PERMITTI    = 10.0;
    PERMEABI    = 1.0;
    AFFINITY    = 4.850000e+00*eV;                // Phi_Bn = 0.68 eV on n-Si: usual handbook value, no measurement checked
    DENSITY     = 6.590000e-03*kg*std::pow(cm,-3);// 87.02 g/mol, 13.2 cm^3/mol
    IONDENSITY  = 1.000000e+23*std::pow(cm,-3);
    CONDUCTANCE = 1.0/(142e-6*V/A*cm);            // 142 uOhm*cm, thin film at room temperature (Aprilesi et al.)
    TCR         = 0.0/K;                           // no measured value found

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

  // metallic: resistivity linear in the device temperature, not below 1/5 of its 300 K value (residual)
  PetscScalar conductance() const
  {
    if( _T_device <= 0.0 ) return CONDUCTANCE;
    return CONDUCTANCE/std::max(0.2, 1.0 + TCR*(_T_device - 300.0*K));
  }

public:

  PetscScalar Density       (const PetscScalar &Tl) const { return DENSITY;     }
  PetscScalar IonDensity    (const PetscScalar &Tl) const { return IONDENSITY;  }
  PetscScalar Permittivity  ()                      const { return PERMITTI;    }
  PetscScalar Permeability  ()                      const { return PERMEABI;    }
  PetscScalar Affinity      (const PetscScalar &Tl) const { return AFFINITY;    }
  PetscScalar Conductance   ()                      const { return conductance(); }
  PetscScalar ThermalVn     (const PetscScalar &Tl) const { return 1e6*cm/s;    }

  PetscScalar CurrentDensity(const PetscScalar &E, const PetscScalar &Tl) const
  { return E*conductance(); }

  AutoDScalar CurrentDensity(const AutoDScalar &E, const AutoDScalar &Tl) const
  { return E*conductance(); }

  void G4Material(std::vector<Atom> &atoms, std::vector<double> & fraction) const
  {
    atoms.push_back(Atom("Cobalt",  "Co", 27, 58.933));
    atoms.push_back(Atom("Silicon", "Si", 14, 28.086));

    fraction.push_back(1.0);
    fraction.push_back(1.0);
  }

public:
  GSS_CoSi_BasicParameter(const PMIC_Environment &env):PMIC_BasicParameter(env)
  {
    Basic_Init();
  }
  ~GSS_CoSi_BasicParameter() {}
};

extern "C"
{
  DLL_EXPORT_DECLARE  PMIC_BasicParameter* PMIC_CoSi_BasicParameter_Default (const PMIC_Environment& env)
  {
    return new GSS_CoSi_BasicParameter(env);
  }
}
