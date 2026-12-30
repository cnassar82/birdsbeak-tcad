// Material Type: CoSi (Cobalt Monosilicide) thermal model
// k = 12.1 W/(m*K) at 300 K (bulk, arXiv:2111.02189); Cp = Dulong-Petit, 6 R per formula unit.

#include "PMI.h"

class GSS_CoSi_Thermal : public PMIC_Thermal
{
private:
  PetscScalar A_SP_HEA;
  PetscScalar B_SP_HEA;
  PetscScalar C_SP_HEA;
  PetscScalar D_SP_HEA;
  PetscScalar F_SP_HEA;
  PetscScalar G_SP_HEA;
  PetscScalar A_TH_CON;
  PetscScalar B_TH_CON;
  PetscScalar C_TH_CON;
  PetscScalar E_TH_CON;
  PetscScalar D_TH_CON;
  void   Thermal_Init()
  {
    A_SP_HEA =  5.730000e+02*J/kg/K;
    B_SP_HEA =  0.000000e+00*J/kg/std::pow(K,2);
    C_SP_HEA =  0.000000e+00*J/kg/std::pow(K,3);
    D_SP_HEA =  0.000000e+00*J/kg*K;
    F_SP_HEA =  0.000000e+00*J/kg/std::pow(K,4);
    G_SP_HEA =  0.000000e+00*J/kg/std::pow(K,5);
    A_TH_CON =  8.260000e+00*cm*K/J*s; // 1 / 0.121 W/(cm*K)
    B_TH_CON =  0.000000e+00*cm/J*s;
    C_TH_CON =  0.000000e+00*cm/J*s/K;
    E_TH_CON =  0.000000e+00;
    D_TH_CON =  0.000000e+00*cm/J*s*std::pow(K,1-E_TH_CON);

#ifdef __CALIBRATE__
    parameter_map.insert(para_item("A.SP.HEA", PARA("A.SP.HEA", "First parameter for the specific heat model", "J/kg/K", J/kg/K, &A_SP_HEA)) );
    parameter_map.insert(para_item("B.SP.HEA", PARA("B.SP.HEA", "Second parameter for the specific heat model", "J/kg/K^2", J/kg/std::pow(K,2), &B_SP_HEA)) );
    parameter_map.insert(para_item("C.SP.HEA", PARA("C.SP.HEA", "Third parameter for the specific heat model", "J/kg/K^3", J/kg/std::pow(K,3), &C_SP_HEA)) );
    parameter_map.insert(para_item("D.SP.HEA", PARA("D.SP.HEA", "Fourth parameter for the specific heat model", "J/kg*K", J/kg*K, &D_SP_HEA)) );
    parameter_map.insert(para_item("F.SP.HEA", PARA("F.SP.HEA", "Fifth parameter for the specific heat model", "J/kg/K^4", J/kg/std::pow(K,4), &F_SP_HEA)) );
    parameter_map.insert(para_item("G.SP.HEA", PARA("G.SP.HEA", "Sixth parameter for the specific heat model", "J/kg/K^5", J/kg/std::pow(K,5), &G_SP_HEA)) );
    parameter_map.insert(para_item("A.TH.CON", PARA("A.TH.CON", "First parameter for the thermal conductivity model", "cm*K/J*s", cm*K/J*s, &A_TH_CON)) );
    parameter_map.insert(para_item("B.TH.CON", PARA("B.TH.CON", "Second parameter for the thermal conductivity model", "cm/J*s", cm/J*s, &B_TH_CON)) );
    parameter_map.insert(para_item("C.TH.CON", PARA("C.TH.CON", "Third parameter for the thermal conductivity model", "cm/J*s/K", cm/J*s/K, &C_TH_CON)) );
    parameter_map.insert(para_item("E.TH.CON", PARA("E.TH.CON", "Fifth parameter for the thermal conductivity model", "-", 1.0, &E_TH_CON)) );
    parameter_map.insert(para_item("D.TH.CON", PARA("D.TH.CON", "Fourth parameter for the thermal conductivity model", "cm/J*s*K^(1-E)", cm/J*s*std::pow(K,1-E_TH_CON), &D_TH_CON)) );
#endif
  }
public:
  PetscScalar HeatCapacity  (const PetscScalar &Tl) const
  {
    return A_SP_HEA + B_SP_HEA*Tl + C_SP_HEA*Tl*Tl + D_SP_HEA/Tl/Tl
           + F_SP_HEA*Tl*Tl*Tl + G_SP_HEA*Tl*Tl*Tl*Tl;
  }
  PetscScalar HeatConduction(const PetscScalar &Tl) const
  {
    return 1.0/(A_TH_CON + B_TH_CON*Tl + C_TH_CON*Tl*Tl + D_TH_CON*std::pow(Tl,E_TH_CON));
  }
  GSS_CoSi_Thermal(const PMIC_Environment &env):PMIC_Thermal(env)
  {
    Thermal_Init();
  }
  ~GSS_CoSi_Thermal() {}
};

extern "C"
{
  DLL_EXPORT_DECLARE  PMIC_Thermal* PMIC_CoSi_Thermal_Default (const PMIC_Environment& env)
  {
    return new GSS_CoSi_Thermal(env);
  }
}
