// Material Type: CoSi2 optical fallback (metallic silicide table, as in TiSi2_Optical.cc)

#include "PMI.h"

class GSS_CoSi2_Optical : public PMIC_Optical
{
private:
  void _init_default_wave_table()
  {
    if(!_wave_table.empty()) _wave_table.clear();
    _wave_table.push_back( RefractionItem(0.2000,  1.20,  2.40) );
    _wave_table.push_back( RefractionItem(0.4000,  1.65,  3.10) );
    _wave_table.push_back( RefractionItem(0.6000,  2.10,  3.80) );
    _wave_table.push_back( RefractionItem(0.8000,  2.30,  4.60) );
    _wave_table.push_back( RefractionItem(1.0000,  2.40,  5.80) );
    _wave_table.push_back( RefractionItem(1.5000,  2.80,  8.50) );
    _wave_table.push_back( RefractionItem(2.0000,  3.40, 11.20) );
    _wave_table.push_back( RefractionItem(5.0000,  7.50, 26.00) );
    _wave_table.push_back( RefractionItem(10.000, 15.00, 48.00) );
  }

public:
  std::complex<PetscScalar> RefractionIndex(PetscScalar lamda, PetscScalar Tl, PetscScalar Eg=0) const
  {
    std::complex<PetscScalar> n(1.0,0.0);
    unsigned int table_size = _wave_table.size();
    if( lamda < _wave_table[0].wavelength*um )
      return std::complex<PetscScalar> (_wave_table[0].RefractionIndexRe, _wave_table[0].RefractionIndexIm);
    if( lamda > _wave_table[table_size-1].wavelength*um )
      return std::complex<PetscScalar> (_wave_table[table_size-1].RefractionIndexRe, _wave_table[table_size-1].RefractionIndexIm);
    for(unsigned int i=0; i<table_size-1; i++)
    {
      if(lamda>=_wave_table[i].wavelength*um && lamda<=_wave_table[i+1].wavelength*um)
      {
        std::complex<PetscScalar> n1(_wave_table[i].RefractionIndexRe, _wave_table[i].RefractionIndexIm);
        std::complex<PetscScalar> n2(_wave_table[i+1].RefractionIndexRe, _wave_table[i+1].RefractionIndexIm);
        PetscScalar d1 = lamda - _wave_table[i].wavelength*um;
        PetscScalar d2 = _wave_table[i+1].wavelength*um - lamda;
        n = (n1*d2 + n2*d1)/(d1+d2);
        break;
      }
    }
    return n;
  }

  GSS_CoSi2_Optical(const PMIC_Environment &env):PMIC_Optical(env) { _init_default_wave_table(); }
  ~GSS_CoSi2_Optical() {}
};

extern "C"
{
  DLL_EXPORT_DECLARE  PMIC_Optical*  PMIC_CoSi2_Optical_Default (const PMIC_Environment& env)
  {
    return new GSS_CoSi2_Optical(env);
  }
}
