// Material Type: NiSi optical fallback

#include "PMI.h"

class GSS_NiSi_Optical : public PMIC_Optical
{
private:
  void _init_default_wave_table()
  {
    if(!_wave_table.empty()) _wave_table.clear();
    _wave_table.push_back( RefractionItem(0.2000,  1.25,  2.30) );
    _wave_table.push_back( RefractionItem(0.4000,  1.80,  3.00) );
    _wave_table.push_back( RefractionItem(0.6000,  2.25,  3.70) );
    _wave_table.push_back( RefractionItem(0.8000,  2.55,  4.40) );
    _wave_table.push_back( RefractionItem(1.0000,  2.75,  5.30) );
    _wave_table.push_back( RefractionItem(2.0000,  3.60, 10.20) );
    _wave_table.push_back( RefractionItem(10.000, 14.00, 44.00) );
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

  GSS_NiSi_Optical(const PMIC_Environment &env):PMIC_Optical(env) { _init_default_wave_table(); }
  ~GSS_NiSi_Optical() {}
};

extern "C"
{
  DLL_EXPORT_DECLARE  PMIC_Optical*  PMIC_NiSi_Optical_Default (const PMIC_Environment& env)
  {
    return new GSS_NiSi_Optical(env);
  }
}
