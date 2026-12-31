#ifndef __tat_hurkx_h__
#define __tat_hurkx_h__

#include <algorithm>
#include <cmath>

#include "adolc.h"
#include "PMI.h"
#include "physical_unit.h"

/**
 * Trap-assisted tunneling, Hurkx, Klaassen and Knuvers, IEEE TED 39, 331 (1992): in a field F the carriers
 * reach the trap by tunneling too, which divides the Shockley-Read-Hall lifetimes by 1 + Gamma:
 *
 *   Gamma = (dE/kT) Int_0^1 exp(dE/kT u - K u^1.5) du,   K = 4/3 sqrt(2 m dE^3) / (q hbar F)
 *
 * With w = u dE/kT this is  Int_0^a exp(w - b w^1.5) dw  with a = dE/kT and b = sqrt(4/27) F0/F,
 * F0 = sqrt(24 m (kT)^3) / (q hbar), 3.7e5 V/cm for m = 0.25 m0 at 300 K. For F below about F0 it is
 * 2 sqrt(3 pi) (F/F0) exp((F/F0)^2).
 */
namespace TATHurkx
{
  /// nodes and weights of the 32 point Gauss-Legendre rule on [0, 1]
  struct Rule
  {
    enum { N = 32 };
    double x[N], w[N];
    Rule()
    {
      for(int i=0; i<N; ++i)
      {
        double z = std::cos(3.14159265358979323846*(i + 0.75)/(N + 0.5)), d = 1.0;
        for(int it=0; it<100; ++it)
        {
          double p0 = 1.0, p1 = z;
          for(int k=2; k<=N; ++k) { const double p2 = ((2*k - 1)*z*p1 - (k - 1)*p0)/k;  p0 = p1;  p1 = p2; }
          d = N*(z*p1 - p0)/(z*z - 1.0);
          const double dz = p1/d;
          z -= dz;
          if(std::fabs(dz) < 1e-15) break;
        }
        x[i] = 0.5*(1.0 - z);
        w[i] = 1.0/((1.0 - z*z)*d*d);
      }
    }
  };

  /// Gamma(a, b) and its derivatives; the integral runs over v = sqrt(w), where the peak has the same width at every field
  inline double gamma(double a, double b, double & da, double & db)
  {
    static const Rule rule;
    da = db = 0.0;
    if(a <= 0.0) return 0.0;
    // beyond this v the integrand is below exp(-40)
    const double top = std::min(std::sqrt(a), 1.0/b + std::pow(40.0/b, 1.0/3.0));
    double g = 0.0;
    for(int i=0; i<Rule::N; ++i)
    {
      const double v = top*rule.x[i], v2 = v*v;
      // cap the exponent below double overflow (~709) so cryogenic T < 10 K cannot produce inf/NaN in AD
      const double f = rule.w[i]*2.0*v*std::exp(std::min(v2*(1.0 - b*v), 650.0));
      g  += f;
      db -= f*v2*v;
    }
    g *= top;  db *= top;
    da = std::exp(std::min(a*(1.0 - b*std::sqrt(a)), 650.0));
    return g;
  }

  inline PetscScalar gamma(const PetscScalar & a, const PetscScalar & b)
  {
    double da, db;
    return gamma(a, b, da, db);
  }

  inline AutoDScalar gamma(const AutoDScalar & a, const AutoDScalar & b)
  {
    double da, db;
    AutoDScalar g = gamma(a.getValue(), b.getValue(), da, db);
    for(unsigned int i=0; i<AutoDScalar::numdir; ++i)
      g.setADValue(i, da*a.getADValue(i) + db*b.getADValue(i));
    return g;
  }

  inline double value(const PetscScalar & x) { return x; }
  inline double value(const AutoDScalar & x) { return x.getValue(); }
}


/**
 * @return what tunneling adds to the recombination rate Recomb() of the node the band model is mapped to,
 * SRH with the shortened lifetimes less SRH with the plain ones: negative (generation) in reverse bias, 0 in
 * equilibrium. p and n are the classical-equivalent densities, as for bbt_hurkx_factor; F is the size of the field.
 *
 * The trap is at midgap, as in Recomb(). A carrier tunnels at energies between the trap and the band edge of its
 * neutral side (Hurkx's Ecn), which the local density gives: dEn = Ec - Efn where n > nie, else half the gap.
 *
 * Temp: PetscScalar where the lattice temperature is constant, AutoDScalar where it is an unknown.
 */
template <typename Scalar, typename Temp>
inline Scalar tat_hurkx_recombination(PMIS_BandStructure * band, const Scalar & p, const Scalar & n, const Scalar & F, const Temp & Tl)
{
  using PhysicalUnit::kb;
  using PhysicalUnit::e;
  const Temp kT = kb*Tl;
  const Temp F0 = sqrt(24.0*band->TunnelMassTAT()*PhysicalUnit::me*kT*kT*kT)/(e*PhysicalUnit::hbar);
  if(!(TATHurkx::value(F) > 1e-6*TATHurkx::value(F0))) return Scalar(0.0);

  const Scalar T(Tl);
  const Scalar nie = band->nie(p, n, T);
  const Scalar b = 0.3849001794597505*F0/F;            // sqrt(4/27)
  Scalar an = 0.5*(band->Eg(T) - band->EgNarrow(p, n, T))/kT, ap = an;
  if(TATHurkx::value(n) > TATHurkx::value(nie)) an = an - log(n/nie);
  if(TATHurkx::value(p) > TATHurkx::value(nie)) ap = ap - log(p/nie);

  const Scalar cn = band->TAUP(Tl)*(n + nie), cp = band->TAUN(Tl)*(p + nie);
  const Scalar tunnel = cn/(1.0 + TATHurkx::gamma(ap, b)) + cp/(1.0 + TATHurkx::gamma(an, b));
  return (p*n - nie*nie)*(1.0/tunnel - 1.0/(cn + cp));
}

#endif
