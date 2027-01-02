#ifndef __oxide_tunneling_h__
#define __oxide_tunneling_h__

// Tunneling through a thin insulator between two electrodes (Open_TCAD addition, 2026-12-31).
//
// Tsu-Esaki integral over the energy with the WKB transmission of the Franz two-band dispersion in the insulator,
//   k(phi) = sqrt(2 m phi (1 - phi/Eg))/hbar,   phi = conduction band edge of the insulator - E,
// times the reflection of the electrons at the two interfaces (Register, Rosenbaum and Yang, APL 74, 457 (1999)). One mass
// covers thin and thick oxide, conduction and valence band. The Fowler-Nordheim regime is contained: there the
// electron leaves the barrier inside the insulator.
//
// Every function is a template on the number: double for the residual, AutoDScalar for the Jacobian.
// Energies are electron energies in the units of PhysicalUnit (e = 1). Measured data and what does not fit:
// suprem4/doc/gate_tunneling_validation.md

#include <algorithm>
#include <cmath>
#include <vector>

#include "adolc.h"
#include "physical_unit.h"

namespace OxideTunneling
{
  using adtl::AutoDScalar;

  inline double value(double x) { return x; }
  inline double value(const AutoDScalar & x) { return x.getValue(); }

  /// f(x) with the derivative df at x
  inline double chain(double f, double, double) { return f; }
  inline AutoDScalar chain(double f, double df, const AutoDScalar & x) { return f + df*(x - x.getValue()); }

  /// ln(1 + exp(x))
  template <typename T> T softplus(const T & x)
  {
    const double v = value(x);
    if( v > 0 ) return chain(v + std::log1p(std::exp(-v)), 1/(1 + std::exp(-v)), x);
    const double q = v < -700 ? 0.0 : std::exp(v);
    return chain(std::log1p(q), q/(1 + q), x);
  }

  /// 1/(1 + exp(x))
  template <typename T> T fermi(const T & x)
  {
    const double v = value(x), q = std::exp(-std::min(std::fabs(v), 700.0));
    return chain(v > 0 ? q/(1 + q) : 1/(1 + q), -q/((1 + q)*(1 + q)), x);
  }

  /// band edges, quasi-Fermi levels and potential energy of one side; a metal has only Efn
  template <typename T> struct Side
  {
    T Ec, Ev, Efn, Efp;
    T Eins;           // conduction band edge of the insulator at this side
    bool metal;
  };

  struct Insulator
  {
    double Eg;                         // band gap
    double mass;                       // Franz mass
    double t;                          // thickness
    double alpha_cb, alpha_vb, alpha_ve;   // prefactors of the three channels
  };

  /// masses of silicon (100), in m0: the six conduction valleys' supply; the band edges' normal mass; the holes' supply
  const double SUPPLY_CB = 2.05, NORMAL_CB = 0.916, SUPPLY_VB = 0.65;

  /// integral of sqrt(phi (1 - phi/Eg)) from 0 to phi, and that square root
  inline double franz_action(double phi, double Eg)
  {
    const double x = std::min(std::max(phi/Eg, 0.0), 1.0), theta = 2*std::asin(std::sqrt(x));
    return Eg*std::sqrt(Eg)/8*(theta < 1e-3 ? 2.0/3*theta*theta*theta : theta - std::sin(theta)*std::cos(theta));
  }
  inline double franz_k(double phi, double Eg) { return phi <= 0 || phi >= Eg ? 0.0 : std::sqrt(phi*(1 - phi/Eg)); }

  /// ln(transmission) of the barrier that goes from b1 to b2 (insulator band edge - E at the two sides)
  template <typename T> T ln_transmission(const T & b1, const T & b2, const Insulator & ins)
  {
    const double v1 = value(b1), v2 = value(b2), eV = PhysicalUnit::eV;
    const double c = -2*std::sqrt(2*ins.mass)/PhysicalUnit::hbar*ins.t;
    if( std::fabs(v2 - v1) > 0.05*eV )
      return c*(chain(franz_action(v2, ins.Eg), franz_k(v2, ins.Eg), b2) - chain(franz_action(v1, ins.Eg), franz_k(v1, ins.Eg), b1))/(b2 - b1);
    // nearly flat: the difference quotient would lose digits
    static const double x[3] = {0.1127016653792583, 0.5, 0.8872983346207417}, w[3] = {5.0/18, 8.0/18, 5.0/18};
    T sum = 0.0*b1;
    for(int i=0; i<3; ++i)
    {
      const T phi = b1 + (b2 - b1)*x[i];
      const double p = value(phi), k = franz_k(p, ins.Eg);
      if( k > 0 ) sum = sum + w[i]*chain(k, (1 - 2*p/ins.Eg)/(2*k), phi);
    }
    return c*sum;
  }

  /**
   * reflection at one interface for an electron of energy above that side's band edge: 4 vs vo/(vs^2 + vo^2) with the
   * group velocities in the semiconductor and (Franz) in the insulator; phi = insulator band edge - E.
   * Where the electron leaves the barrier inside the insulator there is no such interface: 1, over the energy
   * width airy of the turning point.
   */
  template <typename T> T interface_factor(const T & above, const T & phi, const T & airy, const Insulator & ins)
  {
    using std::sqrt;
    if( value(above) <= 0 ) return 0.0*phi;
    const T u = phi/airy, w = 1.0 - fermi(T(2.0*u)), p = airy*(softplus(u) + 1e-12);
    const T vs = sqrt(2.0*above/(NORMAL_CB*PhysicalUnit::me));
    T x = p/ins.Eg;
    if( value(x) > 0.475 ) x = 0.475 + 0.0*x;        // the velocity of the two-band model diverges at midgap
    const T vo = sqrt(2.0*ins.Eg*x*(1.0 - x)/ins.mass)/(1.0 - 2.0*x);
    return w*4.0*vs*vo/(vs*vs + vo*vo) + (1.0 - w);
  }

  /**
   * integral of f(E) for E from lo to hi (doubles: beyond these f vanishes; T: a band edge). \p at holds the energies
   * where f changes over a few kT. Gauss-Legendre with 8 points between them; no cut within \p first of lo;
   * \p root: f starts like sqrt(E - lo).
   * D(E) is a cheap bound of |f| or of its derivatives' scale: points that cannot matter are left out.
   */
  template <typename T, typename F, typename D>
  T integrate(const T & lo, const T & hi, std::vector<double> at, double first, bool root, const F & f, const D & size)
  {
    static const double X[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
    static const double W[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
    const double l = value(lo), h = value(hi), step = 1e-3*PhysicalUnit::eV;
    T sum = 0.0*lo;
    if( h <= l ) return sum;
    std::sort(at.begin(), at.end());
    std::vector<double> cut(1, l);
    for(size_t i=0; i<at.size(); ++i)
      if( at[i] > l + first && at[i] > cut.back() + step && at[i] < h - step ) cut.push_back(at[i]);
    cut.push_back(h);
    const size_t n = cut.size() - 1;

    struct Point { double x, w; size_t k; double s; };
    std::vector<Point> points;
    points.reserve(8*n);
    double total = 0;
    for(size_t k=0; k<n; ++k)
      for(int i=0; i<8; ++i)
      {
        const double g = 0.5*(1 + (i<4 ? -X[i] : X[i-4]));
        const bool square = root && k == 0;
        Point p;
        p.x = square ? g*g : g;
        p.w = 0.5*W[i%4]*(square ? 2*g : 1.0);
        p.k = k;
        p.s = p.w*(cut[k+1] - cut[k])*size(cut[k] + p.x*(cut[k+1] - cut[k]));
        total += p.s;
        points.push_back(p);
      }
    for(size_t i=0; i<points.size(); ++i)
    {
      const Point & p = points[i];
      if( !(p.s > 1e-14*total) ) continue;
      // only the ends move with the solution
      const T a = p.k == 0 ? lo : T(0.0*lo + cut[p.k]), b = p.k == n-1 ? hi : T(0.0*hi + cut[p.k+1]);
      sum = sum + (p.w*(b - a))*f(T(a + (b - a)*p.x));
    }
    return sum;
  }

  /// energies around a Fermi level where the supply changes
  inline void around(std::vector<double> & at, double Ef, double kT)
  {
    static const double d[] = {-250, -120, -60, -30, -14, -6, -2, 2, 6, 14};
    for(size_t i=0; i<sizeof(d)/sizeof(d[0]); ++i) at.push_back(Ef + d[i]*kT);
  }

  /**
   * band to the same band: the flow from side 1 to side 2 (particles/area/time, times e).
   * holes = false: electrons above both conduction band edges; true: holes below both valence band edges
   */
  template <typename T>
  T same_band(const Side<T> & s1, const Side<T> & s2, const T & kT, const Insulator & ins, bool holes)
  {
    const double sg = holes ? -1.0 : 1.0, kt = value(kT);
    // energies counted into the band
    const T e1 = sg*(holes ? s1.Ev : s1.Ec), e2 = sg*(holes ? s2.Ev : s2.Ec);
    const T f1 = sg*(holes && !s1.metal ? s1.Efp : s1.Efn), f2 = sg*(holes && !s2.metal ? s2.Efp : s2.Efn);
    const T lo = s2.metal ? e1 : s1.metal ? e2 : value(e1) > value(e2) ? e1 : e2;
    const double l = value(lo), fmax = std::max(value(f1), value(f2));
    const T hi = 0.0*lo + std::max(l, fmax) + 36*kt;
    std::vector<double> at;
    around(at, value(f1), kt);
    around(at, value(f2), kt);
    around(at, l, kt);

    // Airy energy of the field, plus a width at flat band
    const T dV = s2.Eins - s1.Eins;
    const double hb = PhysicalUnit::hbar, eV = PhysicalUnit::eV;
    const double c = hb*hb/(2*ins.mass*ins.t*ins.t), q = value(dV)*value(dV) + 1e-6*eV*eV;
    const double a0 = std::pow(c*q, 1.0/3);
    const T airy = chain(a0, a0*2*value(dV)/(3*q), dV) + 0.02*eV;

    struct Size
    {
      double sg, kt, f1, f2, b1, b2; const Insulator & ins;
      double operator()(double E) const
      { return std::exp(ln_transmission(b1 - sg*E, b2 - sg*E, ins))*(softplus((f1 - E)/kt) + softplus((f2 - E)/kt)); }
    } size = {sg, kt, value(f1), value(f2), value(s1.Eins), value(s2.Eins), ins};
    struct Integrand
    {
      const Side<T> & s1, & s2; const T & f1, & f2, & e1, & e2, & kT, & airy; const Insulator & ins; bool holes; double sg;
      T operator()(const T & E) const
      {
        const T b1 = s1.Eins - sg*E, b2 = s2.Eins - sg*E;
        T r = chain_exp(ln_transmission(b1, b2, ins))*(softplus(T((f1 - E)/kT)) - softplus(T((f2 - E)/kT)));
        if( !holes && !s1.metal ) r = r*interface_factor(T(E - e1), b1, airy, ins);
        if( !holes && !s2.metal ) r = r*interface_factor(T(E - e2), b2, airy, ins);
        return r;
      }
      static T chain_exp(const T & x) { const double v = std::exp(std::max(value(x), -700.0)); return chain(v, v, x); }
    } f = {s1, s2, f1, f2, e1, e2, kT, airy, ins, holes, sg};

    const double m = holes ? ins.alpha_vb*SUPPLY_VB : ins.alpha_cb*SUPPLY_CB;
    return m*PhysicalUnit::me*PhysicalUnit::e/(2*M_PI*M_PI*hb*hb*hb)*kT*integrate(lo, hi, at, 1.9*kt, !holes, f, size);
  }

  /**
   * electrons from the valence band of side v to the conduction band of side c, where the two overlap. The momentum
   * along the interface is conserved: at energy E states up to min(E - Ec, Ev - E) take part
   */
  template <typename T>
  T valence_to_conduction(const Side<T> & v, const Side<T> & c, const T & kT, const Insulator & ins)
  {
    T zero = 0.0*kT;
    if( v.metal || c.metal || value(v.Ev) <= value(c.Ec) ) return zero;
    const double kt = value(kT);
    std::vector<double> at;
    around(at, value(v.Efp), kt);
    around(at, value(c.Efn), kt);
    around(at, value(c.Ec), kt);
    struct Size
    {
      double lo, hi, kt, bv, bc; const Insulator & ins;
      double operator()(double E) const { return std::exp(ln_transmission(bv - E, bc - E, ins))*std::min(E - lo, hi - E)/kt; }
    } size = {value(c.Ec), value(v.Ev), kt, value(v.Eins), value(c.Eins), ins};
    struct Integrand
    {
      const Side<T> & v, & c; const T & kT; const Insulator & ins; bool upper;
      T operator()(const T & E) const
      {
        const T x = ln_transmission(T(v.Eins - E), T(c.Eins - E), ins);
        const double p = std::exp(std::max(value(x), -700.0));
        return chain(p, p, x)*(fermi(T((E - v.Efp)/kT)) - fermi(T((E - c.Efn)/kT)))*(upper ? T(v.Ev - E) : T(E - c.Ec));
      }
    } low = {v, c, kT, ins, false}, high = {v, c, kT, ins, true};
    const T mid = 0.5*(v.Ev + c.Ec);
    const double hb = PhysicalUnit::hbar;
    return ins.alpha_ve*SUPPLY_VB*PhysicalUnit::me*PhysicalUnit::e/(2*M_PI*M_PI*hb*hb*hb)
           *(integrate(c.Ec, mid, at, 0.0, false, low, size) + integrate(mid, v.Ev, at, 0.0, false, high, size));
  }
}

#endif
