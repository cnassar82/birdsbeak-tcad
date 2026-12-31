/********************************************************************************/
/*  Metal (silicide) - semiconductor barrier shared by every solver's Schottky  */
/*  contact (SchottkyContact) and resistive metal interface                     */
/*  (MetalSchottkyInterface).  2026-12-30.                                      */
/*                                                                              */
/*  The surface potential is  psi = Ve - WF + D.  D (V) is the shift of the      */
/*  barrier by image force and tunnelling: positive where the field lowers the  */
/*  electron barrier (n-type depletion), negative where it lowers the hole      */
/*  barrier (p-type depletion).  One signed shift serves the potential and both */
/*  carriers, so nothing flows at zero bias.                                    */
/*                                                                              */
/*  Field: from Gauss' law on the contact's control volume with the potentials  */
/*  of the current Newton iterate (the nodal E is one bias step old).  The      */
/*  carriers in that volume are taken in equilibrium with the metal at the       */
/*  surface potential: they differ from n and p by J/(q v), below 1 % of a       */
/*  source/drain doping, and with n itself the Newton iterations cycled at such  */
/*  dopings (more n, less field, a higher barrier, less n).                      */
/*                                                                              */
/*  Emission: J = v (n - n0), n0 the density in equilibrium with the metal at    */
/*  the surface potential, from the same band edges as the continuity equation  */
/*  (band-gap narrowing, Fermi statistics).                                     */
/*                                                                              */
/*  Tunnelling: thermionic, thermionic-field and field emission through the     */
/*  image-rounded parabolic barrier of the depletion layer (WKB; Padovani and   */
/*  Stratton, Solid-State Electron. 9, 695 (1966)), V(x) = phi - Ex + ax^2 -    */
/*  c_im/x, written as the lowering D of the thermionic barrier phi that passes */
/*  the same small-signal current: exp(D/kT) = Int G f dE / Int_phi f dE,       */
/*  G = 1 above the barrier top.  The image term is smoothly screened as the    */
/*  depletion width shrinks toward flat-band: D stays within 2 mV of V_bend at   */
/*  small bending (slope up to 1.05), and the shift the solver sees, taken from  */
/*  the solved field, keeps a slope below 1 (0.95 at 1e20 cm^-3).               */
/*  A barrier lowered this way also lowers the depletion field the solver sees; */
/*  the field of the full barrier is recovered from the bending it stands for.  */
/*  Masses: electrons 0.19 (Si transverse mass / complex band structure of      */
/*  Si [111] at CoSi2/Si, arXiv:2403.13986); holes 0.16 (Si light-hole mass;    */
/*  chosen over 0.49 and 0.25 because it matches NiSi/p+ Si of Stavitski et     */
/*  al., IEEE EDL 29, 378 (2008), so that data set is no blind test of it).     */
/********************************************************************************/
#ifndef __schottky_barrier_h__
#define __schottky_barrier_h__

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

#include "asinh.hpp"
#include "petscvec.h"
#include "fvm_node_info.h"
#include "fvm_node_data.h"
#include "mathfunc.h"
#include "physical_unit.h"
#include "semiconductor_region.h"

namespace SchottkyBarrier
{
  /// contact options (BOUNDARY / CONTACT card: Tunneling, Tunnel.Mn, Tunnel.Mp)
  struct Options
  {
    bool        tunneling;
    PetscScalar mn, mp;       // tunnelling masses / m0
    short int boundary;       // id of the contact or interface
    Options(bool t=true, PetscScalar n=0.19, PetscScalar p=0.16, short int id=-1) : tunneling(t), mn(n), mp(p), boundary(id) {}

    /// contact area of a node.  Not outside_boundary_surface_area(): at the end of a contact that includes the
    /// side wall of the metal, which made the field too low there and the current too large (2026-12-30).
    PetscScalar area(const FVM_Node * node) const { return node->boundary_face_area(boundary); }
  };

  /// WKB exponent of the image-rounded parabolic barrier b - E x + a x^2 - c_im/x (V, cm), mass m/m0
  inline double wkb(double b, double E, double a, double c_im, double m)
  {
    const double c = 1.0246e8*std::sqrt(m);      // 2 sqrt(2 m0 q)/hbar, 1/(cm sqrt(V))
    if( b <= 0.0 || E <= 0.0 ) return 0.0;
    if( c_im <= 1e-30 )
    {
      const double r = 2*std::sqrt(a*b)/E;       // 0: triangular; 1: the bulk band edge
      if( r < 0.05 ) return c*2.0/3.0*b*std::sqrt(b)/E*(1 + r*r/5 + 3*r*r*r*r/35);
      const double s = r < 1 ? r - (1-r*r)*std::log((1+r)/(1-r))/2 : 1.0;
      return c*E*E/(8*a*std::sqrt(a))*s;
    }
    double x1 = 0.0, x2 = 0.0, x3 = 0.0;
    bool has_x3 = false;
    if( a <= 1e-30 )
    {
      const double disc = b*b - 4*E*c_im;
      if( disc <= 0.0 ) return 0.0;
      const double sd = std::sqrt(disc);
      x1 = (b - sd)/(2*E);
      x2 = (b + sd)/(2*E);
    }
    else
    {
      // Turning points satisfy a x^3 - E x^2 + b x - c_im = 0 with 0 < x1 < x2 < x3.
      const double p = (3*a*b - E*E)/(3*a*a);
      if( p >= 0.0 ) return 0.0;
      const double r = std::sqrt(-p/3.0);
      const double qc = (-2*E*E*E + 9*a*E*b - 27*a*a*c_im)/(27*a*a*a);
      const double arg = -qc/(2*r*r*r);
      if( arg <= -1.0 || arg >= 1.0 ) return 0.0;
      const double th = std::acos(arg)/3.0, sh = E/(3*a), pi23 = 2.0943951023931953;
      double r0 = sh + 2*r*std::cos(th), r1 = sh + 2*r*std::cos(th + pi23), r2 = sh + 2*r*std::cos(th - pi23);
      if( r0 > r1 ) std::swap(r0, r1);
      if( r1 > r2 ) std::swap(r1, r2);
      if( r0 > r1 ) std::swap(r0, r1);
      if( r0 <= 0.0 || r1 <= r0 ) return 0.0;
      x1 = r0; x2 = r1; x3 = r2; has_x3 = true;
    }
    // Factor sqrt(b - Ex + ax^2 - c_im/x) = sqrt((x-x1)(x2-x)) * sqrt(a(x3-x)/x);
    // 8-point Gauss-Chebyshev 2nd kind eliminates the endpoint square-root singularities.
    static const int M = 8;
    static const double tc[M] = { 0.9396926207859084,  0.7660444431189780,  0.5000000000000000,  0.1736481776669304,
                                 -0.1736481776669304, -0.5000000000000000, -0.7660444431189780, -0.9396926207859084};
    static const double wc[M] = { 0.0408344061509537,  0.1442254611801501,  0.2617993877991494,  0.3385386464212794,
                                  0.3385386464212794,  0.2617993877991494,  0.1442254611801501,  0.0408344061509537};
    const double mid = 0.5*(x1 + x2), half = 0.5*(x2 - x1);
    double s = 0.0;
    for(int k=0; k<M; ++k)
    {
      const double x = mid + half*tc[k];
      s += wc[k]*(has_x3 ? std::sqrt(a*(x3 - x)/x) : std::sqrt(E/x));
    }
    return c*half*half*s;
  }

  /// lowering (V) of a barrier phi (V) at the field sqrt(Q) (V/cm), N (cm-3) in the depletion layer
  inline double lowering(double phi, double Q, double N, double T, double eps_r, double m, bool tunneling)
  {
    if( phi <= 0 || Q <= 0 ) return 0;
    const double q_eps = 1.602177e-19/(eps_r*8.854188e-14);     // V cm
    const double c_im0 = q_eps/(16*3.14159265358979);           // q / (16 pi eps), V cm
    const double kT = 8.617333e-5*T, E = std::sqrt(Q);
    const double a  = 0.5*q_eps*std::max(N, 1e10);
    const double Vbend = Q/(4*a);
    // Classical sqrt(q E/(4 pi eps)) smoothed linearly below 100 V/cm, and screened as the depletion
    // width shrinks toward flat-band (im <= 0.65 V_bend, so 27 a^2 c_im < 0.18 E^3: the barrier keeps its maximum).
    const double im0 = std::sqrt(4*c_im0)*Q/std::pow(Q*Q + 1e8, 0.375);
    double c_im = c_im0*std::pow(Q, 1.5)/std::pow(Q*Q + 1e8, 0.75);
    if( Vbend > 1e-12 )
    {
      const double ts = im0/(0.65*Vbend), ts2 = ts*ts;
      c_im /= std::sqrt(1.0 + ts2*ts2);
    }
    else c_im = 0.0;

    // Exact maximum of V(x) = phi - E x + a x^2 - c_im/x: smaller positive root of 2 a x^3 - E x^2 + c_im = 0
    double im = 0.0;
    if( c_im > 1e-30 )
    {
      double xm = std::sqrt(c_im/E);
      const double x_cap = E/(3*a);
      if( xm > x_cap ) xm = 0.5*x_cap;
      for(int it=0; it<12; ++it)
      {
        const double f  = 2*a*xm*xm*xm - E*xm*xm + c_im;
        const double df = 6*a*xm*xm - 2*E*xm;
        if( std::fabs(df) < 1e-30 ) break;
        const double step = f/df;
        xm = std::max(1e-15, std::min(x_cap, xm - step));
        if( std::fabs(step) <= 1e-12*xm ) break;
      }
      im = E*xm - a*xm*xm + c_im/xm;
    }

    const double top = phi - im;
    // supply integral of the Fermi function above an energy b; a barrier lowered to nothing (which happens
    // during the iterations at source/drain doping) passes a current that grows linearly, not exponentially
    const double I0 = phi > 30*kT ? std::exp(-phi/kT) : std::log1p(std::exp(-phi/kT));
    double I = top > 30*kT ? std::exp(-top/kT) : (top > -30*kT ? std::log1p(std::exp(-top/kT)) : -top/kT);
    if( !tunneling || Q < 1.0 ) return kT*std::log(I/I0);

    static const int n = 24;     // Gauss-Legendre, positive half
    static const double xg[n/2] = {0.0640568928626056,0.1911188674736163,0.3150426796961634,0.4337935076260451,0.5454214713888396,0.6480936519369755,
                                   0.7401241915785544,0.8200019859739029,0.8864155270044011,0.9382745520027328,0.9747285559713095,0.9951872199970213};
    static const double wg[n/2] = {0.1279381953467522,0.1258374563468283,0.1216704729278034,0.1155056680537256,0.1074442701159656,0.0976186521041139,
                                   0.0861901615319533,0.0733464814110803,0.0592985849154368,0.0442774388174198,0.0285313886289337,0.0123412297999872};

    // Exact bulk band-edge minimum of V(x) near W = E/(2a) (where turning points x2 and x3 coalesce)
    double v_bot = phi - Vbend;
    if( c_im > 1e-30 )
    {
      double xmin = E/(2*a);
      const double x_lo = E/(3*a);
      for(int it=0; it<8; ++it)
      {
        const double f  = 2*a*xmin*xmin*xmin - E*xmin*xmin + c_im;
        const double df = 6*a*xmin*xmin - 2*E*xmin;
        if( std::fabs(df) < 1e-30 ) break;
        const double step = f/df;
        xmin = std::max(x_lo, xmin - step);
        if( std::fabs(step) <= 1e-12*xmin ) break;
      }
      v_bot = phi - E*xmin + a*xmin*xmin - c_im/xmin;
    }

    // energies below the top that count: down to the bulk band edge, 12 kT below the Fermi level,
    // and to where the transmission (at least as small as the triangular barrier's) is below 1e-17
    const double C  = 1.0246e8*std::sqrt(m)*2.0/3.0;
    double umax = std::pow(E/(C*kT), 2) + std::pow(40*E/C, 2.0/3.0);
    umax = std::min(umax, std::max(top, 0.0) + 12*kT);
    umax = std::min(umax, std::max(top - v_bot, 0.0));

    // two panels: the peak moves from the top (thermionic) to the Fermi level (field emission)
    for(int panel=0; panel<2 && umax>0; ++panel)
    {
      const double h = 0.25*umax, mid = (panel ? 0.75 : 0.25)*umax;
      for(int i=0; i<n; ++i)
      {
        const double u = mid + (i<n/2 ? -h*xg[i] : h*xg[i-n/2]);
        const double x = (top-u)/kT;
        const double f = x > 30 ? std::exp(-x) : 1.0/(1.0+std::exp(x));
        I += wg[i%(n/2)]*h/kT*f*std::exp(-wkb(im + u, E, a, c_im, m));
      }
    }
    return kT*std::log(I/I0);
  }

  /// band bending v (kT, > 0 in depletion) of a doped layer from its surface field: with y = E|E| eps/(2 q N kT),
  /// |y| = v + exp(-v) - 1  (depletion approximation with the majority carriers in equilibrium)
  inline double bending(double y)
  {
    const double a = std::fabs(y);
    if( a < 1e-12 ) return y < 0 ? -std::sqrt(2*a) : std::sqrt(2*a);
    double v = y > 0 ? a + std::min(1.0, std::sqrt(2*a)) : -std::min(std::sqrt(2*a), std::log(2+2*a));
    for(int i=0; i<40; ++i)
    {
      const double ev = std::exp(-v), d = (v + ev - 1 - a)/(1 - ev);
      v -= d;
      if( std::fabs(d) < 1e-13*(1+std::fabs(v)) ) break;
    }
    return v;
  }

  /// signed shift D (V): en, field out of the semiconductor into the metal (V/cm); vd = psi+WF-Ve (V);
  /// doping, net (cm-3); phin, phip, the electron and hole barriers (V)
  inline double shift(double en, double vd, double doping, double phin, double phip, double T, double eps_r, const Options & o)
  {
    double Q = en*std::fabs(en);
    if( o.tunneling && doping != 0 )
    {
      // The field of the full barrier.  Its bending is the solver's (from the surface field) plus the lowering
      // itself, a sum that depends on the bias alone: so there is one solution, and Newton finds it at once.
      const double sg = doping > 0 ? 1 : -1, kT = 8.617333e-5*T, k = 2*1.602177e-19/(eps_r*8.854188e-14)*std::fabs(doping);
      const double v = bending(sg*Q/(k*kT)) + sg*vd/kT;
      if( v > 0 ) Q = sg*k*kT*(v < 1e-4 ? v*v/2 : v + std::exp(-v) - 1);
      else if( sg*Q > 0 ) Q = 0;
    }
    const bool   electrons = Q > 0;
    const double N   = (electrons ? doping : -doping);
    // majority carriers piled up at a low barrier: the barrier top is at the metal itself, the field does not lower it
    if( N < 0 && (electrons ? phin > phip : phip > phin) ) return 0;
    const double phi = electrons ? phin : phip;
    const double d   = lowering(phi, std::fabs(Q), std::max(N, 0.0), T, eps_r, electrons ? o.mn : o.mp, o.tunneling);
    return electrons ? d : -d;
  }


  inline double value(double x)              { return x; }
  inline double value(const AutoDScalar & x) { return x.getValue(); }

  /**
   * n/Nc at the reduced Fermi level eta, as the inverse of the relation the drift-diffusion fluxes use
   * (Ec - kT ln gamma_f(n/Nc)). fermi_half(eta) differs from it by up to 0.4 %, which left a net current
   * of 0.1 % of the saturation current in equilibrium.
   */
  template <typename Scalar>
  inline Scalar degenerate_density(const Scalar & eta)
  {
    const double target = value(eta);
    double l = std::log(fermi_half(target)), slope = 1.0;
    for(int i=0; i<20; ++i)
    {
      const double g = l - std::log(gamma_f(std::exp(l))) - target;
      slope = 1.0 - (std::log(gamma_f(std::exp(l+1e-4))) - std::log(gamma_f(std::exp(l-1e-4))))/2e-4;
      l -= g/slope;
      if( std::abs(g) < 1e-13*(1.0+std::abs(target)) ) break;
    }
    return exp(l + (eta - target)/slope);
  }

  /// electrons and holes in equilibrium with the metal; phi (V) is the electrostatic potential at the surface,
  /// from the metal's Fermi level, with the band edges of the continuity equations
  template <typename Scalar>
  inline Scalar electrons(const SemiconductorSimulationRegion * region, const FVM_NodeData * data,
                          const Scalar & phi, const Scalar & n, const Scalar & p, const Scalar & T)
  {
    using namespace PhysicalUnit;
    const Scalar Nc  = region->material()->band->Nc(T);
    const Scalar eta = (e*phi + data->affinity() - data->dEcStrain() + region->material()->band->EgNarrowToEc(p, n, T))/(kb*T);
    if( region->get_advanced_model()->Fermi ) return Nc*degenerate_density(eta);
    return Nc*exp(eta);
  }

  template <typename Scalar>
  inline Scalar holes(const SemiconductorSimulationRegion * region, const FVM_NodeData * data,
                      const Scalar & phi, const Scalar & n, const Scalar & p, const Scalar & T)
  {
    using namespace PhysicalUnit;
    const Scalar Nv  = region->material()->band->Nv(T);
    const Scalar Eg  = region->material()->band->Eg(T);
    const Scalar eta = -(e*phi + data->affinity() - data->dEvStrain() + Eg - region->material()->band->EgNarrowToEv(p, n, T))/(kb*T);
    if( region->get_advanced_model()->Fermi ) return Nv*degenerate_density(eta);
    return Nv*exp(eta);
  }


  /// D and its derivatives at one contact node (scaled units, like the solver's unknowns)
  struct State
  {
    PetscScalar D, dV, dVe, dT;
    PetscScalar dv;           // part of dV that comes with V-Ve (and not with the neighbours)
    std::vector< std::pair<const FVM_Node *, PetscScalar> > dVnb;    // neighbour potentials
  };

  /// Space-charge contribution to the surface normal field (scaled V/cm) from Gauss's law on the
  /// contact's control volume, with carriers in equilibrium with the metal at phi_v = V - Ve.
  /// Exact (vol/S) on a resolved mesh, smoothly bounded by the 1D depletion/Debye screening depth
  /// so coarse or wedge-shaped Voronoi cells (vol/S >> W_dep) cannot invent unphysical fields.
  /// The depth is that of the bending still left at the surface, phi_maj - Vn - |D|: shift() adds the
  /// part of D again.  With the full barrier here (until 2026-12-30) D counted twice, and a contact on
  /// 10-20 nm rows at 1e19 cm^-3 carried 30 times too much current.
  inline PetscScalar cv_charge_field(const SemiconductorSimulationRegion * region, const FVM_NodeData * data,
                                     PetscScalar phi_v, PetscScalar n, PetscScalar p, PetscScalar T,
                                     PetscScalar d_cv, PetscScalar phi_maj, PetscScalar WF)
  {
    using namespace PhysicalUnit;
    const PetscScalar big = 1e3*std::pow(cm, -3)*1e20;
    const PetscScalar ns  = std::min(electrons<PetscScalar>(region, data, phi_v, n, p, T), big);
    const PetscScalar ps  = std::min(holes<PetscScalar>(region, data, phi_v, n, p, T), big);
    const PetscScalar N   = std::max(std::fabs(data->Net_doping()), 1e10*std::pow(cm, -3));
    const PetscScalar cs  = ns + ps;
    const PetscScalar eps = data->eps();
    const bool donor = data->Net_doping() >= 0.0;
    const PetscScalar Nb   = donor ? region->material()->band->Nc(T) : region->material()->band->Nv(T);
    const PetscScalar bend = phi_maj + kb*T/e*std::log(N/Nb) - (donor ? 1.0 : -1.0)*(phi_v + WF);
    const PetscScalar d_phys = std::sqrt(2.0*eps/e*(std::max(bend, PetscScalar(0.0))*N/((N+cs)*(N+cs)) + (kb*T/e)/(N+cs)));
    const PetscScalar r   = d_cv/d_phys, r2 = r*r;
    const PetscScalar d_eff = r > 1e6 ? d_phys : d_cv/std::pow(1.0 + r2*r2, 0.25);
    return e*(data->Net_doping() + ps - ns)*d_eff/eps;
  }

  /**
   * x: the solution array of the running solver (psi at local_offset()+psi_offset), or NULL to take
   * the potentials stored on the nodes.  The region's material must be mapped to this node.
   */
  inline State state(const FVM_Node * node, const SemiconductorSimulationRegion * region, const Options & o,
                     PetscScalar WF, PetscScalar V, PetscScalar n, PetscScalar p, PetscScalar T, PetscScalar Ve,
                     const PetscScalar * x, bool jacobian, unsigned int psi_offset=0)
  {
    using namespace PhysicalUnit;
    State s;
    s.D = s.dV = s.dVe = s.dT = s.dv = 0;

    const FVM_NodeData * data = node->node_data();
    const PetscScalar eps = data->eps(), S = o.area(node), vol = node->volume();
    if( S <= 0 ) return s;

    const PetscScalar chi = data->affinity()/e;
    const PetscScalar dEc = (region->material()->band->EgNarrowToEc(p, n, T) - data->dEcStrain())/e;
    const PetscScalar dEv = (region->material()->band->EgNarrowToEv(p, n, T) + data->dEvStrain())/e;
    const PetscScalar Eg  = region->material()->band->Eg(T)/e;

    const double uE = PhysicalUnit::V/cm, u3 = std::pow(cm, -3);
    const double dop  = data->Net_doping()/u3;
    const double phin = (WF - chi - dEc)/PhysicalUnit::V, phip = (Eg - dEv - WF + chi)/PhysicalUnit::V;
    const PetscScalar d_cv    = vol/S;
    const PetscScalar phi_maj = (dop >= 0.0 ? phin : phip)*PhysicalUnit::V;

    PetscScalar lap_flux = 0, laplace = 0;
    FVM_Node::fvm_neighbor_node_iterator it = node->neighbor_node_begin();
    for(; it != node->neighbor_node_end(); ++it)
    {
      const FVM_Node * nb = (*it).first;
      const PetscScalar g    = node->cv_surface_area(nb)/(*(node->root_node()) - *(nb->root_node())).size();
      const PetscScalar V_nb = x ? x[nb->local_offset()+psi_offset] : nb->node_data()->psi();
      lap_flux += g*(V_nb - V);
      laplace  += g;
      if( jacobian ) s.dVnb.push_back( std::make_pair(nb, g/S) );
    }

    const PetscScalar q_field = cv_charge_field(region, data, V - Ve, n, p, T, d_cv, phi_maj, WF);
    const double en = (q_field + lap_flux/S)/uE, vd = (V + WF - Ve)/PhysicalUnit::V;
    const double t = T/K, er = eps/eps0;

    s.D = shift(en, vd, dop, phin, phip, t, er, o)*PhysicalUnit::V;
    if( !jacobian ) return s;

    const double he = 1e-4*std::fabs(en) + 0.1, hv = 1e-6;
    const double de = (shift(en+he, vd, dop, phin, phip, t, er, o) - shift(en-he, vd, dop, phin, phip, t, er, o))/(2*he)
                      *PhysicalUnit::V/uE;                        // dD/dE, scaled
    const double dv = (shift(en, vd+hv, dop, phin, phip, t, er, o) - shift(en, vd-hv, dop, phin, phip, t, er, o))/(2*hv);
    s.dT  = (shift(en, vd, dop, phin, phip, t+0.01, er, o) - shift(en, vd, dop, phin, phip, t-0.01, er, o))/0.02*PhysicalUnit::V/K;
    const PetscScalar h = 1e-5*PhysicalUnit::V;
    const PetscScalar dq_dV = (cv_charge_field(region, data, V-Ve+h, n, p, T, d_cv, phi_maj, WF)
                             - cv_charge_field(region, data, V-Ve-h, n, p, T, d_cv, phi_maj, WF))/(2*h);
    s.dv  = dv + de*dq_dV;
    s.dV  = -de*laplace/S + s.dv;
    s.dVe = -s.dv;
    for(unsigned int i=0; i<s.dVnb.size(); ++i) s.dVnb[i].second *= de;
    return s;
  }


  /// The same for the Poisson solver.  Without it that solver kept the full barrier, and a drift-diffusion
  /// solve started from its solution did not converge on source/drain doping.
  inline State poisson_state(const FVM_Node * node, const SemiconductorSimulationRegion * region, const Options & o,
                             PetscScalar WF, PetscScalar V, PetscScalar T, PetscScalar Ve, const PetscScalar * x, bool jacobian)
  {
    using namespace PhysicalUnit;
    const FVM_NodeData * data = node->node_data();
    region->material()->mapping(node->root_node(), data, 0.0);
    const PetscScalar ni = region->material()->band->ni(T);
    const PetscScalar Vi = V + data->affinity()/e + data->Eg()/(2*e) + kb*T*std::log(data->Nc()/data->Nv())/(2*e);
    const PetscScalar arg = std::max(PetscScalar(-100.0), std::min(PetscScalar(100.0), e/(kb*T)*Vi));
    const PetscScalar n = ni*std::exp(arg), p = ni*std::exp(-arg);
    return state(node, region, o, WF, V, n, p, T, Ve, x, jacobian, 0);
  }


  /// After a Poisson solve: the carriers of its potential on every node of the region.  Otherwise they stay
  /// at charge neutrality, and with the depletion layer of a heavily doped contact that is too poor a start
  /// for the drift-diffusion equations.
  inline void poisson_carriers(SimulationRegion * r, PetscScalar T)
  {
    using namespace PhysicalUnit;
    SemiconductorSimulationRegion * region = dynamic_cast<SemiconductorSimulationRegion *>(r);
    if( !region ) return;
    SimulationRegion::local_node_iterator it = region->on_local_nodes_begin();
    for(; it != region->on_local_nodes_end(); ++it)
    {
      FVM_NodeData * data = (*it)->node_data();
      region->material()->mapping((*it)->root_node(), data, 0.0);
      const PetscScalar ni = region->material()->band->ni(T);
      const PetscScalar Vi = data->psi() + data->affinity()/e + data->Eg()/(2*e) + kb*T*std::log(data->Nc()/data->Nv())/(2*e);
      data->n() = ni*std::exp( e/(kb*T)*Vi);
      data->p() = ni*std::exp(-e/(kb*T)*Vi);
    }
  }


  /// D as an AD value (the neighbours' part goes in with add_neighbors)
  inline AutoDScalar shift_ad(const State & s, const AutoDScalar & V, const AutoDScalar & n, const AutoDScalar & p,
                              const AutoDScalar & T, const AutoDScalar & Ve)
  {
    return s.D + s.dV*(V - V.getValue()) + s.dVe*(Ve - Ve.getValue()) + s.dT*(T - T.getValue());
  }

  /// neighbour potentials in a row whose equation contains D with the derivative dF_dD
  template <typename Matrix>
  inline void add_neighbors(Matrix * jac, PetscInt row, const State & s, PetscScalar dF_dD, unsigned int psi_offset=0)
  {
    for(unsigned int i=0; i<s.dVnb.size(); ++i)
      jac->add( row, s.dVnb[i].first->global_offset()+psi_offset, dF_dD*s.dVnb[i].second );
  }

  /**
   * dI/dx and -dF/dVe of a voltage-driven electrode (the Electrode_Trace functions), the parts that come
   * with D.  In the potential row  d(psi-Ve) = dD,  so the electrode voltage drops out of the current:
   * dD = (field part)/(1-dv).  I, Fn and Fp by D: dI (scaled to the device width), dFn, dFp.
   */
  inline void trace(Vec pdI_pdx, Vec pdF_pdV, const FVM_Node * node, const State & s, PetscScalar dI,
                    PetscScalar dFn, PetscScalar dFp, unsigned int psi_offset, unsigned int n_offset, unsigned int p_offset,
                    int T_offset=-1)
  {
    const PetscInt g = node->global_offset();
    const PetscScalar d = 1.0 - s.dv;
    const PetscScalar denom = std::fabs(d) > 1e-6 ? d : (d >= 0.0 ? 1e-6 : -1e-6);
    const PetscScalar c = dI/denom;
    VecSetValue(pdI_pdx, g+psi_offset, c*(s.dV - s.dv), ADD_VALUES);
    if( T_offset >= 0 ) VecSetValue(pdI_pdx, g+T_offset, c*s.dT, ADD_VALUES);
    for(unsigned int i=0; i<s.dVnb.size(); ++i)
      VecSetValue(pdI_pdx, s.dVnb[i].first->global_offset()+psi_offset, c*s.dVnb[i].second, ADD_VALUES);
    VecSetValue(pdF_pdV, g+psi_offset, 1.0 + s.dVe, ADD_VALUES);
    VecSetValue(pdF_pdV, g+n_offset,  -dFn*s.dVe,   ADD_VALUES);
    VecSetValue(pdF_pdV, g+p_offset,   dFp*s.dVe,   ADD_VALUES);
  }


  /// Emission currents into the semiconductor's electrons and holes per area (signs of the former
  /// SchottyJsn and SchottyJsp).  The densities in equilibrium with the metal follow from the barrier
  /// WF, D and not from psi: a potential clipped by Newton damping must not enter the exponential.
  template <typename Scalar>
  inline Scalar Jn(const SemiconductorSimulationRegion * region, const FVM_NodeData * data,
                   PetscScalar WF, const Scalar & D, const Scalar & n, const Scalar & p, const Scalar & T)
  {
    const Scalar phi = D - WF;
    return -region->material()->band->ARichN()*T*T/region->material()->band->Nc(T)*(n - electrons<Scalar>(region, data, phi, n, p, T));
  }

  template <typename Scalar>
  inline Scalar Jp(const SemiconductorSimulationRegion * region, const FVM_NodeData * data,
                   PetscScalar WF, const Scalar & D, const Scalar & n, const Scalar & p, const Scalar & T)
  {
    const Scalar phi = D - WF;
    return region->material()->band->ARichP()*T*T/region->material()->band->Nv(T)*(p - holes<Scalar>(region, data, phi, n, p, T));
  }

  /// the derivatives of Jn and Jp to D
  inline std::pair<PetscScalar, PetscScalar> dJ(const SemiconductorSimulationRegion * region, const FVM_NodeData * data,
                                                PetscScalar WF, PetscScalar D, PetscScalar n, PetscScalar p, PetscScalar T)
  {
    const PetscScalar h = 1e-5*PhysicalUnit::V;
    return std::make_pair( (Jn<PetscScalar>(region, data, WF, D+h, n, p, T) - Jn<PetscScalar>(region, data, WF, D-h, n, p, T))/(2*h),
                           (Jp<PetscScalar>(region, data, WF, D+h, n, p, T) - Jp<PetscScalar>(region, data, WF, D-h, n, p, T))/(2*h) );
  }
}

#endif
