// Carrier traps of the semiconductors: one implementation for all materials (2026-12-31). It was six copies, from the GSS
// material database by Gong Ding.
//
// A trap level of the density N at the energy E_t above the intrinsic level holds n_t electrons:
//
//   dn_t/dt = s_n v n (N - n_t) - s_n v n_1 n_t - s_p v p n_t + s_p v p_1 (N - n_t)
//   n_1 = n_i exp(E_t/kT)/g,  p_1 = n_i exp(-E_t/kT) g,  v = 1e7 cm/s sqrt(T/300 K)
//
// g: degeneracy of the occupied over that of the empty level (gn of the card; gp is 1/g). One number for both carriers, so that
// n_1 p_1 = n_i^2: with two free ones, as up to 2027-01-01, the traps recombined in equilibrium.
//
// The time derivative is the one the solver uses for the carriers (set_time), so that charge is conserved exactly.

#ifndef __PMI_trap_h__
#define __PMI_trap_h__

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "point.h"
#include "PMI.h"

class TrapLevels : public PMIS_Trap
{
private:

  /// a kind of trap, as a PMI card gives it
  struct Spec
  {
    TrapChargeType charge;
    TrapType type;
    std::string profile;         // the density (times prefactor) is this variable of the nodes
    std::string interface;       // for interface traps: the density is that of this interface
    PetscScalar density;         // bulk: everywhere in the region; interface: on that interface
    PetscScalar prefactor;
    PetscScalar E_t, sigma_n, sigma_p, g;
    Spec() : charge(Neutral), type(Bulk), density(0), prefactor(1), E_t(0), sigma_n(0), sigma_p(0), g(1) {}
  };

  /// the traps of one kind at one place
  struct Trap
  {
    int spec;
    PetscScalar N, n_t;
    AutoDScalar n_t_AD;
    PetscScalar last[3];         // n_t of the accepted steps, the latest first
    Trap(int s, PetscScalar density, PetscScalar n) : spec(s), N(density), n_t(n), n_t_AD(n) { last[0] = last[1] = last[2] = n; }
  };

  typedef std::vector<Trap> Traps;
  typedef std::map<TrapLocation, Traps, TrapLocationComp> Store;

  std::vector<Spec> _specs;
  Store _store;

  // the place of the last lookup: the solvers ask five times in a row for the same one
  const Point * _last_point;
  bool _last_bulk;
  Traps * _last_traps;

  /// the traps at the present node, NULL: none
  Traps * _here(const bool bulk)
  {
    if( _last_point != *pp_point || _last_bulk != bulk )
    {
      _last_point = *pp_point;
      _last_bulk = bulk;
      const Point & p = **pp_point;
      Store::iterator it = _store.find(TrapLocation(p.x(), p.y(), p.z(), bulk ? Bulk : Interface));
      _last_traps = it == _store.end() ? NULL : &it->second;
    }
    return _last_traps;
  }

  void _forget() { _last_point = NULL; _last_traps = NULL; }

  /// the present node has traps of this kind. They are made again for every PMI card, also one that only prints or has an error
  bool _has(const int spec)
  {
    if( const Traps * traps = _here(_specs[spec].type == Bulk) )
      for(Traps::const_iterator t=traps->begin(); t!=traps->end(); ++t)
        if( t->spec == spec ) return true;
    return false;
  }

  static PetscScalar & _occupancy(Trap & t, const PetscScalar &) { return t.n_t; }
  static AutoDScalar & _occupancy(Trap & t, const AutoDScalar &) { return t.n_t_AD; }

  /// capture and emission of one kind of carrier, each to be multiplied by the electrons or the empty places in the trap
  template <class S> struct Rates { S capture, emission; };

  /// the same 1e7 cm/s for electrons and holes of every material: the cross sections belong to this velocity
  template <class S> S _velocity(const S & Tl) const { return 1.0e7*cm/s*sqrt(Tl/300/K); }

  /// a density of an unfinished Newton step may be negative, and the sum of the rates then zero
  template <class S> static S _positive(const S & x) { return x < 0.0 ? S(0.0) : x; }

  /// exp(x) that stays a number: below 10 K the levels are more than 700 kT from midgap
  template <class S> static S _exp(const S & x) { return x > 690.0 ? S(std::exp(690.0)) : S(exp(x)); }

  /// the occupancy of these rates. Without any rate (one kind of carrier is captured, and there is none of it) it stays what it was
  template <class S> static S _share(const S & filled, const S & all, const PetscScalar before) { return all > 0.0 ? S(filled/all) : S(before); }

  template <class S> Rates<S> _electrons(const Trap & trap, const S & n, const S & ni, const S & Tl) const
  {
    const Spec & t = _specs[trap.spec];
    const S v = _velocity(Tl);
    Rates<S> r;
    r.capture = t.sigma_n*v*_positive(n);
    r.emission = t.sigma_n*v/t.g*ni*_exp(S(t.E_t/kb/Tl));
    return r;
  }

  template <class S> Rates<S> _holes(const Trap & trap, const S & p, const S & ni, const S & Tl) const
  {
    const Spec & t = _specs[trap.spec];
    const S v = _velocity(Tl);
    Rates<S> r;
    r.capture = t.sigma_p*v*_positive(p);
    r.emission = t.sigma_p*v*t.g*ni*_exp(S(-t.E_t/kb/Tl));
    return r;
  }

  template <class S> void _calculate(const bool bulk, const S & p, const S & n, const S & ni, const S & Tl)
  {
    Traps * traps = _here(bulk);
    if( !traps ) return;
    for(Traps::iterator t=traps->begin(); t!=traps->end(); ++t)
    {
      const Rates<S> rn = _electrons(*t, n, ni, Tl), rp = _holes(*t, p, ni, Tl);
      _occupancy(*t, n) = _share(S(t->N*(rn.capture + rp.emission) - _time[1]*t->last[0] - _time[2]*t->last[1]),
                                 S(rn.capture + rn.emission + rp.capture + rp.emission + _time[0]), t->last[0]);
    }
  }

  template <class S> S _charge(const bool bulk, const S & zero)
  {
    S Q = zero;
    if( Traps * traps = _here(bulk) )
      for(Traps::iterator t=traps->begin(); t!=traps->end(); ++t)
      {
        const TrapChargeType type = _specs[t->spec].charge;
        if( type == Acceptor ) Q = Q - _occupancy(*t, zero);                     // neutral when empty
        else if( type == Donor ) Q = Q + (t->N - _occupancy(*t, zero));          // neutral when occupied
      }
    return Q*e;
  }

  template <class S> S _electron_rate(const bool bulk, const S & n, const S & ni, const S & Tl)
  {
    S R = 0.0;
    if( Traps * traps = _here(bulk) )
      for(Traps::iterator t=traps->begin(); t!=traps->end(); ++t)
      {
        const Rates<S> r = _electrons(*t, n, ni, Tl);
        R += r.capture*(t->N - _occupancy(*t, n)) - r.emission*_occupancy(*t, n);
      }
    return R;
  }

  template <class S> S _hole_rate(const bool bulk, const S & p, const S & ni, const S & Tl)
  {
    S R = 0.0;
    if( Traps * traps = _here(bulk) )
      for(Traps::iterator t=traps->begin(); t!=traps->end(); ++t)
      {
        const Rates<S> r = _holes(*t, p, ni, Tl);
        R += r.capture*_occupancy(*t, p) - r.emission*(t->N - _occupancy(*t, p));
      }
    return R;
  }

  /// a captured electron gives the lattice its energy above the trap level, a captured hole its energy below. E_t counts from the
  /// intrinsic level: E_c - E_i = E_g/2 + kT/2 ln(Nc/Nv), E_i - E_v = E_g/2 - kT/2 ln(Nc/Nv)
  template <class S> S _heat(const bool bulk, const S & p, const S & n, const S & ni, const S & Tp, const S & Tn, const S & Tl,
                             const S & EcEi, const S & EiEv)
  {
    S H = 0.0;
    if( Traps * traps = _here(bulk) )
      for(Traps::iterator t=traps->begin(); t!=traps->end(); ++t)
      {
        const Rates<S> rn = _electrons(*t, n, ni, Tl), rp = _holes(*t, p, ni, Tl);
        const PetscScalar E_t = _specs[t->spec].E_t;
        const S & n_t = _occupancy(*t, n);
        H += (rn.capture*(t->N - n_t) - rn.emission*n_t)*(1.5*kb*Tn + EcEi - E_t);
        H += (rp.capture*n_t - rp.emission*(t->N - n_t))*(1.5*kb*Tp + EiEv + E_t);
      }
    return H;
  }

  /// new traps at the present node; acceptors start empty, donors full, until the first solve gives the occupancy
  void _add(const int spec, const PetscScalar N)
  {
    const Spec & t = _specs[spec];
    const Point & p = **pp_point;
    _store[TrapLocation(p.x(), p.y(), p.z(), t.type)].push_back(
        Trap(spec, N, t.charge == Acceptor ? 0.0 : t.charge == Donor ? N : 0.5*N));
    _forget();
  }

  static std::string _lower(std::string s)
  {
    std::transform(s.begin(), s.end(), s.begin(), ::tolower);
    return s;
  }

  int _error(const std::string & text)
  {
    _calibrate_error_info += "Trap: " + text + ". This card is ignored.\n";
    return 1;
  }

public:

  TrapLevels(const PMIS_Environment & env, const std::string & material) : PMIS_Trap(env), _last_point(NULL), _last_bulk(true), _last_traps(NULL)
  {
    PMI_Info = "This is the Default carrier trapping model of " + material;
  }

  PetscScalar Charge(const bool bulk)   { return _charge(bulk, PetscScalar(0.0)); }
  AutoDScalar ChargeAD(const bool bulk) { return _charge(bulk, AutoDScalar(0.0)); }

  PetscScalar ElectronTrapRate(const bool bulk, const PetscScalar &n, const PetscScalar &ni, const PetscScalar &Tl) { return _electron_rate(bulk, n, ni, Tl); }
  AutoDScalar ElectronTrapRate(const bool bulk, const AutoDScalar &n, const AutoDScalar &ni, const AutoDScalar &Tl) { return _electron_rate(bulk, n, ni, Tl); }
  PetscScalar HoleTrapRate(const bool bulk, const PetscScalar &p, const PetscScalar &ni, const PetscScalar &Tl) { return _hole_rate(bulk, p, ni, Tl); }
  AutoDScalar HoleTrapRate(const bool bulk, const AutoDScalar &p, const AutoDScalar &ni, const AutoDScalar &Tl) { return _hole_rate(bulk, p, ni, Tl); }

  PetscScalar TrapHeat(const bool bulk, const PetscScalar &p, const PetscScalar &n, const PetscScalar &ni, const PetscScalar &Tp, const PetscScalar &Tn, const PetscScalar &Tl, const PetscScalar &EcEi, const PetscScalar &EiEv)
  { return _heat(bulk, p, n, ni, Tp, Tn, Tl, EcEi, EiEv); }
  AutoDScalar TrapHeat(const bool bulk, const AutoDScalar &p, const AutoDScalar &n, const AutoDScalar &ni, const AutoDScalar &Tp, const AutoDScalar &Tn, const AutoDScalar &Tl, const AutoDScalar &EcEi, const AutoDScalar &EiEv)
  { return _heat(bulk, p, n, ni, Tp, Tn, Tl, EcEi, EiEv); }

  void Calculate(const bool bulk, const PetscScalar &p, const PetscScalar &n, const PetscScalar &ni, const PetscScalar &Tl) { _calculate(bulk, p, n, ni, Tl); }
  void Calculate(const bool bulk, const AutoDScalar &p, const AutoDScalar &n, const AutoDScalar &ni, const AutoDScalar &Tl) { _calculate(bulk, p, n, ni, Tl); }

  void Update(const bool bulk, const PetscScalar &p, const PetscScalar &n, const PetscScalar &ni, const PetscScalar &Tl)
  {
    _calculate(bulk, p, n, ni, Tl);
    if( Traps * traps = _here(bulk) )
      for(Traps::iterator t=traps->begin(); t!=traps->end(); ++t)
      {
        t->last[2] = t->last[1];
        t->last[1] = t->last[0];
        t->last[0] = t->n_t;
      }
  }

  bool Dynamic(const bool bulk, const PetscScalar &p, const PetscScalar &n, const PetscScalar &ni, const PetscScalar &Tp, const PetscScalar &Tn,
               const PetscScalar &Tl, const PetscScalar &EcEi, const PetscScalar &EiEv, const PetscScalar &omega, const unsigned int n_dir,
               std::complex<PetscScalar> * charge, std::complex<PetscScalar> * electron, std::complex<PetscScalar> * hole,
               std::complex<PetscScalar> * heat)
  {
    if( Traps * traps = _here(bulk) )
      for(Traps::iterator t=traps->begin(); t!=traps->end(); ++t)
      {
        const Rates<PetscScalar> rn = _electrons(*t, n, ni, Tl), rp = _holes(*t, p, ni, Tl);
        const PetscScalar An = rn.capture + rn.emission, Ap = rp.capture + rp.emission, E_t = _specs[t->spec].E_t;
        const std::complex<PetscScalar> lag = -std::complex<PetscScalar>(0, omega)/std::complex<PetscScalar>(An + Ap, omega);
        for(unsigned int i=0; i<n_dir; ++i)
        {
          const std::complex<PetscScalar> dnt = lag*t->n_t_AD.getADValue(i);
          if( _specs[t->spec].charge != Neutral ) charge[i] -= e*dnt;
          electron[i] -= An*dnt;
          hole[i]     += Ap*dnt;
          heat[i]     += (Ap*(1.5*kb*Tp + EiEv + E_t) - An*(1.5*kb*Tn + EcEi - E_t))*dnt;      // as in _heat()
        }
      }
    return true;
  }

  PetscScalar step_error(const PetscScalar f, const PetscScalar c0, const PetscScalar c1, const PetscScalar c2)
  {
    PetscScalar largest = 0.0;
    for(int bulk=0; bulk<2; ++bulk)
      if( const Traps * traps = _here(bulk == 1) )
        for(Traps::const_iterator t=traps->begin(); t!=traps->end(); ++t)
          if( t->N > 0 ) largest = std::max(largest, std::fabs(f*(t->n_t - c0*t->last[0] - c1*t->last[1] - c2*t->last[2]))/t->N);
    return largest;
  }

  bool second_order_ok(const PetscScalar q) const
  {
    for(Store::const_iterator it=_store.begin(); it!=_store.end(); ++it)
      for(Traps::const_iterator t=it->second.begin(); t!=it->second.end(); ++t)
      {
        const PetscScalar least = -1e-6*t->N;
        if( t->last[0] - q*t->last[1] < least || (t->N - t->last[0]) - q*(t->N - t->last[1]) < least ) return false;
      }
    return true;
  }

  int add_level(const TrapType type, const TrapChargeType charge, const PetscScalar &E_t, const PetscScalar &sigma_n, const PetscScalar &sigma_p)
  {
    Spec t;
    t.type = type; t.charge = charge; t.E_t = E_t; t.sigma_n = sigma_n; t.sigma_p = sigma_p;
    _specs.push_back(t);
    return _specs.size() - 1;
  }

  void set_density(const int spec, const PetscScalar &N)
  {
    if( Traps * traps = _here(_specs[spec].type == Bulk) )
      for(Traps::iterator t=traps->begin(); t!=traps->end(); ++t)
        if( t->spec == spec )
        {
          const PetscScalar f = t->N > 0 ? N/t->N : 0.0;
          t->N = N;
          t->n_t *= f;
          t->n_t_AD = t->n_t;
          for(int i=0; i<3; ++i) t->last[i] *= f;
          return;
        }
    _add(spec, N);
  }

  void settle(const int spec, const PetscScalar &p, const PetscScalar &n, const PetscScalar &ni, const PetscScalar &Tl)
  {
    if( Traps * traps = _here(_specs[spec].type == Bulk) )
      for(Traps::iterator t=traps->begin(); t!=traps->end(); ++t)
        if( t->spec == spec )
        {
          const Rates<PetscScalar> rn = _electrons(*t, n, ni, Tl), rp = _holes(*t, p, ni, Tl);
          t->n_t = _share(t->N*(rn.capture + rp.emission), rn.capture + rn.emission + rp.capture + rp.emission, t->last[0]);
          t->n_t_AD = t->n_t;
          t->last[0] = t->last[1] = t->last[2] = t->n_t;
        }
  }

  /// creates the bulk traps of the present node
  void init_node()
  {
    for(unsigned int i=0; i<_specs.size(); ++i)
    {
      const Spec & t = _specs[i];
      if( t.type != Bulk || _has(i) ) continue;
      PetscScalar N = t.density*t.prefactor;
      if( !t.profile.empty() ) N += ReadRealVariable(t.profile)*t.prefactor;
      if( N > 0 ) _add(i, N);
    }
  }

  /// creates the interface traps of the present node, which lies on the boundary bc_label
  void init_bc_node(const std::string & bc_label)
  {
    for(unsigned int i=0; i<_specs.size(); ++i)
    {
      const Spec & t = _specs[i];
      if( t.type != Interface || _has(i) ) continue;
      PetscScalar N = 0.0;
      if( !t.profile.empty() ) N += ReadRealVariable(t.profile)*t.prefactor;
      if( !t.interface.empty() && t.interface == bc_label ) N += t.density*t.prefactor;
      if( N > 0 ) _add(i, N);
    }
  }

  /// one PMI Type=Trap card: a new kind of trap. The traps themselves are made by init_node() and init_bc_node(); those of earlier
  /// cards and of ageing stay as they are
  int calibrate(std::vector<Parser::Parameter> & parameters)
  {
    Spec t;
    t.sigma_n = t.sigma_p = 4e-16*cm*cm;
    bool any = false, charge = false, if_density = false, bulk_density = false;
    PetscScalar gn = 0.0, gp = 0.0;        // 0: not given
    for(std::vector<Parser::Parameter>::const_iterator it=parameters.begin(); it!=parameters.end(); ++it)
    {
      const std::string name = _lower(it->name());
      if( it->type() == Parser::STRING )
      {
        const std::string value = it->get_string(), v = _lower(value);
        if( name == "profile" || name == "if.profile" ) { t.profile = value; any = true; }
        else if( name == "interface" ) { t.interface = value; any = true; }
        else if( name == "type" )
        {
          any = true;
          if( v == "interface" ) t.type = Interface;
          else if( v != "bulk" ) return _error("Type is Bulk or Interface");
        }
        else if( name == "chargetype" )
        {
          any = charge = true;
          if( v == "donor" ) t.charge = Donor;
          else if( v == "acceptor" ) t.charge = Acceptor;
          else if( v != "neutral" ) return _error("ChargeType is Acceptor, Donor or Neutral");
        }
        else return _error("unknown parameter " + it->name());
      }
      else if( it->type() == Parser::REAL )
      {
        const PetscScalar v = it->get_real();
        any = true;
        if( name == "prefactor" ) t.prefactor = v;
        else if( name == "energy" ) t.E_t = v*eV;
        else if( name == "sigman" ) t.sigma_n = v*cm*cm;
        else if( name == "sigmap" ) t.sigma_p = v*cm*cm;
        else if( name == "gn" || name == "gp" )
        {
          if( !(v > 0) ) return _error("a degeneracy must be positive");
          (name == "gn" ? gn : gp) = v;
        }
        else if( name == "if.density" ) { t.density = v/(cm*cm); if_density = true; }
        else if( name == "bulk.density" ) { t.density = v/(cm*cm*cm); bulk_density = true; }
        else return _error("unknown parameter " + it->name());
      }
    }
    if( !any ) return 0;         // the card only prints

    if( if_density && bulk_density ) return _error("give IF.Density or Bulk.Density, not both");
    if( t.type == Bulk && if_density ) return _error("IF.Density needs string<Type>=Interface");
    if( t.type == Interface && bulk_density ) return _error("Bulk.Density belongs to bulk traps");
    if( t.type == Bulk && t.profile.empty() && !bulk_density ) return _error("bulk traps need Bulk.Density or Profile");
    if( t.type == Interface && t.interface.empty() && t.profile.empty() ) return _error("interface traps need Interface or IF.Profile");
    if( t.type == Interface && !t.interface.empty() && !if_density ) return _error("interface traps on " + t.interface + " need IF.Density");
    if( !t.profile.empty() && !HasVariable(t.profile) ) return _error("profile " + t.profile + " not exist");
    if( !charge ) return _error("no charge type for the trap specified");
    if( t.density < 0 || t.prefactor < 0 || t.sigma_n < 0 || t.sigma_p < 0 ) return _error("negative density or cross section");
    if( gn > 0 && gp > 0 && std::fabs(gn*gp - 1) > 1e-6 )
      return _error("gn is the degeneracy of the occupied over that of the empty level and gp is 1/gn: give one of them");
    t.g = gn > 0 ? gn : gp > 0 ? 1/gp : 1.0;
    if( t.sigma_n + t.sigma_p <= 0 ) return _error("one of the two cross sections must be positive");

    _specs.push_back(t);
    return 0;
  }

  const std::string & get_parameter_string(const int)
  {
    std::stringstream out;
    for(unsigned int i=0; i<_specs.size(); ++i)
    {
      const Spec & t = _specs[i];
      if( i == 0 )
        out << std::setw(10) << "Traps" << std::setw(24) << "where" << std::setw(10) << "charge" << std::setw(16) << "density"
            << std::setw(10) << "Et (eV)" << std::setw(16) << "sigma_n (cm^2)" << std::setw(16) << "sigma_p (cm^2)"
            << std::setw(8) << "gn" << std::endl;
      std::stringstream density;
      if( !t.profile.empty() ) density << t.prefactor << " x " << t.profile;
      else if( t.type == Bulk ) density << t.density*t.prefactor*(cm*cm*cm) << " cm^-3";
      else density << t.density*t.prefactor*(cm*cm) << " cm^-2";
      out << std::setw(10) << (t.type == Bulk ? "bulk" : "interface") << std::setw(24) << (t.interface.empty() ? "region" : t.interface)
          << std::setw(10) << (t.charge == Acceptor ? "acceptor" : t.charge == Donor ? "donor" : "neutral") << std::setw(16) << density.str()
          << std::setw(10) << t.E_t/eV << std::setw(16) << t.sigma_n/(cm*cm) << std::setw(16) << t.sigma_p/(cm*cm)
          << std::setw(8) << t.g << std::endl;
    }
    _param_string = out.str();
    return _param_string;
  }
};

#endif
