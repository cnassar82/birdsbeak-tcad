// Band-to-band and trap-assisted tunneling along a path, see nonlocal_tunneling.h for the model (2026-12-31).

#include <algorithm>
#include <cmath>
#include <cstdlib>

#include "elem.h"
#include "log.h"
#include "simulation_system.h"
#include "semiconductor_region.h"
#include "nonlocal_tunneling.h"
#include "carrier_level.h"
#include "sparse_matrix.h"
#include "solver_specify.h"
#include "parallel.h"

using PhysicalUnit::kb;
using PhysicalUnit::e;
using PhysicalUnit::V;
using PhysicalUnit::cm;
using PhysicalUnit::nm;
using PhysicalUnit::eV;
using PhysicalUnit::K;
using PhysicalUnit::me;
using PhysicalUnit::hbar;

namespace
{
  const double LONGEST = 100;          // nm; at the field that needs it, 1.1e5 V/cm, silicon does not tunnel
  const double SMALLEST = 1e-30;       // transmission below which a path counts nothing: 1e-25 A/cm^2 at the highest fields
  const double FLAT = 1e4;             // V/cm; no band-to-band path starts where the bands are flatter
  const double TRAP_FLAT = 1e3;        // V/cm; the same for traps, for which tunneling then adds 2 % at 300 K
  // eV; a band edge has to fall this much before it adds states a trap can tunnel to. Lowering the edge adds states, raising
  // it adds none: with 0 this kink would lie in all flat silicon
  const double TRAP_STEP = 1e-7;
  const double WEAK = 1e-12;           // derivatives of paths this much weaker than the strongest are left out
  const double DROP = 1e-9;            // the same for one term, for a change of the level by kT

  /// Int sqrt(u) and Int 1/sqrt(u) of u between a and b on a straight line of length w, and their derivatives
  struct Straight
  {
    double s, i, sa, sb, ia, ib;
    Straight(double a, double b, double w)
    {
      const double ra = std::sqrt(std::max(a, 0.0)), rb = std::sqrt(std::max(b, 0.0)), sum = ra + rb, least = 1e-5*std::sqrt(eV);
      s = w*2.0/3*(ra*ra + ra*rb + rb*rb)/sum;
      i = 2*w/sum;
      sa = w*(ra + 2*rb)/(3*sum*sum);
      sb = w*(rb + 2*ra)/(3*sum*sum);
      ia = -w/(sum*sum*std::max(ra, least));
      ib = -w/(sum*sum*std::max(rb, least));
    }
  };

  /// a point of the path on an edge (or the start): its nodes, and the levels there
  struct Station
  {
    int node[3]; double w[3];
    double v, c, q;                    // Ev, Ec, Efn
    double length;                     // from the point before
  };

  void set_levels(Station & p, const double * Ec, const double * Ev, const double * Efn)
  {
    p.v = p.c = p.q = 0.0;
    for(int i=0; i<3; ++i) { p.v += p.w[i]*Ev[i]; p.c += p.w[i]*Ec[i]; p.q += p.w[i]*Efn[i]; }
  }
}


bool NonlocalTunneling::on(const SimulationSystem & system)
{
  for(unsigned int n=0; n<system.n_regions(); ++n)
  {
    const SimulationRegion * region = system.region(n);
    if( region->type() != SemiconductorRegion ) continue;
    if( region->get_advanced_model()->BandBandNonlocal || region->get_advanced_model()->TrapAssistedNonlocal ) return true;
  }
  return false;
}


NonlocalTunneling::NonlocalTunneling(const SimulationSystem & system, Layout layout) : _layout(layout)
{
  for(unsigned int n=0; n<system.n_regions(); ++n)
  {
    const SimulationRegion * region = system.region(n);
    if( region->type() != SemiconductorRegion ) continue;
    if( region->get_advanced_model()->BandBandNonlocal || region->get_advanced_model()->TrapAssistedNonlocal )
      _build(dynamic_cast<const SemiconductorSimulationRegion *>(region));
  }
}


NonlocalTunneling::~NonlocalTunneling() {}


void NonlocalTunneling::_build(const SemiconductorSimulationRegion * region)
{
  Part part;
  part.region = region;
  part.on[0] = region->get_advanced_model()->BandBandNonlocal;
  part.on[1] = region->get_advanced_model()->TrapAssistedNonlocal;
  part.strongest[0] = part.strongest[1] = 0.0;

  // ---- constants ----
  PMIS_BandStructure * band = region->material()->band;
  const double T = region->T_external(), T0 = 300*K;
  PetscScalar A = 1.0, B = 1.0, ratio = 1.0, phonon = 1.0;
  if( part.on[0] && !band->BB_Tunneling_Nonlocal(A, B, ratio, phonon) )
  {
    MESSAGE<<"ERROR: Region "<<region->name()<<": BBT=nonlocal has no data for this material."<<std::endl; RECORD();
    genius_error();
  }
  // B = 4 sqrt(2 mr) Eg^1.5/(3 e hbar)
  const double Eg = band->Eg(T0), b = 3*e*hbar*B/(4*std::pow(Eg, 1.5)), mr = 0.5*b*b;
  part.mv = mr*(1 + ratio);
  part.mc = part.mv/ratio;
  part.kv = std::sqrt(2*part.mv)/hbar;
  part.kc = std::sqrt(2*part.mc)/hbar;
  part.kT = kb*T;
  part.kt = std::sqrt(2*band->TunnelMassTAT()*me)/hbar;
  // emission and absorption of the phonon, for A at 300 K; the rate goes with Eg^-1.75, of which the integrals hold Eg^-0.5
  const double N = 1 + 2/(std::exp(phonon/(kb*T)) - 1), N0 = 1 + 2/(std::exp(phonon/(kb*T0)) - 1);
  part.C = A*N/N0*2*hbar*hbar*std::pow(Eg, 1.75)/((part.mv + part.mc)*std::pow(e*V/cm, 2.5));

  if( _layout == DG )
  {
    part.psi = region->dg_variable_offset(POTENTIAL);
    part.n   = region->dg_variable_offset(ELECTRON);
    part.p   = region->dg_variable_offset(HOLE);
    part.Eqc = region->dg_variable_offset(EQC);
    part.Eqv = region->dg_variable_offset(EQV);
  }
  else { part.psi = 0; part.n = 1; part.p = 2; part.Eqc = part.Eqv = invalid_uint; }

  // ---- nodes of all processors: id, position, offset ----
  std::vector<double> data;
  std::vector<const FVM_Node *> own;
  SimulationRegion::const_processor_node_iterator nd = region->on_processor_nodes_begin();
  for(; nd != region->on_processor_nodes_end(); ++nd)
  {
    const FVM_Node * node = *nd;
    own.push_back(node);
    data.push_back(node->root_node()->id());
    data.push_back((*node->root_node())(0));
    data.push_back((*node->root_node())(1));
    data.push_back(node->global_offset());
    region->material()->mapping(node->root_node(), node->node_data(), SolverSpecify::clock);
    data.push_back(node->node_data()->Nc());
    data.push_back(node->node_data()->Nv());
    data.push_back(band->TAUN(T));
    data.push_back(band->TAUP(T));
  }
  Parallel::allgather(data);
  std::map<unsigned int, int> index;
  for(size_t i=0; i<data.size(); i+=8)
  {
    index[static_cast<unsigned int>(data[i])] = part.x.size();
    part.x.push_back(data[i+1]);
    part.y.push_back(data[i+2]);
    part.offset.push_back(static_cast<PetscInt>(data[i+3]));
    part.Nc.push_back(data[i+4]);
    part.Nv.push_back(data[i+5]);
    part.taun.push_back(data[i+6]);
    part.taup.push_back(data[i+7]);
  }
  for(size_t i=0; i<own.size(); ++i) part.own.push_back(std::make_pair(index[own[i]->root_node()->id()], own[i]));

  // ---- triangles ----
  std::vector<int> cells;
  int wrong = 0;
  SimulationRegion::const_element_iterator it = region->elements_begin();
  for(; it != region->elements_end(); ++it)
  {
    const Elem * elem = *it;
    if( elem->processor_id() != Genius::processor_id() ) continue;
    if( elem->dim() != 2 || elem->n_nodes() > 4 || elem->n_nodes() < 3 ) { wrong = 1; break; }
    int id[4];
    for(unsigned int i=0; i<elem->n_nodes(); ++i) id[i] = elem->get_fvm_node(i)->root_node()->id();
    if( elem->n_nodes() == 3 ) { cells.insert(cells.end(), id, id+3); }
    else
    {
      // along the shorter diagonal
      const bool first = (elem->point(0) - elem->point(2)).size() <= (elem->point(1) - elem->point(3)).size()*(1 + 1e-9);
      const int c0[] = {id[0], id[1], id[2], id[0], id[2], id[3]}, c1[] = {id[0], id[1], id[3], id[1], id[2], id[3]};
      cells.insert(cells.end(), first ? c0 : c1, (first ? c0 : c1) + 6);
    }
  }
  Parallel::max(wrong);
  if( wrong )
  {
    MESSAGE<<"ERROR: Region "<<region->name()<<": BBT=nonlocal and TAT=nonlocal work in 2D only."<<std::endl; RECORD();
    genius_error();
  }
  Parallel::allgather(cells);

  std::map<std::pair<int, int>, std::pair<int, int> > edges;
  for(size_t k=0; k<cells.size(); k+=3)
  {
    Triangle t;
    for(int i=0; i<3; ++i) { t.node[i] = index[cells[k+i]]; t.next[i] = -1; }
    const double * x = &part.x[0], * y = &part.y[0];
    double D = (x[t.node[1]] - x[t.node[0]])*(y[t.node[2]] - y[t.node[0]]) - (x[t.node[2]] - x[t.node[0]])*(y[t.node[1]] - y[t.node[0]]);
    if( D == 0.0 ) continue;
    for(int i=0; i<3; ++i)
    {
      const int a = t.node[(i+1)%3], c = t.node[(i+2)%3];
      t.gx[i] = (y[a] - y[c])/D;
      t.gy[i] = (x[c] - x[a])/D;
    }
    t.area = 0.5*std::fabs(D);
    const int number = part.triangles.size();
    t.owner = number % Genius::n_processors();       // dealt out: the strong fields are in one corner of the device
    for(int i=0; i<3; ++i)
    {
      const std::pair<int, int> edge = std::minmax(int(t.node[(i+1)%3]), int(t.node[(i+2)%3]));
      std::map<std::pair<int, int>, std::pair<int, int> >::iterator other = edges.find(edge);
      if( other == edges.end() ) edges[edge] = std::make_pair(number, i);
      else
      {
        t.next[i] = other->second.first;
        part.triangles[other->second.first].next[other->second.second] = number;
      }
    }
    part.triangles.push_back(t);
  }
  _parts.push_back(part);
}


/*---------------------------------------------------------------------
 * the levels of all nodes, as in the fluxes of the solver: flat quasi-Fermi levels in equilibrium
 */
void NonlocalTunneling::_levels(Part & part, const PetscScalar * x) const
{
  Material::MaterialSemiconductor * mt = part.region->material();
  const bool fermi = part.region->get_advanced_model()->Fermi;
  const PetscScalar T = part.region->T_external();
  std::vector<double> all(8*part.x.size(), 0.0);

  const unsigned int directions = adtl::AutoDScalar::numdir;
  adtl::AutoDScalar::numdir = 1;
  for(size_t i=0; i<part.own.size(); ++i)
  {
    const FVM_Node * node = part.own[i].second;
    const FVM_NodeData * d = node->node_data();
    const PetscScalar * u = x + node->local_offset();
    const PetscScalar potential = u[part.psi], n = u[part.n], p = u[part.p];
    mt->mapping(node->root_node(), d, SolverSpecify::clock);
    double Ec = -(e*potential + d->affinity() - d->dEcStrain() + mt->band->EgNarrowToEc(p, n, T));
    double Ev = -(e*potential + d->affinity() - d->dEvStrain() - mt->band->EgNarrowToEv(p, n, T) + mt->band->Eg(T));
    // the densities belong to the quantum model's edges
    const double Eqc = part.Eqc != invalid_uint ? u[part.Eqc] : Ec, Eqv = part.Eqv != invalid_uint ? u[part.Eqv] : Ev;
    AutoDScalar un = std::fabs(n)/d->Nc() + 1e-200, up = std::fabs(p)/d->Nv() + 1e-200;
    un.setADValue(0, (n < 0 ? -1.0 : 1.0)/d->Nc());
    up.setADValue(0, (p < 0 ? -1.0 : 1.0)/d->Nv());
    const AutoDScalar ln = part.kT*reduced_level(un, fermi), lp = -part.kT*reduced_level(up, fermi);
    double * a = &all[8*part.own[i].first];
    a[0] = std::max(Ec, Eqc); a[1] = std::min(Ev, Eqv); a[2] = Eqc + ln.getValue(); a[3] = Eqv + lp.getValue();
    a[4] = ln.getADValue(0); a[5] = lp.getADValue(0); a[6] = Eqc > Ec; a[7] = Eqv < Ev;
  }
  adtl::AutoDScalar::numdir = directions;
  Parallel::sum(all);

  part.levels.resize(part.x.size());
  part.Ec_min = 1e30;
  for(size_t i=0; i<part.levels.size(); ++i)
  {
    const double * a = &all[8*i];
    const Levels l = {a[0], a[1], a[2], a[3], a[4], a[5], a[6] != 0.0, a[7] != 0.0};
    part.levels[i] = l;
    part.Ec_min = std::min(part.Ec_min, l.Ec);
  }
}


/*---------------------------------------------------------------------
 * a straight path through the triangles; the surface of the region reflects it
 */
class NonlocalTunneling::Walker
{
public:
  const Triangle * t;
  double w[3], length;                 // the point on the next line in t, distance to it

  Walker(const Part & part, const Triangle & start, const double * w0, double dx, double dy)
    : t(&start), length(0.0), _part(part), _dx(dx), _dy(dy), _k(-1), _entry(-1)
  { for(int i=0; i<3; ++i) w[i] = w0[i]; }

  /// to the next line of the mesh
  bool next()
  {
    if( _k >= 0 ) _cross();
    length = 1e300;
    _k = -1;
    for(int i=0; i<3; ++i)
    {
      _r[i] = _dx*t->gx[i] + _dy*t->gy[i];
      if( i != _entry && _r[i] < 0.0 && w[i] < -_r[i]*length ) { length = w[i]/(-_r[i]); _k = i; }
    }
    if( _k < 0 ) return false;
    double sum = 0.0;
    for(int i=0; i<3; ++i) { w[i] = i == _k ? 0.0 : std::max(w[i] + length*_r[i], 0.0); sum += w[i]; }
    for(int i=0; i<3; ++i) w[i] /= sum;
    return true;
  }

private:
  const Part & _part;
  double _dx, _dy, _r[3];
  int _k, _entry;                      // the edges of t where the path leaves and where it came in

  void _cross()
  {
    if( t->next[_k] < 0 )
    {
      const double s = 2*_r[_k]/(t->gx[_k]*t->gx[_k] + t->gy[_k]*t->gy[_k]);
      _dx -= s*t->gx[_k];
      _dy -= s*t->gy[_k];
      _entry = _k;
      return;
    }
    const Triangle * n = &_part.triangles[t->next[_k]];
    double wn[3] = {0.0, 0.0, 0.0};
    for(int i=0; i<3; ++i)
    {
      bool shared = false;
      for(int j=0; j<3; ++j) if( j != _k && t->node[j] == n->node[i] ) { wn[i] = w[j]; shared = true; }
      if( !shared ) _entry = i;
    }
    for(int i=0; i<3; ++i) w[i] = wn[i];
    t = n;
  }
};


/*---------------------------------------------------------------------
 * the path from one of the three points of a triangle, turned by a small angle (for the derivative to its direction).
 * @return false: it does not reach the conduction band
 */
bool NonlocalTunneling::_walk(const Part & part, const Triangle & start, int point, double turn, bool derivative, Path & path) const
{
  double Ec[3], Ev[3], Efn[3], Efp = 0.0;
  Station a;
  for(int i=0; i<3; ++i)
  {
    const Levels & l = part.levels[start.node[i]];
    Ec[i] = l.Ec; Ev[i] = l.Ev; Efn[i] = l.Efn;
    a.node[i] = start.node[i];
    a.w[i] = i == point ? 2.0/3 : 1.0/6;
    Efp += a.w[i]*l.Efp;
  }
  set_levels(a, Ec, Ev, Efn);
  a.length = 0.0;
  const double E = a.v;
  if( E <= part.Ec_min ) return false;

  double gx = 0.0, gy = 0.0;
  for(int i=0; i<3; ++i) { gx += Ev[i]*start.gx[i]; gy += Ev[i]*start.gy[i]; }
  const double g = std::sqrt(gx*gx + gy*gy);
  if( g < FLAT*eV/cm ) return false;
  const double dx = -(gx*std::cos(turn) - gy*std::sin(turn))/g, dy = -(gx*std::sin(turn) + gy*std::cos(turn))/g;

  // ---- the points where the path crosses the lines of the mesh ----
  static thread_local std::vector<Station> points;
  points.clear();
  points.push_back(a);
  Walker walk(part, start, a.w, dx, dy);
  double S = 0.0, Iv = 0.0, Ic = 0.0, L = 0.0, tc = 0.0, t1 = 1.0;
  size_t cross = 0;                    // the piece in which the two branches meet, at tc
  const double S_max = -0.5*std::log(SMALLEST);
  bool arrived = false;
  while( !arrived )
  {
    if( !walk.next() ) return false;
    const double length = walk.length;
    Station p;
    for(int i=0; i<3; ++i)
    {
      const Levels & l = part.levels[walk.t->node[i]];
      Ec[i] = l.Ec; Ev[i] = l.Ev; Efn[i] = l.Efn;
      p.node[i] = walk.t->node[i];
      p.w[i] = walk.w[i];
    }
    set_levels(p, Ec, Ev, Efn);
    p.length = length;

    // the piece from the point before to this one
    const Station & q = points.back();
    const size_t piece = points.size();
    arrived = p.c < E;
    t1 = arrived ? (q.c - E)/(q.c - p.c) : 1.0;
    double from = 0.0;
    if( cross == 0 )
    {
      // still nearer to the valence band
      const double u0 = part.mv*(E - q.v) - part.mc*(q.c - E), v1 = q.v + t1*(p.v - q.v), c1 = arrived ? E : p.c;
      const double u1 = part.mv*(E - v1) - part.mc*(c1 - E);
      double to = t1;
      if( u1 >= 0.0 ) { cross = piece; tc = from = to = u0 >= 0.0 ? 0.0 : t1*u0/(u0 - u1); }
      const double b = E - (q.v + to*(p.v - q.v));
      if( b < 0.0 || (b == 0.0 && to > 0.0) ) return false;      // back in the valence band: the path from there counts
      if( to > 0.0 )
      {
        const Straight s(E - q.v, b, to*length);
        S += part.kv*s.s;
        Iv += s.i/part.kv;
      }
    }
    if( cross != 0 )
    {
      const double c = q.c + from*(p.c - q.c) - E;
      if( arrived )
      {
        const double slope = (q.c - p.c)/length;
        S += part.kc*2.0/3*c*std::sqrt(c)/slope;
        Ic += 2*std::sqrt(c)/(part.kc*slope);
      }
      else if( from < 1.0 )
      {
        const Straight s(c, p.c - E, (1 - from)*length);
        S += part.kc*s.s;
        Ic += s.i/part.kc;
      }
    }
    L += t1*length;
    points.push_back(p);
    if( S > S_max || L > LONGEST*nm || points.size() > 100000 ) return false;
  }
  if( !(Iv > 0.0 && Ic > 0.0) ) return false;

  // ---- the rate ----
  const double gap = points[0].c - E, kT = part.kT;
  const double pairs = part.C*g*std::sqrt(L)/(Iv*Ic)*std::pow(gap, -1.25)*std::exp(-2*S)*start.area/3;
  const Station & p1 = points.back(), & p0 = points[points.size()-2];
  const double Q = p0.q + t1*(p1.q - p0.q);              // Efn at the end
  const double yv = std::max(-600.0, std::min(600.0, (E - Efp)/kT)), yc = std::max(-600.0, std::min(600.0, (E - Q)/kT));
  const double fv = 1/(1 + std::exp(yv)), fc = 1/(1 + std::exp(yc)), ev = 1/(1 + std::exp(-yv)), ec = 1/(1 + std::exp(-yc));  // ev = 1 - fv
  // fv - fc without the loss of digits near equilibrium
  const double y = yv - yc, df = y < 0 ? -std::expm1(y)*fv*ec : std::expm1(-y)*fc*ev;
  path.rate = pairs*df;
  path.pairs = pairs;
  path.holes.clear();
  path.electrons.clear();
  path.d_electrons.clear();
  for(int i=0; i<3; ++i) path.holes.push_back(std::make_pair(a.node[i], a.w[i]));
  for(int i=0; i<3; ++i)
  {
    if( p0.w[i] != 0.0 ) { path.electrons.push_back(std::make_pair(p0.node[i], (1 - t1)*p0.w[i])); path.d_electrons.push_back(std::make_pair(p0.node[i], -p0.w[i])); }
    if( p1.w[i] != 0.0 ) { path.electrons.push_back(std::make_pair(p1.node[i], t1*p1.w[i])); path.d_electrons.push_back(std::make_pair(p1.node[i], p1.w[i])); }
  }
  if( !derivative ) return true;

  // ---- derivatives; of the logarithm of the pairs first ----
  path.d_rate.clear();
  path.d_end.clear();
  static thread_local std::vector<double> dv, dc;        // to Ev and Ec at the points
  dv.assign(points.size(), 0.0);
  dc.assign(points.size(), 0.0);
  double dE = 0.0;
  const double end = 1/(p0.c - p1.c);                    // d t1 = ((1-t1) dc0 + t1 dc1 - dE)*end
  for(size_t m=1; m<points.size(); ++m)
  {
    const Station & q = points[m-1], & p = points[m];
    if( m <= cross )
    {
      const double to = m == cross ? tc : 1.0;
      if( to > 0.0 )
      {
        const Straight s(E - q.v, E - (q.v + to*(p.v - q.v)), to*p.length);
        const double fa = m == 1 ? 0.0 : -2*part.kv*s.sa - s.ia/(part.kv*Iv), fb = -2*part.kv*s.sb - s.ib/(part.kv*Iv);
        dE += fa + fb;                                   // at the start E - Ev is 0 for any solution
        dv[m-1] -= fa + fb*(1 - to);
        dv[m] -= fb*to;
      }
    }
    if( m >= cross )
    {
      const double from = m == cross ? tc : 0.0, c = q.c + from*(p.c - q.c) - E;
      if( m + 1 == points.size() )
      {
        const double slope = (q.c - p.c)/p.length, r = std::sqrt(std::max(c, 1e-10*eV));
        const double f = -2*part.kc*r/slope - 1/(part.kc*slope*r*Ic);
        const double fs = (2*part.kc*2.0/3*c*r/slope + 2*r/(part.kc*slope*Ic))/slope;
        dc[m-1] += f*(1 - from) + fs/p.length;
        dc[m] += f*from - fs/p.length;
        dE -= f;
      }
      else if( from < 1.0 )
      {
        const Straight s(c, p.c - E, (1 - from)*p.length);
        const double fa = -2*part.kc*s.sa - s.ia/(part.kc*Ic), fb = -2*part.kc*s.sb - s.ib/(part.kc*Ic);
        dc[m-1] += fa*(1 - from);
        dc[m] += fa*from + fb;
        dE -= fa + fb;
      }
    }
  }
  {
    // the point where the branches meet: S has its minimum there, but one integral grows and the other shrinks
    const Station & q = points[cross-1], & p = points[cross];
    const double k = part.kc*std::sqrt(std::max(q.c + tc*(p.c - q.c) - E, 1e-10*eV));
    const double slope = part.mv*(p.v - q.v) + part.mc*(p.c - q.c);
    if( tc > 0.0 && slope != 0.0 )
    {
      const double f = p.length/k*(1/Ic - 1/Iv)/slope;
      dE += f*(part.mv + part.mc);
      dv[cross-1] -= f*part.mv*(1 - tc);
      dv[cross]   -= f*part.mv*tc;
      dc[cross-1] -= f*part.mc*(1 - tc);
      dc[cross]   -= f*part.mc*tc;
    }
  }
  const double fl = 0.5*p1.length/L*end;                 // the length ends at t1
  const size_t last = points.size() - 1;
  dc[last-1] += fl*(1 - t1);
  dc[last] += fl*t1;
  dE -= fl;
  dc[0] -= 1.25/gap;
  dE += 1.25/gap;

  // of the occupations
  const double hv = -pairs*fv*ev/kT, hc = pairs*fc*ec/kT;            // to E - Efp and to E - Q
  const double dq = -hc*(p1.q - p0.q)*end;                           // Q moves with the end of the path
  for(size_t m=0; m<points.size(); ++m)
  {
    double c = path.rate*dc[m], q = 0.0;
    if( m == last - 1 ) { c += dq*(1 - t1); q = -hc*(1 - t1); }
    if( m == last )     { c += dq*t1;       q = -hc*t1; }
    for(int i=0; i<3; ++i)
    {
      const double wi = points[m].w[i];
      if( wi == 0.0 ) continue;
      const Term term = {points[m].node[i], wi*c, wi*path.rate*dv[m], wi*q, 0.0};
      path.d_rate.push_back(term);
    }
  }
  const double fE = path.rate*dE + hv + hc - dq;
  for(int i=0; i<3; ++i)
  {
    const Term term = {start.node[i], 0.0, a.w[i]*fE + path.rate*(gx*start.gx[i] + gy*start.gy[i])/(g*g), 0.0, -hv*a.w[i]};
    path.d_rate.push_back(term);
    const Term at = {start.node[i], 0.0, -a.w[i]*end, 0.0, 0.0};
    path.d_end.push_back(at);
    const Term c0 = {p0.node[i], p0.w[i]*(1 - t1)*end, 0.0, 0.0, 0.0}, c1 = {p1.node[i], p1.w[i]*t1*end, 0.0, 0.0, 0.0};
    if( p0.w[i] != 0.0 ) path.d_end.push_back(c0);
    if( p1.w[i] != 0.0 ) path.d_end.push_back(c1);
  }
  return true;
}


void NonlocalTunneling::Block::clear(size_t n_node)
{
  std::vector<int> * list[3] = {&rows[0], &rows[1], &columns};
  for(int i=0; i<3; ++i)
  {
    if( slot[i].size() != n_node ) slot[i].assign(n_node, -1);
    else for(size_t k=0; k<list[i]->size(); ++k) slot[i][(*list[i])[k]] = -1;
    list[i]->clear();
  }
}


int NonlocalTunneling::Block::place(int which, int node)
{
  int & k = slot[which][node];
  if( k < 0 )
  {
    std::vector<int> & list = which < 2 ? rows[which] : columns;
    k = list.size();
    list.push_back(node);
  }
  return k;
}


/*---------------------------------------------------------------------
 * the derivatives of one point's rows: the nodes of its triangle get the holes, those at the end the electrons
 */
bool NonlocalTunneling::_walk_block(const Part & part, const Triangle & t, int point, Path & path, Block & block) const
{
  if( !_walk(part, t, point, 0.0, true, path) || path.pairs < WEAK*part.strongest[0] ) return false;

  // the direction of the path follows the slope of the valence band in its triangle
  const double h = 1e-7;                                  // rad
  static thread_local Path side[2];
  bool turns = true;                                      // false: a path that just reaches the band, too weak to count
  for(int k=0; k<2; ++k) turns = _walk(part, t, point, k ? -h : h, false, side[k]) && turns;

  // ---- nodes ----
  block.clear(part.x.size());
  for(size_t j=0; j<path.d_rate.size(); ++j) block.place(2, path.d_rate[j].node);
  for(size_t j=0; j<path.d_end.size(); ++j) block.place(2, path.d_end[j].node);
  for(int i=0; i<3; ++i) block.place(2, t.node[i]);
  for(int k=0; k<(turns ? 3 : 1); ++k)
  {
    const Path & w = k ? side[k-1] : path;
    for(size_t i=0; i<w.electrons.size(); ++i) block.place(0, w.electrons[i].first);
    for(size_t i=0; i<w.holes.size(); ++i) block.place(1, w.holes[i].first);
  }
  const size_t n_col = block.columns.size();
  const Term zero = {0, 0.0, 0.0, 0.0, 0.0};
  for(int s=0; s<2; ++s) block.values[s].assign(block.rows[s].size()*n_col, zero);

  // ---- the rate at constant weights ----
  static thread_local std::vector<Term> rate;
  rate.assign(n_col, zero);
  for(size_t j=0; j<path.d_rate.size(); ++j)
  {
    const Term & d = path.d_rate[j];
    Term & r = rate[block.slot[2][d.node]];
    r.Ec += d.Ec; r.Ev += d.Ev; r.Efn += d.Efn; r.Efp += d.Efp;
  }
  for(int s=0; s<2; ++s)
  {
    const Weights & weights = s ? path.holes : path.electrons;
    for(size_t i=0; i<weights.size(); ++i)
    {
      const double w = weights[i].second;
      Term * row = &block.at(s, block.slot[s][weights[i].first], 0);
      for(size_t k=0; k<n_col; ++k) { row[k].Ec += w*rate[k].Ec; row[k].Ev += w*rate[k].Ev; row[k].Efn += w*rate[k].Efn; row[k].Efp += w*rate[k].Efp; }
    }
  }

  // ---- the end of the path ----
  for(size_t i=0; i<path.d_electrons.size(); ++i)
  {
    const double w = path.rate*path.d_electrons[i].second;
    Term * row = &block.at(0, block.slot[0][path.d_electrons[i].first], 0);
    for(size_t j=0; j<path.d_end.size(); ++j)
    {
      Term & r = row[block.slot[2][path.d_end[j].node]];
      r.Ec += w*path.d_end[j].Ec;
      r.Ev += w*path.d_end[j].Ev;
    }
  }

  // ---- the direction ----
  if( turns )
  {
    double gx = 0.0, gy = 0.0;
    for(int i=0; i<3; ++i) { gx += part.levels[t.node[i]].Ev*t.gx[i]; gy += part.levels[t.node[i]].Ev*t.gy[i]; }
    for(int i=0; i<3; ++i)
    {
      const double angle = (gx*t.gy[i] - gy*t.gx[i])/(gx*gx + gy*gy);
      const int column = block.slot[2][t.node[i]];
      for(int k=0; k<2; ++k)
      {
        const double f = (k ? -1 : 1)*side[k].rate/(2*h)*angle;
        for(size_t j=0; j<side[k].holes.size(); ++j) block.at(1, block.slot[1][side[k].holes[j].first], column).Ev += f*side[k].holes[j].second;
        for(size_t j=0; j<side[k].electrons.size(); ++j) block.at(0, block.slot[0][side[k].electrons[j].first], column).Ev += f*side[k].electrons[j].second;
      }
    }
  }
  return true;
}


/*---------------------------------------------------------------------
 * trap-assisted tunneling. Electrons and holes in the same words: e is the band edge, which falls along the path (Ec, or -Ev
 * for holes), q the quasi-Fermi level (Efn, -Efp), E the energy, on the same scale
 */
struct NonlocalTunneling::Branch
{
  struct Stop { int node[3]; double w[3]; double e, q, length; };
  /// states of the band at t between the stops piece-1 and piece; e0, e1: the energies its part of the piece ends at, by
  /// the stop they belong to (e1: -1, the trap's level), s: the place between them
  struct Sample { int piece, e0, e1; double t, s, E, f, C, G, z; };

  std::vector<Stop> stops;
  std::vector<double> edge, length;    // e and length of the stops once more, for action()
  std::vector<Sample> samples;         // the first is the band at the trap
  double C, G;                         // sums: capture by the empty trap, emission of the full one, per 1/tau
  double trap;                         // level of the trap

  /// tunneling exponent S of energy E between the start and the piece m
  double action(double E, int m, double k) const
  {
    static thread_local double r[4096];
    const double * e = &edge[0], * l = &length[0];
    for(int i=0; i<m; ++i) { const double b = e[i] - E; r[i] = std::sqrt(b > 0.0 ? b : 0.0); }
    double S = 0.0;
    for(int i=1; i<m; ++i) S += l[i]*(r[i-1]*(r[i-1] + r[i]) + r[i]*r[i])/(r[i-1] + r[i] + 1e-200);
    S += l[m]*r[m-1]*r[m-1]*r[m-1]/(e[m-1] - e[m]);
    return k*2.0/3*S;
  }
};


bool NonlocalTunneling::_trace(const Part & part, const Triangle & start, int point, int carrier, double turn, Branch & b) const
{
  const double kT = part.kT, N = carrier ? part.Nv[start.node[point]] : part.Nc[start.node[point]];
  double Et = 0.5*kT*std::log(part.Nv[start.node[point]]/part.Nc[start.node[point]]);
  for(int i=0; i<3; ++i) Et += (i == point ? 2.0/3 : 1.0/6)*0.5*(part.levels[start.node[i]].Ec + part.levels[start.node[i]].Ev);
  b.stops.clear();
  b.edge.clear();
  b.length.clear();
  b.samples.clear();
  b.trap = carrier ? -Et : Et;
  Branch::Stop a;
  double gx = 0.0, gy = 0.0;
  a.e = a.q = a.length = 0.0;
  for(int i=0; i<3; ++i)
  {
    const Levels & l = part.levels[start.node[i]];
    const double e = carrier ? -l.Ev : l.Ec;
    a.node[i] = start.node[i];
    a.w[i] = i == point ? 2.0/3 : 1.0/6;
    a.e += a.w[i]*e;
    a.q += a.w[i]*(carrier ? -l.Efp : l.Efn);
    gx += e*start.gx[i];
    gy += e*start.gy[i];
  }
  b.stops.push_back(a);
  b.edge.push_back(a.e);
  b.length.push_back(0.0);
  Branch::Sample here = {0, 0, 0, 0.0, 0.0, a.e, 0.0, 0.0, 0.0, 0.0};
  here.C = N*std::exp(std::min((a.q - a.e)/kT, 300.0));
  here.G = N*std::exp((b.trap - a.e)/kT);
  here.z = (b.trap - a.q)/kT;
  b.C = here.C;
  b.G = here.G;
  b.samples.push_back(here);
  const double g = std::sqrt(gx*gx + gy*gy);
  if( g < TRAP_FLAT*eV/cm || a.e <= b.trap ) return false;

  static const double x1 = 0.5*std::sqrt(3.0/7 - 2.0/7*std::sqrt(1.2)), x2 = 0.5*std::sqrt(3.0/7 + 2.0/7*std::sqrt(1.2));
  static const double w1 = (18 + std::sqrt(30.0))/72, w2 = (18 - std::sqrt(30.0))/72;
  static const double gauss[4] = {0.5 - x2, 0.5 - x1, 0.5 + x1, 0.5 + x2}, weight[4] = {w2, w1, w1, w2}, middle = 0.5, whole = 1.0;
  Walker walk(part, start, a.w, -(gx*std::cos(turn) - gy*std::sin(turn))/g, -(gx*std::sin(turn) + gy*std::cos(turn))/g);
  int low = 0;                         // the stop with the lowest band edge so far
  double L = 0.0;
  for(int m=1; m<4096 && walk.next(); ++m)
  {
    Branch::Stop p;
    p.e = p.q = 0.0;
    for(int i=0; i<3; ++i)
    {
      const Levels & l = part.levels[walk.t->node[i]];
      p.node[i] = walk.t->node[i];
      p.w[i] = walk.w[i];
      p.e += p.w[i]*(carrier ? -l.Ev : l.Ec);
      p.q += p.w[i]*(carrier ? -l.Efp : l.Efn);
    }
    p.length = walk.length;
    b.stops.push_back(p);
    b.edge.push_back(p.e);
    b.length.push_back(p.length);
    L += p.length;
    const Branch::Stop & q = b.stops[m-1];
    if( p.e < b.stops[low].e - TRAP_STEP*eV && p.e < q.e - TRAP_STEP*eV )
    {
      // the band edge comes to energies it did not have before: states to tunnel to
      const int i0 = q.e <= b.stops[low].e ? m-1 : low, i1 = p.e > b.trap ? m : -1;
      const double e0 = b.stops[i0].e - TRAP_STEP*eV, e1 = i1 < 0 ? b.trap : p.e;
      if( e0 <= e1 ) break;
      const double S1 = b.action(e1, m, part.kt);
      const double change = (e0 - e1)/kT + 2*std::fabs(S1 - b.action(e0, m, part.kt));
      const int parts = static_cast<int>(std::min(change/3.0, 100.0)) + 1, points = change < 0.1 ? 1 : 4;
      const double * at = points == 1 ? &middle : gauss, * part_of = points == 1 ? &whole : weight;
      for(int j=0; j<parts; ++j)
        for(int k=0; k<points; ++k)
        {
          Branch::Sample s;
          s.piece = m; s.e0 = i0; s.e1 = i1;
          s.s = (j + at[k])/parts;
          s.E = e0 + s.s*(e1 - e0);
          s.t = (q.e - s.E)/(q.e - p.e);
          const double states = N*(e0 - e1)/kT*part_of[k]/parts*std::exp(-2*b.action(s.E, m, part.kt));
          const double level = q.q + s.t*(p.q - q.q), y = std::max(-600.0, std::min(600.0, (level - s.E)/kT));
          s.f = 1/(1 + std::exp(-y));
          s.C = states*s.f;
          s.G = states/(1 + std::exp(y))*std::exp((b.trap - s.E)/kT);
          s.z = (b.trap - level)/kT;
          b.C += s.C;
          b.G += s.G;
          b.samples.push_back(s);
        }
      if( i1 < 0 || N*std::exp(-2*S1)*(1 + (e1 - b.trap)/kT) < 1e-14*(b.C + b.G) ) break;
      low = m;
    }
    else if( p.e > b.stops[low].e + 3*kT ) break;         // up again
    if( L > LONGEST*nm ) break;
  }
  b.stops.resize(b.samples.back().piece + 1);             // nothing happens behind the last state
  return b.samples.size() > 1;
}


bool NonlocalTunneling::_trap(const Part & part, const Triangle & t, int point, const Branch & electrons, const Branch & holes, Path & path, Block * block) const
{
  const int home = t.node[point];
  const double kT = part.kT, volume = t.area/3;
  path.rate = path.pairs = 0.0;
  path.electrons.clear();
  path.holes.clear();
  path.d_electrons.clear();
  const Branch * branch[2] = {&electrons, &holes};
  if( electrons.samples.size() < 2 && holes.samples.size() < 2 ) return false;

  // ---- the trap: full[0] its occupation, full[1] = 1 - full[0], u the logarithm of their ratio ----
  const double rate[2] = {1/part.taun[home], 1/part.taup[home]};
  const double in = rate[0]*electrons.C + rate[1]*holes.G, out = rate[0]*electrons.G + rate[1]*holes.C;
  const double sum = in + out, full[2] = {in/sum, out/sum}, u = std::log(in/out);
  if( !(in > 0.0 && out > 0.0) ) return false;
  path.rate = 1.0;
  path.pairs = volume*rate[0]*rate[1]*(electrons.C*holes.C + electrons.G*holes.G)/sum;

  static thread_local std::vector<double> net[2], sample_net[2];      // what the band loses at each stop, and to each sample
  for(int s=0; s<2; ++s)
  {
    const Branch & b = *branch[s];
    net[s].assign(b.stops.size(), 0.0);
    sample_net[s].resize(b.samples.size());
    for(size_t i=0; i<b.samples.size(); ++i)
    {
      const Branch::Sample & a = b.samples[i];
      const double z = (s ? -u : u) + a.z;                              // 0: this state and the trap are in equilibrium
      const double r = rate[s]*(z < 1.0 && a.C > 0.0 ? -full[1-s]*a.C*std::expm1(z) : full[1-s]*a.C - full[s]*a.G);
      sample_net[s][i] = r;
      net[s][a.piece] += (a.piece ? a.t : 1.0)*r;
      if( a.piece ) net[s][a.piece-1] += (1 - a.t)*r;
    }
  }
  // the same trap without tunneling: it is in the recombination of the node already
  const Branch::Sample & n0 = electrons.samples[0], & p0 = holes.samples[0];
  const double in0 = rate[0]*n0.C + rate[1]*p0.G, out0 = rate[0]*n0.G + rate[1]*p0.C, sum0 = in0 + out0;
  const double split = -(n0.z + p0.z);                                  // (Efn - Efp)/kT
  const double R0 = rate[0]*rate[1]*(split < 1.0 ? n0.G*p0.G*std::expm1(split) : n0.C*p0.C - n0.G*p0.G)/sum0;
  for(int s=0; s<2; ++s)
  {
    Weights & w = s ? path.holes : path.electrons;
    for(size_t m=0; m<net[s].size(); ++m)
    {
      const double r = (m ? -net[s][m] : R0 - net[s][m])*volume;
      for(int i=0; i<3; ++i) if( branch[s]->stops[m].w[i] != 0.0 ) w.push_back(std::make_pair(branch[s]->stops[m].node[i], r*branch[s]->stops[m].w[i]));
    }
  }
  if( !block ) return true;

  // ---- derivatives to e and q of all stops of the two paths and to Et: columns e[0..], q[0..] of electrons, of holes, Et ----
  const size_t M[2] = {electrons.stops.size(), holes.stops.size()}, begin[2] = {0, 2*M[0]}, last = 2*(M[0] + M[1]), Z = last + 1;
  static thread_local std::vector<double> dC[2], dG[2], row[2], share[2], dS, dfull;
  for(int s=0; s<2; ++s)
  {
    const Branch & b = *branch[s];
    const double k = part.kt*2.0/3, side = s ? -1.0 : 1.0;              // d(trap level) = side dEt
    const size_t e = begin[s], q = begin[s] + M[s];
    dC[s].assign(Z, 0.0);
    dG[s].assign(Z, 0.0);
    row[s].assign(M[s]*Z, 0.0);                                         // d net at constant occupation of the trap
    share[s].assign(M[s], 0.0);                                         // d net/d full[0]
    for(size_t i=0; i<b.samples.size(); ++i)
    {
      const Branch::Sample & a = b.samples[i];
      const double cc = rate[s]*full[1-s]*a.C, cg = -rate[s]*full[s]*a.G, both = -side*rate[s]*(a.C + a.G);
      if( a.piece == 0 )
      {
        double * r = &row[s][0];
        dC[s][q] += a.C/kT; dC[s][e] -= a.C/kT;
        dG[s][last] += side*a.G/kT; dG[s][e] -= a.G/kT;
        r[q] += cc/kT; r[last] += side*cg/kT; r[e] -= (cc + cg)/kT;
        share[s][0] += both;
        continue;
      }
      const int m = a.piece;
      const Branch::Stop & p0 = b.stops[m-1], & p1 = b.stops[m];
      // the action: to the band edges, and to E
      dS.assign(m+1, 0.0);
      double dS_E = 0.0, ra = std::sqrt(std::max(b.stops[0].e - a.E, 0.0));
      for(int j=1; j<m; ++j)
      {
        const double rb = std::sqrt(std::max(b.stops[j].e - a.E, 0.0)), rr = ra + rb;
        if( rr > 0.0 )
        {
          const double w = 0.5*k*b.stops[j].length/(rr*rr), sa = w*(ra + 2*rb), sb = w*(rb + 2*ra);
          dS[j-1] += sa; dS[j] += sb; dS_E -= sa + sb;
        }
        ra = rb;
      }
      const double step = p0.e - p1.e, sa = 1.5*k*p1.length*ra/step, sd = k*p1.length*ra*ra*ra/(step*step);
      dS[m-1] += sa - sd; dS[m] += sd; dS_E -= sa;

      // E = (1-s) e0 + s e1, t = (e[m-1] - E)/step
      const size_t c0 = e + a.e0, c1 = a.e1 < 0 ? last : e + a.e1;
      const double s1 = a.e1 < 0 ? side : 1.0, range = b.stops[a.e0].e - TRAP_STEP*eV - (a.e1 < 0 ? b.trap : b.stops[a.e1].e);
      const double tilt = (p1.q - p0.q)/step;                           // dq'/dt over step
      // logarithms of C and G: terms of E, of t (through the quasi-Fermi level) and of the rest
      const double yc = (1 - a.f)/kT, yg = -a.f/kT;
      const double Ec = -2*dS_E - yc*(1 + tilt), Eg = -2*dS_E - yg*(1 + tilt) - 1/kT;
      const double r0 = (1 - a.t), r1 = a.t, net_i = sample_net[s][i];
      double * u0 = &row[s][(m-1)*Z], * u1 = &row[s][m*Z];
      struct Add { static void to(double * dC, double * dG, double * u0, double * u1, size_t c, double lc, double lg, double dt,
                                  double C, double G, double cc, double cg, double r0, double r1, double net)
      {
        dC[c] += C*lc; dG[c] += G*lg;
        const double d = cc*lc + cg*lg;
        u0[c] += r0*d - net*dt; u1[c] += r1*d + net*dt;
      } };
#define ADD(c, lc, lg, dt) Add::to(&dC[s][0], &dG[s][0], u0, u1, c, lc, lg, dt, a.C, a.G, cc, cg, r0, r1, net_i)
      ADD(c0, (1 - a.s)*Ec + 1/range, (1 - a.s)*Eg + 1/range, -(1 - a.s)/step);
      ADD(c1, s1*(a.s*Ec - 1/range), s1*(a.s*Eg - 1/range), -s1*a.s/step);
      ADD(last, 0.0, side/kT, 0.0);
      for(int j=0; j<=m; ++j) ADD(e + j, -2*dS[j], -2*dS[j], 0.0);
      ADD(e + m-1, yc*tilt*(1 - a.t), yg*tilt*(1 - a.t), (1 - a.t)/step);
      ADD(e + m, yc*tilt*a.t, yg*tilt*a.t, a.t/step);
      ADD(q + m-1, yc*(1 - a.t), yg*(1 - a.t), 0.0);
      ADD(q + m, yc*a.t, yg*a.t, 0.0);
#undef ADD
      share[s][m-1] += r0*both;
      share[s][m] += r1*both;
    }
  }
  dfull.resize(Z);
  for(size_t c=0; c<Z; ++c)
  {
    const double d_in = rate[0]*dC[0][c] + rate[1]*dG[1][c], d_out = rate[0]*dG[0][c] + rate[1]*dC[1][c];
    dfull[c] = (full[1]*d_in - full[0]*d_out)/sum;
  }
  // R0 = rate[0]*(empty0*C0 - full0*G0)
  std::vector<double> dR0(Z, 0.0);
  {
    const double f0 = in0/sum0, f1 = out0/sum0, w = rate[0]*(n0.C + n0.G);
    const size_t en = 0, qn = M[0], ep = begin[1], qp = begin[1] + M[1];
    const double C = n0.C/kT, G = n0.G/kT, B = p0.C/kT, H = p0.G/kT;
    const double d_in[5] = {-rate[0]*C, rate[0]*C, -rate[1]*H, 0.0, -rate[1]*H}, d_out[5] = {-rate[0]*G, 0.0, -rate[1]*B, rate[1]*B, rate[0]*G};
    const double own[5] = {-rate[0]*(f1*C - f0*G), rate[0]*f1*C, 0.0, 0.0, -rate[0]*f0*G};
    const size_t col[5] = {en, qn, ep, qp, last};
    for(int i=0; i<5; ++i) dR0[col[i]] += own[i] - w*(f1*d_in[i] - f0*d_out[i])/sum0;
  }

  // ---- to the nodes ----
  for(int s=0; s<2; ++s)
    for(size_t m=0; m<M[s]; ++m)
      for(int i=0; i<3; ++i) if( branch[s]->stops[m].w[i] != 0.0 ) { block->place(2, branch[s]->stops[m].node[i]); block->place(s, branch[s]->stops[m].node[i]); }
  const size_t n_col = block->columns.size();
  const Term zero = {0, 0.0, 0.0, 0.0, 0.0};
  static thread_local std::vector<Term> line;
  for(int s=0; s<2; ++s)
  {
    block->values[s].assign(block->rows[s].size()*n_col, zero);
    for(size_t m=0; m<M[s]; ++m)
    {
      line.assign(n_col, zero);
      const double * r = &row[s][m*Z];
      struct Get { static double of(const double * r, double share, const std::vector<double> & dfull, const std::vector<double> & dR0, size_t m, size_t c)
      { return -(r[c] + share*dfull[c]) + (m ? 0.0 : dR0[c]); } };
      for(int b=0; b<2; ++b)
        for(size_t j=0; j<M[b]; ++j)
        {
          const double de = Get::of(r, share[s][m], dfull, dR0, m, begin[b]+j), dq = Get::of(r, share[s][m], dfull, dR0, m, begin[b]+M[b]+j);
          for(int i=0; i<3; ++i)
          {
            const double w = branch[b]->stops[j].w[i];
            if( w == 0.0 ) continue;
            Term & c = line[block->slot[2][branch[b]->stops[j].node[i]]];
            if( b ) { c.Ev -= w*de; c.Efp -= w*dq; } else { c.Ec += w*de; c.Efn += w*dq; }
          }
        }
      const double dt = Get::of(r, share[s][m], dfull, dR0, m, last);
      for(int i=0; i<3; ++i)
      {
        Term & c = line[block->slot[2][t.node[i]]];
        c.Ec += 0.5*electrons.stops[0].w[i]*dt;
        c.Ev += 0.5*electrons.stops[0].w[i]*dt;
      }
      for(int i=0; i<3; ++i)
      {
        const double w = branch[s]->stops[m].w[i]*volume;
        if( w == 0.0 ) continue;
        Term * to = &block->at(s, block->slot[s][branch[s]->stops[m].node[i]], 0);
        for(size_t c=0; c<n_col; ++c) { to[c].Ec += w*line[c].Ec; to[c].Ev += w*line[c].Ev; to[c].Efn += w*line[c].Efn; to[c].Efp += w*line[c].Efp; }
      }
    }
  }
  return true;
}


bool NonlocalTunneling::_path(const Part & part, const Triangle & t, int point, int model, Path & path) const
{
  if( model == 0 ) return _walk(part, t, point, 0.0, false, path);
  static thread_local Branch branch[2];
  for(int s=0; s<2; ++s) _trace(part, t, point, s, 0.0, branch[s]);
  return _trap(part, t, point, branch[0], branch[1], path, 0);
}


/*---------------------------------------------------------------------
 * the derivatives of one point's rows
 */
bool NonlocalTunneling::_block(const Part & part, const Triangle & t, int point, int model, Path & path, Block & block) const
{
  if( model == 0 ) return _walk_block(part, t, point, path, block);
  static thread_local Branch branch[2], turned[2];
  static thread_local Path side;
  for(int s=0; s<2; ++s) _trace(part, t, point, s, 0.0, branch[s]);
  if( !_trap(part, t, point, branch[0], branch[1], path, 0) || path.pairs < WEAK*part.strongest[1] ) return false;
  block.clear(part.x.size());
  _trap(part, t, point, branch[0], branch[1], path, &block);

  // the paths follow the slopes of the two band edges in the triangle
  const double h = 1e-7;                                  // rad
  const Term zero = {0, 0.0, 0.0, 0.0, 0.0};
  for(int s=0; s<2; ++s)
  {
    double gx = 0.0, gy = 0.0;
    for(int i=0; i<3; ++i) { const Levels & l = part.levels[t.node[i]]; gx += (s ? l.Ev : l.Ec)*t.gx[i]; gy += (s ? l.Ev : l.Ec)*t.gy[i]; }
    const double g2 = gx*gx + gy*gy;
    if( branch[s].samples.size() < 2 || !(g2 > 0.0) ) continue;
    _trace(part, t, point, s, h, turned[s]);
    if( !_trap(part, t, point, s ? branch[0] : turned[0], s ? turned[1] : branch[1], side, 0) ) continue;
    for(int k=0; k<2; ++k)
      for(int r=0; r<2; ++r)
      {
        const Weights & w = k ? (r ? path.holes : path.electrons) : (r ? side.holes : side.electrons);
        for(size_t j=0; j<w.size(); ++j) block.place(r, w[j].first);
        block.values[r].resize(block.rows[r].size()*block.columns.size(), zero);
        for(int i=0; i<3; ++i)
        {
          const double f = (k ? -1 : 1)/h*(gx*t.gy[i] - gy*t.gx[i])/g2;
          const int column = block.slot[2][t.node[i]];
          for(size_t j=0; j<w.size(); ++j)
          {
            Term & c = block.at(r, block.slot[r][w[j].first], column);
            (s ? c.Ev : c.Ec) += f*w[j].second;
          }
        }
      }
  }
  return true;
}


void NonlocalTunneling::_check(Part & part, int model) const
{
  const double h = 1e-8*eV;                               // larger steps turn paths in weak fields across mesh lines
  // a path that starts where a band edge is nearly flat may turn within h: errors also count by the part a path has of the total
  double total = 0.0, worst = 0.0, weighted = 0.0;
  int n_path = 0;
  Path path;
  Block block;
  for(int pass=0; pass<2; ++pass)
    for(size_t k=0; k<part.triangles.size(); ++k)
    {
      const Triangle & t = part.triangles[k];
      if( t.owner != static_cast<int>(Genius::processor_id()) ) continue;
      for(int point=0; point<3; ++point)
      {
        if( pass == 0 ) { if( _path(part, t, point, model, path) ) total += path.pairs; continue; }
        if( !_block(part, t, point, model, path, block) || path.pairs < 1e-9*total ) continue;
        ++n_path;
        // (column's node, level), (row's node, carrier) -> derivative and difference
        std::map<std::pair<int, int>, std::map<std::pair<int, int>, std::pair<double, double> > > D;
        for(int s=0; s<2; ++s)
          for(size_t i=0; i<block.rows[s].size(); ++i)
            for(size_t j=0; j<block.columns.size(); ++j)
            {
              const Term & d = block.at(s, i, j);
              const std::pair<int, int> row(block.rows[s][i], s);
              const double value[4] = {d.Ec, d.Ev, d.Efn, d.Efp};
              for(int k=0; k<4; ++k) if( value[k] != 0.0 ) D[std::make_pair(block.columns[j], k)][row].first += value[k];
            }
        double error = 0.0, norm = 0.0;
        for(std::map<std::pair<int, int>, std::map<std::pair<int, int>, std::pair<double, double> > >::iterator c=D.begin(); c!=D.end(); ++c)
        {
          Levels & l = part.levels[c->first.first];
          double * value[4] = {&l.Ec, &l.Ev, &l.Efn, &l.Efp};
          double & v = *value[c->first.second];
          const double v0 = v;
          for(int side=0; side<2; ++side)
          {
            v = v0 + (side ? -h : h);
            if( !_path(part, t, point, model, path) ) continue;
            const double f = path.rate*(side ? -1 : 1)/(2*h);
            for(size_t i=0; i<path.electrons.size(); ++i) c->second[std::make_pair(path.electrons[i].first, 0)].second += f*path.electrons[i].second;
            for(size_t i=0; i<path.holes.size(); ++i) c->second[std::make_pair(path.holes[i].first, 1)].second += f*path.holes[i].second;
          }
          v = v0;
          for(std::map<std::pair<int, int>, std::pair<double, double> >::const_iterator r=c->second.begin(); r!=c->second.end(); ++r)
          {
            error = std::max(error, std::fabs(r->second.first - r->second.second));
            norm = std::max(norm, std::fabs(r->second.second));
          }
        }
        if( norm > 0.0 && path.pairs > 1e-4*total ) worst = std::max(worst, error/norm);
        weighted += error*part.kT/total;
      }
    }
  Parallel::max(worst);
  Parallel::sum(weighted);
  Parallel::sum(n_path);
  MESSAGE<<(model ? "TAT" : "BBT")<<"=nonlocal: derivatives of "<<n_path<<" paths, largest error of a strong path "<<worst<<", sum of all errors "<<weighted<<std::endl; RECORD();
}


void NonlocalTunneling::function(const PetscScalar * x, Vec r)
{
  if( SolverSpecify::Type == SolverSpecify::EQUILIBRIUM ) return;        // no net tunneling

  std::vector<PetscInt> rows;
  std::vector<PetscScalar> values;
  Path path;
  for(size_t n=0; n<_parts.size(); ++n)
  {
    Part & part = _parts[n];
    _levels(part, x);
    for(int model=0; model<2; ++model)
    {
      part.strongest[model] = 0.0;
      if( !part.on[model] ) continue;
      for(size_t k=0; k<part.triangles.size(); ++k)
      {
        const Triangle & t = part.triangles[k];
        if( t.owner != static_cast<int>(Genius::processor_id()) ) continue;
        for(int point=0; point<3; ++point)
        {
          if( !_path(part, t, point, model, path) ) continue;
          part.strongest[model] = std::max(part.strongest[model], path.pairs);
          for(size_t i=0; i<path.holes.size(); ++i)
          {
            rows.push_back(part.offset[path.holes[i].first] + part.p);
            values.push_back(path.rate*path.holes[i].second);
          }
          for(size_t i=0; i<path.electrons.size(); ++i)
          {
            rows.push_back(part.offset[path.electrons[i].first] + part.n);
            values.push_back(path.rate*path.electrons[i].second);
          }
        }
      }
    }
  }
  if( rows.size() ) VecSetValues(r, rows.size(), &rows[0], &values[0], ADD_VALUES);
}


void NonlocalTunneling::jacobian(const PetscScalar * x, SparseMatrix<PetscScalar> * jac)
{
  if( SolverSpecify::Type == SolverSpecify::EQUILIBRIUM ) return;

  static const char * const word = std::getenv("GENIUS_NONLOCAL_BBT");
  static const bool check = word && std::string(word) == "check";
  Path path;
  Block block;
  std::vector<PetscInt> cols;
  std::vector<PetscScalar> values;
  for(size_t n=0; n<_parts.size(); ++n)
  {
    Part & part = _parts[n];
    _levels(part, x);
    if( check ) for(int model=0; model<2; ++model) if( part.on[model] ) _check(part, model);

    // the terms of all points, by row (electrons, holes of each node) and column; sorted and added up when a row gets long
    typedef std::vector< std::pair<PetscInt, PetscScalar> > Row;
    std::vector<Row> table(2*part.x.size());
    std::vector<size_t> limit(2*part.x.size(), 1024);
    struct Pack { static void sum(Row & row)
    {
      std::sort(row.begin(), row.end());
      size_t k = 0;
      for(size_t i=1; i<row.size(); ++i)
        if( row[i].first == row[k].first ) row[k].second += row[i].second;
        else row[++k] = row[i];
      if( !row.empty() ) row.resize(k+1);
    } };

    for(int model=0; model<2; ++model)
    {
      if( !part.on[model] ) continue;
      const double drop = DROP*part.strongest[model]/part.kT;
      for(size_t k=0; k<part.triangles.size(); ++k)
      {
        const Triangle & t = part.triangles[k];
        if( t.owner != static_cast<int>(Genius::processor_id()) ) continue;
        for(int point=0; point<3; ++point)
        {
          if( !_block(part, t, point, model, path, block) ) continue;
          for(int s=0; s<2; ++s)
            for(size_t i=0; i<block.rows[s].size(); ++i)
            {
              Row & row = table[2*block.rows[s][i] + s];
              for(size_t j=0; j<block.columns.size(); ++j)
              {
                const Term & d = block.at(s, i, j);
                if( std::max(std::max(std::fabs(d.Ec), std::fabs(d.Ev)), std::max(std::fabs(d.Efn), std::fabs(d.Efp))) <= drop ) continue;
                const Levels & l = part.levels[block.columns[j]];
                const PetscInt node = part.offset[block.columns[j]];
                // the four levels move with the potential or with the quantum model's band edges
                double psi = 0.0;
                if( l.quantum_c ) { if( d.Ec != 0.0 ) row.push_back(std::make_pair(static_cast<PetscInt>(node + part.Eqc), d.Ec)); }
                else psi += d.Ec;
                if( l.quantum_v ) { if( d.Ev != 0.0 ) row.push_back(std::make_pair(static_cast<PetscInt>(node + part.Eqv), d.Ev)); }
                else psi += d.Ev;
                if( d.Efn != 0.0 )
                {
                  row.push_back(std::make_pair(static_cast<PetscInt>(node + part.n), d.Efn*l.dn));
                  if( part.Eqc != invalid_uint ) row.push_back(std::make_pair(static_cast<PetscInt>(node + part.Eqc), d.Efn));
                  else psi += d.Efn;
                }
                if( d.Efp != 0.0 )
                {
                  row.push_back(std::make_pair(static_cast<PetscInt>(node + part.p), d.Efp*l.dp));
                  if( part.Eqv != invalid_uint ) row.push_back(std::make_pair(static_cast<PetscInt>(node + part.Eqv), d.Efp));
                  else psi += d.Efp;
                }
                if( psi != 0.0 ) row.push_back(std::make_pair(static_cast<PetscInt>(node + part.psi), -e*psi));
              }
              size_t & most = limit[2*block.rows[s][i] + s];
              if( row.size() > most ) { Pack::sum(row); most = std::max(most, 2*row.size()); }
            }
        }
      }
    }

    for(size_t i=0; i<table.size(); ++i)
    {
      if( table[i].empty() ) continue;
      Pack::sum(table[i]);
      cols.clear();
      values.clear();
      for(size_t k=0; k<table[i].size(); ++k) { cols.push_back(table[i][k].first); values.push_back(table[i][k].second); }
      jac->add_row(part.offset[i/2] + (i%2 ? part.p : part.n), static_cast<int>(cols.size()), &cols[0], &values[0]);
    }
  }
}


void NonlocalTunneling::shift_jacobian(const PetscScalar * x, const std::map<const FVM_Node *, std::map<PetscInt, double> > & shifts,
                                       SparseMatrix<PetscScalar> * jac)
{
  Path path;
  Block block;
  for(size_t n=0; n<_parts.size(); ++n)
  {
    Part & part = _parts[n];
    _levels(part, x);

    // the shifts of all processors: node, number of potentials, their columns, the derivatives
    std::vector<double> data;
    for(size_t i=0; i<part.own.size(); ++i)
    {
      std::map<const FVM_Node *, std::map<PetscInt, double> >::const_iterator it = shifts.find(part.own[i].second);
      if( it == shifts.end() ) continue;
      data.push_back(part.own[i].first);
      data.push_back(it->second.size());
      for(std::map<PetscInt, double>::const_iterator d=it->second.begin(); d!=it->second.end(); ++d) { data.push_back(d->first); data.push_back(d->second); }
    }
    Parallel::allgather(data);
    std::map<int, size_t> place;
    for(size_t i=0; i<data.size(); i+=2+2*static_cast<size_t>(data[i+1])) place[static_cast<int>(data[i])] = i;

    for(int model=0; model<2; ++model)
    {
      if( !part.on[model] ) continue;
      for(size_t k=0; k<part.triangles.size(); ++k)
      {
        const Triangle & t = part.triangles[k];
        if( t.owner != static_cast<int>(Genius::processor_id()) ) continue;
        for(int point=0; point<3; ++point)
        {
          if( !_block(part, t, point, model, path, block) ) continue;
          for(size_t c=0; c<block.columns.size(); ++c)
          {
            const std::map<int, size_t>::const_iterator at = place.find(block.columns[c]);
            if( at == place.end() ) continue;
            for(int s=0; s<2; ++s) for(size_t i=0; i<block.rows[s].size(); ++i)
            {
              const Term & d = block.at(s, i, c);
              // a shift lifts the conduction band and lowers the valence band; at constant n and p the quasi-Fermi levels follow
              const double f = (d.Ec + d.Efn - d.Ev - d.Efp)*eV;
              const PetscInt row = part.offset[block.rows[s][i]] + (s ? part.p : part.n);
              const size_t m = static_cast<size_t>(data[at->second+1]);
              for(size_t j=0; j<m; ++j)
              {
                PetscInt col = static_cast<PetscInt>(data[at->second+2+2*j]);
                PetscScalar value = f*data[at->second+3+2*j];
                jac->add_row(row, 1, &col, &value);
              }
            }
          }
        }
      }
    }
  }
}
