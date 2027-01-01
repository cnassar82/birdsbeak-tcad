// Aging of the gate interface (2026-12-31): AGING Type=Stress keeps what the interface goes through at the present operating
// point, AGING Type=Damage puts charge and interface traps there. The laws are power laws of the local field and of the local
// heating; their constants, and with them time and temperature, come with the card. The rates are those of the stressed
// device before the damage.

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <set>

#include "aging.h"
#include "mesh_base.h"
#include "elem.h"
#include "simulation_system.h"
#include "semiconductor_region.h"
#include "insulator_region.h"
#include "boundary_condition_is.h"
#include "boundary_condition_collector.h"
#include "solver_specify.h"
#include "parallel.h"

using PhysicalUnit::e;
using PhysicalUnit::eV;
using PhysicalUnit::V;
using PhysicalUnit::A;
using PhysicalUnit::cm;
using PhysicalUnit::um;
using PhysicalUnit::nm;

typedef InsulatorSemiconductorInterfaceBC Interface;

/// levels of the new traps, 0.1 eV apart over the gap of silicon as those of Wafer Fab's dit: the upper half acceptors, the
/// lower half donors, so that they are neutral with the Fermi level at midgap
static const unsigned int LEVELS = 12;
static const double GAP = 1.12;


/// share of the new traps that is charged while a channel or an accumulation layer conducts: the Fermi level at the surface is then
/// 0.43 to 0.56 eV from midgap, and the traps in between, 0.38 to 0.5 of all, hold a charge
static const double CHARGED = 0.44;


/**
 * Lucky electrons (Tam, Ko, Hu 1984), from wherever they get hot: an element of the semiconductor with the current density J
 * and the force F on the quasi-Fermi level of its carriers sends J exp(-energy/(lambda F)) of them on their way, and
 * exp(-distance/reach) of these arrive at a point of the interface. The force is the one that impact ionization uses. Electrons
 * and holes each have their own current, force and mean free path, and both count.
 *
 * Not the force along the interface: with the gate well below the drain the current leaves the surface before the carriers
 * are hot, and that force hardly grows with the drain voltage any more.
 */
struct HotSource { double x, y, F, K; };       // cm, cm, V/cm, A


/// J exp(-energy/(lambda F)) of one carrier in an element, false: none. Without carriers at a node it has no quasi-Fermi level
static bool hot_source(const Elem * elem, const HotCarriers & hot, const bool holes, const double J, double row[4])
{
  std::vector<PetscScalar> Q;
  for(unsigned int n=0; n<elem->n_nodes(); ++n)
  {
    const FVM_NodeData * d = elem->get_fvm_node(n)->node_data();
    if( !((holes ? d->p() : d->n()) > 0) ) return false;
    Q.push_back((holes ? d->qFp() : d->qFn())/e);
  }
  const double F = elem->gradient(Q).size()/(V/cm);
  if( !(F > 0) || !std::isfinite(F) ) return false;
  const double K = J*elem->volume()/A*std::exp(-hot.energy/((holes ? hot.lambda_p : hot.lambda_n)*F));
  if( !(K > 0) || !std::isfinite(K) ) return false;
  const Point c = elem->centroid();
  row[0] = c(0)/cm; row[1] = c(1)/cm; row[2] = F; row[3] = K;
  return true;
}


/// the hot carriers of a semiconductor region from all processors; flat devices only
static std::vector<HotSource> hot_sources(const SimulationSystem & system, const SemiconductorSimulationRegion * semi, const HotCarriers & hot)
{
  std::vector<HotSource> found;
  if( system.mesh().mesh_dimension() != 2 ) return found;
  std::vector<double> all;
  for(unsigned int i=0; i<semi->n_cell(); ++i)
  {
    const Elem * elem = semi->get_region_elem(i);
    if( !elem->on_processor() ) continue;
    const FVM_CellData * cell = semi->get_region_elem_data(i);
    double row[4];
    if( hot_source(elem, hot, false, cell->Jn().size(), row) ) all.insert(all.end(), row, row + 4);
    if( hot_source(elem, hot, true,  cell->Jp().size(), row) ) all.insert(all.end(), row, row + 4);
  }
  Parallel::allgather(all);
  double largest = 0.0;
  for(size_t i=0; i+4<=all.size(); i+=4) largest = std::max(largest, all[i+3]);
  for(size_t i=0; i+4<=all.size(); i+=4)
  {
    const HotSource s = {all[i], all[i+1], all[i+2], all[i+3]};
    if( s.K > 1e-12*largest ) found.push_back(s);
  }
  return found;
}


/**
 * the interfaces that age: all those of a semiconductor that has a gate, for hot carriers also arrive below spacers of another
 * material. Without any gate (an insulator of two layers hides it) those of every semiconductor but polysilicon.
 * \p gate: false without a gate
 */
static std::vector<Interface *> aging_interfaces(SimulationSystem & system, bool & gate)
{
  std::vector<Interface *> all, found;
  std::set<const SimulationRegion *> channel;
  for(unsigned int n=0; n<system.get_bcs()->n_bcs(); ++n)
  {
    Interface * bc = dynamic_cast<Interface *>(system.get_bcs()->get_bc(n));
    if( !bc ) continue;
    all.push_back(bc);
    if( bc->has_gate() ) channel.insert(bc->bc_regions().first);
  }
  gate = !channel.empty();
  for(size_t i=0; i<all.size(); ++i)
    if( gate ? channel.count(all[i]->bc_regions().first) > 0 : all[i]->bc_regions().first->material() != "PolySi" ) found.push_back(all[i]);
  return found;
}


double Interface::gate_distance() const
{
  double t = 1e30;
  for(size_t k=0; k<_gate_target.size(); ++k) if( !_gate_target[k].covered ) t = std::min(t, _gate_target[k].t);
  for(size_t k=0; k<_far_gate_target.size(); ++k) if( !_far_gate_target[k].covered ) t = std::min(t, _far_gate_target[k].t);
  return t;
}


void Interface::aging_stress(const std::vector<HotSource> & sources, const double reach, const double farthest)
{
  const SemiconductorSimulationRegion * semi = dynamic_cast<const SemiconductorSimulationRegion *>(bc_regions().first);
  std::map<const Node *, double> charge;       // without the damage
  for(size_t i=0; i<_aging.size(); ++i) charge[_aging[i].node] = _aging[i].charge;

  std::map<const Node *, const GateTarget *> target;
  for(size_t k=0; k<_gate_target.size(); ++k)
    if( !_gate_target[k].covered ) target[_gate_target[k].node] = &_gate_target[k];
  for(size_t k=0; k<_far_gate_target.size(); ++k)
    if( !_far_gate_target[k].covered && _far_gate_target[k].t <= farthest ) target[_far_gate_target[k].node] = &_far_gate_target[k];

  _aging.clear();
  const AdvancedModel none;
  GateFlow flow;
  for(node_iterator it=nodes_begin(); it!=nodes_end(); ++it)
  {
    const FVM_Node * node = get_region_fvm_node(*it, semi);
    const FVM_Node * insulator_node = get_region_fvm_node(*it, bc_regions().second);
    if( !node || !node->on_processor() || !insulator_node ) continue;
    const FVM_NodeData * d = node->node_data();
    AgingNode a;
    a.node = *it;
    a.area = 0.0;
    for(FVM_Node::fvm_ghost_node_iterator g=node->ghost_node_begin(); g!=node->ghost_node_end(); ++g)
      if( g->first == insulator_node ) a.area += g->second.second;
    a.t = a.E = 0.0;
    std::map<const Node *, const GateTarget *>::const_iterator gate = target.find(*it);
    if( gate != target.end() )
    {
      _gate_flow(*gate->second, none, NULL, GateFlow::DDML1, false, flow);
      a.t = gate->second->t;
      a.E = flow.E;
    }
    a.n = d->n();
    a.p = d->p();
    a.F = a.K = 0.0;
    for(size_t k=0; k<sources.size(); ++k)
    {
      const double dx = (**it)(0)/cm - sources[k].x, dy = (**it)(1)/cm - sources[k].y;
      const double K = sources[k].K*std::exp(-std::sqrt(dx*dx + dy*dy)/reach)/reach;
      a.K += K;
      a.F += K*sources[k].F;
    }
    if( a.K > 0 ) a.F /= a.K;
    a.charge = charge.count(*it) ? charge[*it] : d->interface_charge();
    a.Nf = a.Nit = 0.0;
    _aging.push_back(a);
  }
}


void Interface::aging_damage(const AgingLaw & law)
{
  SemiconductorSimulationRegion * semi = const_cast<SemiconductorSimulationRegion *>(dynamic_cast<const SemiconductorSimulationRegion *>(bc_regions().first));
  PMIS_Trap * trap = semi->material()->trap;
  if( _aging_levels.empty() )
    for(unsigned int i=0; i<LEVELS; ++i)
    {
      const double E = (-0.5*GAP + (i + 0.5)*GAP/LEVELS)*eV;
      _aging_levels.push_back(trap->add_level(PMIS_Trap::Interface, E > 0 ? PMIS_Trap::Acceptor : PMIS_Trap::Donor, E, 1e-15*cm*cm, 1e-15*cm*cm));
    }
  for(size_t i=0; i<_aging.size(); ++i)
  {
    AgingNode & a = _aging[i];
    a.Nf = a.Nit = 0.0;
    const double E = -a.E/(1e6*V/cm);          // positive: the field pulls holes to the surface
    if( E > 0 && a.t > 0 )
    {
      a.Nf  = law.Nf*std::pow(E, law.Nf_power);
      a.Nit = law.Nit*std::pow(E, law.Nit_power)*std::pow(nm/a.t, law.Nit_tox);
    }
    if( law.hot > 0 && a.K > 0 ) a.Nit += std::min(law.hot_max, law.hot*std::pow(a.K, law.hot_power));

    FVM_Node * node = get_region_fvm_node(a.node, semi);
    node->node_data()->interface_charge() = a.charge + e*a.Nf/(cm*cm);
    FVM_NodeData * d = node->node_data();
    semi->material()->mapping(a.node, d, SolverSpecify::clock);
    const PetscScalar nie = semi->material()->band->nie(d->p(), d->n(), d->T());
    for(unsigned int k=0; k<LEVELS; ++k)
    {
      trap->set_density(_aging_levels[k], a.Nit/LEVELS/(cm*cm));
      trap->settle(_aging_levels[k], d->p(), d->n(), nie, d->T());
    }
  }
  semi->advanced_model().Trap = true;
}


/// the damage also scatters the carriers that pass it: every node of the semiconductor near the aged surface gets the density of
/// the nearest point of it, and the mobility model decides how deep that reaches (IALM: 3 nm). Fixed charge counts as the traps
/// that hold as much charge
static void scattering(SimulationSystem & system, const std::vector<Interface *> & interfaces)
{
  const double reach = 60*nm;
  const bool flat = system.mesh().mesh_dimension() == 2;
  std::map<const SimulationRegion *, std::vector<double> > surface;       // x, y, z, width, traps
  for(size_t i=0; i<interfaces.size(); ++i)
  {
    std::vector<double> & rows = surface[interfaces[i]->bc_regions().first];
    const std::vector<Interface::AgingNode> & nodes = interfaces[i]->aging_nodes();
    for(size_t k=0; k<nodes.size(); ++k)
    {
      const Interface::AgingNode & a = nodes[k];
      const double row[] = {(*a.node)(0), (*a.node)(1), (*a.node)(2), flat ? a.area : std::sqrt(a.area), a.Nit + a.Nf/CHARGED};
      rows.insert(rows.end(), row, row + 5);
    }
  }
  for(unsigned int r=0; r<system.n_regions(); ++r)
  {
    SimulationRegion * region = system.region(r);
    if( !surface.count(region) ) continue;
    std::vector<double> & rows = surface[region];
    Parallel::allgather(rows);
    SimulationRegion::local_node_iterator it = region->on_local_nodes_begin();
    for(; it!=region->on_local_nodes_end(); ++it)
    {
      FVM_NodeData * d = (*it)->node_data();
      d->aged_traps() = 0.0;
      if( d->dmin() > reach ) continue;
      const Point & p = *(*it)->root_node();
      double nearest = 1e300, width = 0.0, traps = 0.0;
      for(size_t k=0; k+5<=rows.size(); k+=5)
      {
        const double x = p(0)-rows[k], y = p(1)-rows[k+1], z = p(2)-rows[k+2], s = x*x + y*y + z*z;
        if( s < nearest ) { nearest = s; width = rows[k+3]; traps = rows[k+4]; }
      }
      // else the surface above the node is another one, without damage
      if( nearest <= d->dmin()*d->dmin() + width*width ) d->aged_traps() = traps/(cm*cm);
    }
  }
}


/// writes the nodes of all interfaces, and returns the largest field [V/cm], hot-carrier current [A/cm] and damage [cm^-2]
static std::vector<double> report(const std::vector<Interface *> & interfaces, const std::string & file)
{
  std::vector<double> largest(4, 0.0);
  std::ofstream out;
  if( !file.empty() && Genius::processor_id() == 0 )
  {
    out.open(file.c_str());
    out<<"# Title: Aging of the gate interface\n# Variables: \n";
    const char * name[] = {"Interface", "x [um]", "y [um]", "Length [um]", "Insulator [nm]", "E_ox [V/cm]", "n [cm-3]", "p [cm-3]",
                           "F_hot [V/cm]", "I_hot [A/cm]", "dNf [cm-2]", "dNit [cm-2]"};
    for(int i=0; i<12; ++i) out<<"#\t"<<i+1<<"\t"<<name[i]<<"\n";
    out<<"\n"<<std::scientific<<std::setprecision(8);
  }
  for(size_t k=0; k<interfaces.size(); ++k)
  {
    std::vector<double> v;
    const std::vector<Interface::AgingNode> & nodes = interfaces[k]->aging_nodes();
    for(size_t i=0; i<nodes.size(); ++i)
    {
      const Interface::AgingNode & a = nodes[i];
      const double row[] = {(*a.node)(0)/um, (*a.node)(1)/um, a.area/um, a.t/nm, a.E/(V/cm), a.n*cm*cm*cm, a.p*cm*cm*cm, a.F, a.K, a.Nf, a.Nit};
      v.insert(v.end(), row, row + 11);
      largest[0] = std::max(largest[0], std::fabs(row[4]));
      largest[1] = std::max(largest[1], a.K);
      largest[2] = std::max(largest[2], a.Nf);
      largest[3] = std::max(largest[3], a.Nit);
    }
    Parallel::allgather(v);
    std::vector< std::vector<double> > rows;
    for(size_t i=0; i+11<=v.size(); i+=11) rows.push_back(std::vector<double>(v.begin()+i, v.begin()+i+11));
    std::sort(rows.begin(), rows.end());
    if( out.is_open() )
      for(size_t i=0; i<rows.size(); ++i)
      {
        out<<k;
        for(int j=0; j<11; ++j) out<<"\t"<<rows[i][j];
        out<<"\n";
      }
  }
  Parallel::max(largest);
  return largest;
}


bool aging_stress(SimulationSystem & system, const HotCarriers & hot, const std::string & file)
{
  bool gate;
  const std::vector<Interface *> interfaces = aging_interfaces(system, gate);
  if( interfaces.empty() )
  {
    MESSAGE<<"ERROR: AGING: no interface between silicon and an insulator."<<std::endl; RECORD();
    return false;
  }
  const bool flat = system.mesh().mesh_dimension() == 2;
  if( !gate )
  {
    MESSAGE<<"Warning: AGING: no gate within "<<(flat ? 200 : 30)<<" nm of the semiconductor through a single insulator: the field of the "
           <<"insulator is unknown, only hot carriers make damage."<<std::endl; RECORD();
  }
  unsigned int covered = 0;
  for(size_t i=0; i<interfaces.size(); ++i) covered += interfaces[i]->covered_nodes();
  if( gate && covered )
  {
    MESSAGE<<"Warning: AGING: the gate lies behind a second insulator: the field of the insulator next to the semiconductor is unknown there and "
           <<"makes no damage."<<std::endl; RECORD();
  }
  if( !flat )
  {
    MESSAGE<<"Warning: AGING: hot carriers are calculated in two-dimensional devices only, here there are none."<<std::endl; RECORD();
  }
  // thin oxides: all within 30 nm; thick ones: not the surface beside the gate, whose nearest point is its edge
  double nearest = 1e30;
  for(size_t i=0; i<interfaces.size(); ++i) nearest = std::min(nearest, interfaces[i]->gate_distance());
  Parallel::min(nearest);
  const double farthest = std::max(30*nm, 1.5*nearest);
  std::map<const SimulationRegion *, std::vector<HotSource> > sources;
  for(size_t i=0; i<interfaces.size(); ++i)
  {
    const SimulationRegion * region = interfaces[i]->bc_regions().first;
    if( !sources.count(region) ) sources[region] = hot_sources(system, dynamic_cast<const SemiconductorSimulationRegion *>(region), hot);
    interfaces[i]->aging_stress(sources[region], hot.reach, farthest);
  }
  const std::vector<double> m = report(interfaces, file);
  MESSAGE<<"Aging: stress kept. Largest oxide field "<<m[0]/1e6<<" MV/cm, largest hot-carrier current "<<m[1]<<" A/cm."<<std::endl; RECORD();
  return true;
}


bool aging_damage(SimulationSystem & system, const AgingLaw & given, const std::string & file)
{
  bool gate;
  const std::vector<Interface *> interfaces = aging_interfaces(system, gate);
  unsigned int kept = 0;
  double K = 0.0;
  for(size_t i=0; i<interfaces.size(); ++i)
  {
    const std::vector<Interface::AgingNode> & nodes = interfaces[i]->aging_nodes();
    kept += nodes.size();
    for(size_t k=0; k<nodes.size(); ++k) K = std::max(K, nodes[k].K);
  }
  Parallel::sum(kept);
  Parallel::max(K);
  if( kept == 0 )
  {
    MESSAGE<<"ERROR: AGING Type=Damage needs AGING Type=Stress before."<<std::endl; RECORD();
    return false;
  }
  AgingLaw law = given;
  if( (law.hot > 0 || law.hot_peak > 0) && system.mesh().mesh_dimension() != 2 )
  {
    MESSAGE<<"ERROR: AGING: HC.Rate and HC.Peak need a two-dimensional device: hot carriers are not calculated in this one."<<std::endl; RECORD();
    return false;
  }
  if( law.hot_peak > 0 )
  {
    if( K <= 0 )
    {
      MESSAGE<<"ERROR: AGING: HC.Peak without hot carriers: no current flowed under this stress."<<std::endl; RECORD();
      return false;
    }
    law.hot = law.hot_peak/std::pow(K, law.hot_power);
  }
  for(size_t i=0; i<interfaces.size(); ++i) interfaces[i]->aging_damage(law);
  scattering(system, interfaces);
  const std::vector<double> m = report(interfaces, file);
  MESSAGE<<"Aging: largest damage "<<m[2]<<" cm^-2 fixed charge, "<<m[3]<<" cm^-2 interface traps."<<std::endl; RECORD();
  return true;
}
