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

/// levels of the new traps, evenly over the gap (0.1 eV apart in silicon) as those of Wafer Fab's dit: the upper half acceptors,
/// the lower half donors, so that they are neutral with the Fermi level at midgap
static const unsigned int LEVELS = 12;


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


/**
 * The field that heats the carriers, by node: carriers take up the energy of the field over the distance \p relax and lose it over
 * the same, so along their way s it follows  dG/ds = (F - G)/relax  (Slotboom et al. 1991; some 65 nm for electrons in silicon).
 * In a field that peaks over less than that they stay colder than the peak says.
 *
 * Solved by short characteristics: the carriers come down the slope of their quasi-Fermi level, so from each node one looks up this
 * slope to the opposite side of a triangle, and the nodes are visited from the top.
 *
 * The way of a carrier crosses the parts of several processors, and each holds the elements of its own part only. So all of them
 * get all triangles, by node number, and calculate the same.
 */
static std::map<unsigned int, double> heating_field(const SemiconductorSimulationRegion * semi, const bool holes, const double relax)
{
  std::map<unsigned int, double> level, X, Y;  // V, cm, cm: the carriers flow down
  for(SimulationRegion::const_processor_node_iterator it=semi->on_processor_nodes_begin(); it!=semi->on_processor_nodes_end(); ++it)
  {
    const FVM_NodeData * d = (*it)->node_data();
    const Node * node = (*it)->root_node();
    const double q = (holes ? -d->qFp() : d->qFn())/eV;
    if( !((holes ? d->p() : d->n()) > 0) || !std::isfinite(q) ) continue;
    level[node->id()] = q;
    X[node->id()] = (*node)(0)/cm;
    Y[node->id()] = (*node)(1)/cm;
  }
  Parallel::allgather(level);
  Parallel::allgather(X);
  Parallel::allgather(Y);

  std::vector<unsigned int> triangles;
  for(unsigned int i=0; i<semi->n_cell(); ++i)
  {
    const Elem * elem = semi->get_region_elem(i);
    if( !elem->on_processor() ) continue;
    for(unsigned int k=0; k+2<elem->n_vertices(); ++k)          // a quadrangle as two triangles
    {
      const unsigned int n[3] = {elem->get_node(0)->id(), elem->get_node(k+1)->id(), elem->get_node(k+2)->id()};
      if( level.count(n[0]) && level.count(n[1]) && level.count(n[2]) ) triangles.insert(triangles.end(), n, n + 3);
    }
  }
  Parallel::allgather(triangles);

  typedef std::pair<unsigned int, unsigned int> Side;
  std::map<unsigned int, std::vector<Side> > star;
  for(size_t i=0; i+3<=triangles.size(); i+=3)
    for(int j=0; j<3; ++j) star[triangles[i+j]].push_back(Side(triangles[i+(j+1)%3], triangles[i+(j+2)%3]));
  std::vector< std::pair<double, unsigned int> > order;
  std::map<unsigned int, double> G;
  for(std::map<unsigned int, std::vector<Side> >::iterator s=star.begin(); s!=star.end(); ++s)
  {
    std::sort(s->second.begin(), s->second.end());              // the same sums for any partition
    order.push_back(std::make_pair(-level[s->first], s->first));
    G[s->first] = 0.0;
  }
  std::sort(order.begin(), order.end());
  for(int sweep=0; sweep<20; ++sweep)           // the lower node of a side may come after the one that looks at it
  {
    double change = 0.0, largest = 0.0;
    for(size_t k=0; k<order.size(); ++k)
    {
      const unsigned int a = order[k].second;
      const double Qa = -order[k].first;
      const std::vector<Side> & sides = star[a];
      double sum = 0.0, steepest = 0.0, along = 0.0;
      int found = 0;
      for(size_t i=0; i<sides.size(); ++i)
      {
        const unsigned int end[2] = {sides[i].first, sides[i].second};
        double d[2][2], dQ[2];
        for(int j=0; j<2; ++j)
        {
          d[j][0] = X[end[j]] - X[a];
          d[j][1] = Y[end[j]] - Y[a];
          dQ[j] = level[end[j]] - Qa;
          const double length = std::sqrt(d[j][0]*d[j][0] + d[j][1]*d[j][1]);
          if( !(length > 0) ) continue;
          const double slope = dQ[j]/length, w = std::exp(-length/relax);
          if( slope > steepest ) { steepest = slope; along = w*G[end[j]] + (1 - w)*slope; }
        }
        const double det = d[0][0]*d[1][1] - d[0][1]*d[1][0];
        if( det == 0.0 ) continue;
        const double gx = (dQ[0]*d[1][1] - dQ[1]*d[0][1])/det, gy = (dQ[1]*d[0][0] - dQ[0]*d[1][0])/det, F = std::sqrt(gx*gx + gy*gy);
        if( !(F > 0) || !std::isfinite(F) ) continue;
        // the way up in parts of the two edges
        const double u = (gx*d[1][1] - gy*d[1][0])/det/F, v = (gy*d[0][0] - gx*d[0][1])/det/F;
        if( u < 0 || v < 0 || !(u + v > 0) || !std::isfinite(u) || !std::isfinite(v) ) continue;
        const double w = std::exp(-1/(u + v)/relax);
        sum += w*(u*G[end[0]] + v*G[end[1]])/(u + v) + (1 - w)*F;
        ++found;
      }
      const double next = found ? sum/found : along;        // none: the way up leaves the semiconductor, the carriers came along its surface
      change = std::max(change, std::fabs(next - G[a]));
      largest = std::max(largest, next);
      G[a] = next;
    }
    if( change <= 1e-6*largest ) break;
  }
  return G;
}


/// J exp(-energy/(lambda F)) of one carrier in an element, false: none. Without carriers at a node it has no quasi-Fermi level
static bool hot_source(const Elem * elem, const HotCarriers & hot, const bool holes, const double J, const std::map<unsigned int, double> & heating,
                       double row[4])
{
  std::vector<PetscScalar> Q;
  for(unsigned int n=0; n<elem->n_nodes(); ++n)
  {
    const FVM_NodeData * d = elem->get_fvm_node(n)->node_data();
    if( !((holes ? d->p() : d->n()) > 0) ) return false;
    Q.push_back((holes ? d->qFp() : d->qFn())/e);
  }
  double F = elem->gradient(Q).size()/(V/cm);
  if( hot.relax > 0 )
  {
    F = 0.0;
    for(unsigned int n=0; n<elem->n_nodes(); ++n)
    {
      const std::map<unsigned int, double>::const_iterator G = heating.find(elem->get_node(n)->id());
      if( G == heating.end() ) return false;
      F += G->second/elem->n_nodes();
    }
  }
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
  std::map<unsigned int, double> heating[2];
  if( hot.relax > 0 )
    for(int holes=0; holes<2; ++holes) heating[holes] = heating_field(semi, holes, hot.relax);
  std::vector<double> all;
  for(unsigned int i=0; i<semi->n_cell(); ++i)
  {
    const Elem * elem = semi->get_region_elem(i);
    if( !elem->on_processor() ) continue;
    const FVM_CellData * cell = semi->get_region_elem_data(i);
    double row[4];
    if( hot_source(elem, hot, false, cell->Jn().size(), heating[0], row) ) all.insert(all.end(), row, row + 4);
    if( hot_source(elem, hot, true,  cell->Jp().size(), heating[1], row) ) all.insert(all.end(), row, row + 4);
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
 * material. Without any gate those of every semiconductor but polysilicon.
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


/// interface area between the semiconductor node and one adjacent insulator region, without insulator/insulator sidewalls
static double interface_area(const SimulationSystem & system, const SimulationRegion * semi, const FVM_Node * surface, const FVM_Node * insulator)
{
  const SimulationRegion * ins = system.region(insulator->subdomain_id());
  const BoundaryConditionCollector * bcs = system.get_bcs();
  for(unsigned int n=0; n<bcs->n_bcs(); ++n)
  {
    const BoundaryCondition * bc = bcs->get_bc(n);
    if( bc->bc_type() == IF_Insulator_Semiconductor && bc->bc_regions().first == semi && bc->bc_regions().second == ins )
      return surface->boundary_face_area(bc->boundary_id());
  }
  return 0.0;
}


/**
 * Gauss' law for the part of the node's control volume in the insulators, as Poisson's equation has it: what comes in from their
 * nodes leaves through the surface of the semiconductor. So it holds for any stack of insulators, for a gate of any shape and
 * beside its edge; the voltage over the distance to the gate, as up to 2027-01-01, holds below a flat gate on one insulator.
 */
double Interface::_insulator_field(const Node * node) const
{
  const SimulationRegion * semi = bc_regions().first;
  const FVM_Node * surface = get_region_fvm_node(node, semi);
  double flux = 0.0, eps_area = 0.0;
  for(FVM_Node::fvm_ghost_node_iterator g=surface->ghost_node_begin(); g!=surface->ghost_node_end(); ++g)
  {
    const FVM_Node * insulator = g->first;       // two where a spacer of another material begins
    if( !insulator || system().region(insulator->subdomain_id())->type() != InsulatorRegion ) continue;
    const double eps = insulator->node_data()->eps(), V0 = insulator->node_data()->psi();
    // normal field E_n is continuous across a vertical insulator/spacer boundary, while D_n = eps E_n jumps;
    // use boundary_face_area() so vertical insulator/insulator sidewalls at a triple point are excluded
    eps_area += eps*interface_area(system(), semi, surface, insulator);
    FVM_Node::fvm_neighbor_node_iterator nb = insulator->neighbor_node_begin();
    for(; nb!=insulator->neighbor_node_end(); ++nb)
      flux += eps*insulator->cv_surface_area(nb->first)*(nb->first->node_data()->psi() - V0)/insulator->distance(nb->first);
  }
  return eps_area > 0 ? flux/eps_area : 0.0;
}


void Interface::aging_stress(const std::vector<HotSource> & sources, const double reach)
{
  const SemiconductorSimulationRegion * semi = dynamic_cast<const SemiconductorSimulationRegion *>(bc_regions().first);
  std::map<const Node *, double> charge;       // without the damage
  for(size_t i=0; i<_aging.size(); ++i) charge[_aging[i].node] = _aging[i].charge;

  _aging.clear();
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
      if( g->first && system().region(g->first->subdomain_id())->type() == InsulatorRegion )
        a.area += interface_area(system(), semi, node, g->first);
    const std::map<const Node *, GateAbove>::const_iterator gate = _gate_above.find(*it);
    a.t = gate == _gate_above.end() ? 0.0 : gate->second.t;
    a.below = gate != _gate_above.end() && gate->second.below;
    a.E = _insulator_field(*it);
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
  if( _aging_levels.empty() && law.makes_traps() )
  {
    if( semi->on_local_nodes_begin() != semi->on_local_nodes_end() )
    {
      const FVM_Node * first = *semi->on_local_nodes_begin();
      semi->material()->mapping(first->root_node(), first->node_data(), SolverSpecify::clock);
    }
    const double gap = semi->material()->band->Eg(semi->T_external());
    for(unsigned int i=0; i<LEVELS; ++i)
    {
      const double E = -0.5*gap + (i + 0.5)*gap/LEVELS;
      _aging_levels.push_back(trap->add_level(PMIS_Trap::Interface, E > 0 ? PMIS_Trap::Acceptor : PMIS_Trap::Donor, E, 1e-15*cm*cm, 1e-15*cm*cm));
    }
  }
  for(size_t i=0; i<_aging.size(); ++i)
  {
    AgingNode & a = _aging[i];
    a.Nf = a.Nit = 0.0;
    const double E = (law.positive_bias ? a.E : -a.E)/(1e6*V/cm);
    if( E > 0 && a.t > 0 )
    {
      a.Nf  = law.Nf*std::pow(E, law.Nf_power);
      a.Nit = law.Nit*std::pow(E, law.Nit_power)*std::pow(nm/a.t, law.Nit_tox);
    }
    if( law.hot > 0 && a.K > 0 ) a.Nit += std::min(law.hot_max, law.hot*std::pow(a.K, law.hot_power));

    FVM_Node * node = get_region_fvm_node(a.node, semi);
    node->node_data()->interface_charge() = a.charge + (law.positive_bias ? -e : e)*a.Nf/(cm*cm);
    FVM_NodeData * d = node->node_data();
    semi->material()->mapping(a.node, d, SolverSpecify::clock);
    const PetscScalar nie = semi->material()->band->nie(d->p(), d->n(), d->T());
    for(unsigned int k=0; k<_aging_levels.size(); ++k)
    {
      trap->set_density(_aging_levels[k], a.Nit/LEVELS/(cm*cm));
      trap->settle(_aging_levels[k], d->p(), d->n(), nie, d->T());
    }
  }
  // without traps the model stays as the deck has it
  if( law.makes_traps() ) semi->advanced_model().Trap = true;
}


/// the damage also scatters the carriers that pass it: every node of the semiconductor near the aged surface gets the density of
/// the nearest point of it, and the mobility model decides how deep that reaches (IALM: 3 nm). Fixed charge counts as the traps
/// that hold as much charge
static void scattering(SimulationSystem & system, const std::vector<Interface *> & interfaces)
{
  const double reach = 60*nm;              // twenty times as deep as that: nothing is left of it there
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


/// writes the nodes of all interfaces, and returns the largest field below a gate [V/cm], hot-carrier current [A/cm] and damage [cm^-2]
static std::vector<double> report(const std::vector<Interface *> & interfaces, const std::string & file, const bool flat)
{
  std::vector<double> largest(4, 0.0);
  std::ofstream out;
  if( !file.empty() && Genius::processor_id() == 0 )
  {
    out.open(file.c_str());
    out<<"# Title: Aging of the gate interface\n# Variables: \n";
    const char * name[] = {"Interface", "x [um]", "y [um]", flat ? "Length [um]" : "Area [um^2]", "Insulator [nm]", "E_ox [V/cm]", "n [cm-3]", "p [cm-3]",
                           "F_hot [V/cm]", "I_hot [A/cm]", "dNf [cm-2]", "dNit [cm-2]", "Below gate", "z [um]"};
    for(int i=0; i<(flat ? 13 : 14); ++i) out<<"#\t"<<i+1<<"\t"<<name[i]<<"\n";
    out<<"\n"<<std::scientific<<std::setprecision(8);
  }
  for(size_t k=0; k<interfaces.size(); ++k)
  {
    std::vector<double> v;
    const std::vector<Interface::AgingNode> & nodes = interfaces[k]->aging_nodes();
    for(size_t i=0; i<nodes.size(); ++i)
    {
      const Interface::AgingNode & a = nodes[i];
      const double row[] = {(*a.node)(0)/um, (*a.node)(1)/um, flat ? a.area/um : a.area/um/um, a.t/nm, a.E/(V/cm), a.n*cm*cm*cm, a.p*cm*cm*cm,
                            a.F, a.K, a.Nf, a.Nit, a.below ? 1.0 : 0.0, (*a.node)(2)/um};
      v.insert(v.end(), row, row + 13);
      if( a.below ) largest[0] = std::max(largest[0], std::fabs(row[4]));
      largest[1] = std::max(largest[1], a.K);
      largest[2] = std::max(largest[2], a.Nf);
      largest[3] = std::max(largest[3], a.Nit);
    }
    Parallel::allgather(v);
    std::vector< std::vector<double> > rows;
    for(size_t i=0; i+13<=v.size(); i+=13) rows.push_back(std::vector<double>(v.begin()+i, v.begin()+i+13));
    std::sort(rows.begin(), rows.end());
    if( out.is_open() )
      for(size_t i=0; i<rows.size(); ++i)
      {
        out<<k;
        for(int j=0; j<(flat ? 12 : 13); ++j) out<<"\t"<<rows[i][j];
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
    MESSAGE<<"Warning: AGING: no gate within "<<(flat ? "2 um" : "30 nm")<<" of the semiconductor: only hot carriers make damage."<<std::endl; RECORD();
  }
  if( !flat )
  {
    MESSAGE<<"Warning: AGING: hot carriers are calculated in two-dimensional devices only, here there are none."<<std::endl; RECORD();
  }
  std::map<const SimulationRegion *, std::vector<HotSource> > sources;
  for(size_t i=0; i<interfaces.size(); ++i)
  {
    const SimulationRegion * region = interfaces[i]->bc_regions().first;
    if( !sources.count(region) ) sources[region] = hot_sources(system, dynamic_cast<const SemiconductorSimulationRegion *>(region), hot);
    interfaces[i]->aging_stress(sources[region], hot.reach);
  }
  const std::vector<double> m = report(interfaces, file, system.mesh().mesh_dimension() == 2);
  MESSAGE<<"Aging: stress kept. Largest oxide field below a gate "<<m[0]/1e6<<" MV/cm, largest hot-carrier current "<<m[1]<<" A/cm."<<std::endl; RECORD();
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
  const std::vector<double> m = report(interfaces, file, system.mesh().mesh_dimension() == 2);
  MESSAGE<<"Aging: largest damage "<<m[2]<<" cm^-2 fixed charge, "<<m[3]<<" cm^-2 interface traps."<<std::endl; RECORD();
  return true;
}
