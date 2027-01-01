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
#include "boundary_info.h"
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


/// force of the quasi-Fermi level on the more numerous carrier along the interface, V/cm, as a vector. Not that of the
/// potential: the built-in field of a junction heats nothing
static VectorValue<Real> driving_force(const FVM_Node * node)
{
  const FVM_NodeData * d = node->node_data();
  const bool holes = d->p() > d->n();
  const double Q = holes ? d->qFp() : d->qFn();
  const std::vector< VectorValue<Real> > & g = node->gradient();
  const VectorValue<Real> & norm = node->norm();
  VectorValue<Real> grad;
  unsigned int k = 0;
  for(FVM_Node::fvm_neighbor_node_iterator nb=node->neighbor_node_begin(); nb!=node->neighbor_node_end(); ++nb, ++k)
  {
    const FVM_NodeData * dn = nb->first->node_data();
    grad += (g[k] - (g[k]*norm)*norm)*(((holes ? dn->qFp() : dn->qFn()) - Q)/e);
  }
  return grad*((holes ? 1.0 : -1.0)/(V/cm));
}


/**
 * Carriers gain and lose energy over a length: the field that heats them at x is the mean of the force behind them with the
 * weight exp(-distance/length)/length, the solution of the energy balance with a constant relaxation length. The force of
 * the place itself is that of one mesh node at the drain, and damage depends on it exponentially.
 *
 * The carriers follow the surface of the semiconductor, whatever insulators cover it: from the gate oxide to below the
 * spacer, and along the walls of a trench. \p nodes: {x, y, Fx, Fy} by id; \p next: the nodes an edge of the surface away.
 * @return the heating field by id
 */
static std::map<unsigned int, double> heating_field(const std::map<unsigned int, std::vector<double> > & nodes,
                                                    const std::map<unsigned int, std::set<unsigned int> > & next, const double length)
{
  // the lines of the surface, each from one end to the other; one without ends from any of its nodes, and twice round
  std::vector< std::vector<unsigned int> > lines;
  std::set<unsigned int> seen;
  for(int round=0; round<2; ++round)
    for(std::map<unsigned int, std::set<unsigned int> >::const_iterator it=next.begin(); it!=next.end(); ++it)
    {
      if( seen.count(it->first) || (round == 0 && it->second.size() == 2) ) continue;
      std::vector<unsigned int> line;
      unsigned int at = it->first;
      bool more = true;
      while( more )
      {
        line.push_back(at);
        seen.insert(at);
        more = false;
        const std::set<unsigned int> & near = next.find(at)->second;
        for(std::set<unsigned int>::const_iterator n=near.begin(); n!=near.end() && !more; ++n)
          if( !seen.count(*n) ) { at = *n; more = true; }
      }
      if( round == 1 && line.size() > 2 )
      {
        const size_t once = line.size();
        for(size_t i=0; i<once; ++i) line.push_back(line[i]);
      }
      lines.push_back(line);
    }

  std::map<unsigned int, double> F;
  for(size_t l=0; l<lines.size(); ++l)
    for(int way=0; way<2; ++way)        // carriers that move to the end, and to the beginning
    {
      std::vector<unsigned int> line = lines[l];
      if( way ) std::reverse(line.begin(), line.end());
      double G = 0.0;
      for(size_t k=0; k+1<line.size(); ++k)
      {
        const std::vector<double> & a = nodes.find(line[k])->second, & b = nodes.find(line[k+1])->second;
        const double tx = b[0]-a[0], ty = b[1]-a[1], d = std::sqrt(tx*tx + ty*ty);
        if( d <= 0 ) continue;
        const double w = length > 0 ? std::exp(-d/length) : 0.0;
        G = G*w + (1-w)*0.5*(std::max((a[2]*tx + a[3]*ty)/d, 0.0) + std::max((b[2]*tx + b[3]*ty)/d, 0.0));
        F[line[k+1]] = std::max(F[line[k+1]], G);
      }
    }
  return F;
}


/// the heating field at the surface of a semiconductor region, by the id of the node
static std::map<unsigned int, double> heating_field(SimulationSystem & system, const SemiconductorSimulationRegion * semi, const double length)
{
  std::vector<double> all;
  std::vector<unsigned int> edges;
  std::set<short int> surfaces;
  const BoundaryConditionCollector * bcs = system.get_bcs();
  for(unsigned int n=0; n<bcs->n_bcs(); ++n)
  {
    const Interface * bc = dynamic_cast<const Interface *>(bcs->get_bc(n));
    if( bc && bc->bc_regions().first == semi ) surfaces.insert(bc->boundary_id());
  }
  std::vector<unsigned int> elems;
  std::vector<unsigned short int> sides;
  std::vector<short int> ids;
  const MeshBase & mesh = system.mesh();
  mesh.boundary_info->build_active_side_list(elems, sides, ids);
  for(size_t i=0; i<elems.size(); ++i)
  {
    if( !surfaces.count(ids[i]) ) continue;
    AutoPtr<Elem> side = mesh.elem(elems[i])->build_side(sides[i], false);
    if( side->n_nodes() != 2 ) continue;
    edges.push_back(side->node(0));
    edges.push_back(side->node(1));
    for(unsigned int k=0; k<2; ++k)
    {
      const FVM_Node * node = semi->region_fvm_node(side->get_node(k));
      if( !node || !node->on_processor() ) continue;
      const VectorValue<Real> force = driving_force(node);
      const double row[] = {double(side->node(k)), (*side->get_node(k))(0), (*side->get_node(k))(1), force(0), force(1)};
      all.insert(all.end(), row, row + 5);
    }
  }
  Parallel::allgather(all);
  Parallel::allgather(edges);
  std::map<unsigned int, std::vector<double> > nodes;
  for(size_t i=0; i+5<=all.size(); i+=5) nodes[static_cast<unsigned int>(all[i])] = std::vector<double>(all.begin()+i+1, all.begin()+i+5);
  std::map<unsigned int, std::set<unsigned int> > next;
  for(size_t i=0; i+2<=edges.size(); i+=2)
    if( nodes.count(edges[i]) && nodes.count(edges[i+1]) )
    {
      next[edges[i]].insert(edges[i+1]);
      next[edges[i+1]].insert(edges[i]);
    }
  return heating_field(nodes, next, length);
}


/// interfaces with a gate on the other side of the insulator
static std::vector<Interface *> gated_interfaces(SimulationSystem & system)
{
  std::vector<Interface *> found;
  for(unsigned int n=0; n<system.get_bcs()->n_bcs(); ++n)
  {
    Interface * bc = dynamic_cast<Interface *>(system.get_bcs()->get_bc(n));
    if( bc && bc->has_gate() ) found.push_back(bc);
  }
  return found;
}


void Interface::aging_stress(const double I_per_width, const std::map<unsigned int, double> & heat)
{
  const SemiconductorSimulationRegion * semi = dynamic_cast<const SemiconductorSimulationRegion *>(bc_regions().first);
  std::map<const Node *, double> charge;       // without the damage
  for(size_t i=0; i<_aging.size(); ++i) charge[_aging[i].node] = _aging[i].charge;

  std::map<const Node *, const GateTarget *> target;
  for(size_t k=0; k<_gate_target.size(); ++k) target[_gate_target[k].node] = &_gate_target[k];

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
    const std::map<unsigned int, double>::const_iterator F = heat.find((*it)->id());
    a.F = F == heat.end() ? 0.0 : F->second;
    a.K = I_per_width;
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
    if( law.hot > 0 && a.K > 0 && a.F > 0 )
      a.Nit += std::min(law.hot_max, law.hot*std::pow(a.K/(A/cm)*std::exp(-law.hot_energy/(law.hot_lambda*a.F)), law.hot_power));

    FVM_Node * node = get_region_fvm_node(a.node, semi);
    node->node_data()->interface_charge() = a.charge + e*a.Nf/(cm*cm);
    semi->material()->mapping(a.node, node->node_data(), SolverSpecify::clock);
    for(unsigned int k=0; k<LEVELS; ++k) trap->set_density(_aging_levels[k], a.Nit/LEVELS/(cm*cm));
  }
  semi->advanced_model().Trap = true;
}


/// the new traps also scatter the carriers that pass them: every node of the semiconductor near the aged surface gets the
/// density of the nearest point of it, and the mobility model decides how deep that reaches (IALM: 3 nm)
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
      const double row[] = {(*a.node)(0), (*a.node)(1), (*a.node)(2), flat ? a.area : std::sqrt(a.area), a.Nit};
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


/// writes the nodes of all interfaces, and returns the largest field [V/cm], heating field [V/cm] and damage [cm^-2]
static std::vector<double> report(const std::vector<Interface *> & interfaces, const std::string & file)
{
  std::vector<double> largest(4, 0.0);
  std::ofstream out;
  if( !file.empty() && Genius::processor_id() == 0 )
  {
    out.open(file.c_str());
    out<<"# Title: Aging of the gate interface\n# Variables: \n";
    const char * name[] = {"Interface", "x [um]", "y [um]", "Length [um]", "Insulator [nm]", "E_ox [V/cm]", "n [cm-3]", "p [cm-3]",
                           "F_heat [V/cm]", "I/W [A/cm]", "dNf [cm-2]", "dNit [cm-2]"};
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
      const double row[] = {(*a.node)(0)/um, (*a.node)(1)/um, a.area/um, a.t/nm, a.E/(V/cm), a.n*cm*cm*cm, a.p*cm*cm*cm, a.F, a.K/(A/cm), a.Nf, a.Nit};
      v.insert(v.end(), row, row + 11);
      largest[0] = std::max(largest[0], std::fabs(row[4]));
      largest[1] = std::max(largest[1], a.F);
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


bool aging_stress(SimulationSystem & system, const std::string & electrode, const double length, const std::string & file)
{
  double I = 0.0;
  if( !electrode.empty() )
  {
    // a contact drawn as a region has a boundary with every region it touches
    BoundaryConditionCollector * bcs = system.get_bcs();
    std::vector<std::string> names = bcs->electrode_bc_by_contact(electrode);
    if( names.empty() && bcs->is_electrode(electrode) ) names.push_back(electrode);
    if( names.empty() )
    {
      MESSAGE<<"ERROR: AGING: electrode "<<electrode<<" is not in the device."<<std::endl; RECORD();
      return false;
    }
    for(size_t i=0; i<names.size(); ++i)
    {
      const BoundaryCondition * bc = bcs->get_bc(names[i]);
      I += bc->ext_circuit()->current()/bc->z_width();
    }
    I = std::fabs(I);
  }
  const std::vector<Interface *> interfaces = gated_interfaces(system);
  if( interfaces.empty() )
  {
    MESSAGE<<"ERROR: AGING: no gate within 30 nm of the semiconductor through a single insulator."<<std::endl; RECORD();
    return false;
  }
  std::map<const SimulationRegion *, std::map<unsigned int, double> > heat;
  for(size_t i=0; i<interfaces.size(); ++i)
  {
    const SimulationRegion * region = interfaces[i]->bc_regions().first;
    if( !heat.count(region) ) heat[region] = heating_field(system, dynamic_cast<const SemiconductorSimulationRegion *>(region), length);
    interfaces[i]->aging_stress(I, heat[region]);
  }
  const std::vector<double> m = report(interfaces, file);
  MESSAGE<<"Aging: stress kept. Largest oxide field "<<m[0]/1e6<<" MV/cm, largest heating field "<<m[1]/1e6<<" MV/cm";
  if( !electrode.empty() ) MESSAGE<<", "<<electrode<<" "<<I/(A/um)<<" A/um";
  MESSAGE<<"."<<std::endl; RECORD();
  return true;
}


bool aging_damage(SimulationSystem & system, const AgingLaw & law, const std::string & file)
{
  const std::vector<Interface *> interfaces = gated_interfaces(system);
  unsigned int kept = 0;
  for(size_t i=0; i<interfaces.size(); ++i) kept += interfaces[i]->aging_nodes().size();
  Parallel::sum(kept);
  if( kept == 0 )
  {
    MESSAGE<<"ERROR: AGING Type=Damage needs AGING Type=Stress before."<<std::endl; RECORD();
    return false;
  }
  for(size_t i=0; i<interfaces.size(); ++i) interfaces[i]->aging_damage(law);
  scattering(system, interfaces);
  const std::vector<double> m = report(interfaces, file);
  MESSAGE<<"Aging: largest damage "<<m[2]<<" cm^-2 fixed charge, "<<m[3]<<" cm^-2 interface traps."<<std::endl; RECORD();
  return true;
}
