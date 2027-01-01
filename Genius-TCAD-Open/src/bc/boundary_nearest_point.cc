/********************************************************************************/
/*     888888    888888888   88     888  88888   888      888    88888888       */
/*   8       8   8           8 8     8     8      8        8    8               */
/*  8            8           8  8    8     8      8        8    8               */
/*  8            888888888   8   8   8     8      8        8     8888888        */
/*  8      8888  8           8    8  8     8      8        8            8       */
/*   8       8   8           8     8 8     8      8        8            8       */
/*     888888    888888888  888     88   88888     88888888     88888888        */
/*                                                                              */
/*       A Three-Dimensional General Purpose Semiconductor Simulator.           */
/*                                                                              */
/*                                                                              */
/*  Copyright (C) 2007-2008                                                     */
/*  Cogenda Pte Ltd                                                             */
/*                                                                              */
/*  Please contact Cogenda Pte Ltd for license information                      */
/*                                                                              */
/*  Author: Gong Ding   gdiso@ustc.edu                                          */
/*                                                                              */
/********************************************************************************/
#include "mesh_base.h"
#include "mesh_tools.h"
#include "boundary_info.h"
#include "simulation_system.h"
#include <algorithm>

#include "simulation_region.h"
#include "boundary_condition_is.h"
#include "boundary_condition_collector.h"
#include "boundary_info.h"
#include "mesh_base.h"
#include "parallel.h"


using PhysicalUnit::nm;

namespace
{
  /// thickest insulator with a gate current
  double tunneling_reach() { return 30*nm; }

  /// a side of the gate that faces the insulator
  struct GateFace
  {
    const Elem * elem;                   // which holds the side; its node pointers are those of the region
    BoundaryCondition * bc;
    SimulationRegion * region;           // where the potential of the gate is solved
    bool covered;                        // by an insulator of another material than that of the interface
    bool shield;                         // no gate but another semiconductor (the film above a buried oxide): it hides the gates behind it
    unsigned int gate;                   // number of the conductor; of the boundary for a gate drawn as a line
    std::vector<const Node *> nodes;
    Point low, high;
    bool operator<(const GateFace & f) const { return low(0) < f.low(0); }
  };

  /// nearest point of a side as weights of its nodes; returns the distance. way: from p to this point
  double nearest(const GateFace & f, const Elem * side, const Point & p, std::vector<double> & w, Point & way)
  {
    w.assign(f.nodes.size(), 0.0);
    if( f.nodes.size() == 2 )
    {
      const Point a = *f.nodes[0], d = *f.nodes[1] - a;
      const double s = std::min(std::max(((p - a)*d)/(d*d), 0.0), 1.0);
      w[0] = 1 - s;
      w[1] = s;
      way = a + d*s - p;
      return way.size();
    }
    Real dist;
    const Point q = side->nearest_point(p, &dist);
    double sum = 0;
    for(size_t i=0; i<w.size(); ++i)
    {
      std::vector<PetscScalar> unit(w.size(), 0.0);
      unit[i] = 1.0;
      w[i] = std::max(side->interpolation(unit, q), 0.0);
      sum += w[i];
    }
    for(size_t i=0; i<w.size(); ++i) w[i] /= sum;
    way = q - p;
    return dist;
  }

  double box_distance(const GateFace & f, const Point & p)
  {
    double d = 0;
    for(unsigned int i=0; i<3; ++i) { const double x = std::max(std::max(f.low(i) - p(i), p(i) - f.high(i)), 0.0); d += x*x; }
    return std::sqrt(d);
  }
}


/*---------------------------------------------------------------------
 * the gate opposite to each node of this interface: the nearest side of an ideal gate (a conductor or a line of the
 * mesh), of polysilicon, of a resistive metal or of a floating gate. A conductor that touches the semiconductor is a contact of it
 * and not a gate (2026-12-31).
 * Within 30 nm, through this insulator alone, it takes part in the gate current. A gate behind a second insulator (high-k) still
 * has paths through this one, around its edge: those carry nothing, for what flows through the stack is not modelled, and the
 * rest alone would pass for the current of the gate. A gate is such a one if a node straight below it reaches it through the second
 * insulator first; nodes beside the edge reach its corner through both, for example next to a nitride spacer, and decide nothing.
 * A gate behind another semiconductor is none for this interface.
 * The distance through any insulators, up to 2 um in flat devices, is for ageing and breakdown (aging.cc) (2027-01-01)
 */
void InsulatorSemiconductorInterfaceBC::_find_nearest_points_in_gate_region()
{
  SimulationSystem & system = this->system();
  const MeshBase & mesh = system.mesh();
  const double far = mesh.mesh_dimension() == 2 ? 2000*nm : tunneling_reach();
  BoundaryConditionCollector * bcs = system.get_bcs();

  SimulationRegion * semiconductor_region = bc_regions().first;
  SimulationRegion * insulator_region = bc_regions().second;
  assert(semiconductor_region->type() == SemiconductorRegion);

  _gate_target.clear();
  _gate_above.clear();
  _gate_regions.clear();

  // regions in contact with the semiconductor
  std::set<const SimulationRegion *> touching;
  touching.insert(semiconductor_region);
  for(unsigned int n=0; n<bcs->n_bcs(); ++n)
  {
    const std::pair<SimulationRegion *, SimulationRegion *> & r = bcs->get_bc(n)->bc_regions();
    if( r.first == semiconductor_region && r.second ) touching.insert(r.second);
    if( r.second == semiconductor_region && r.first ) touching.insert(r.first);
  }
  touching.erase(insulator_region);

  // the box of this interface; a processor without nodes of it has nothing to do
  Point low(1e30, 1e30, 1e30), high(-1e30, -1e30, -1e30);
  std::vector<const Node *> channel;
  for(size_t n=0; n<this->nodes().size(); ++n)
  {
    const Node * node = this->nodes()[n];
    if( !node->on_processor() ) continue;
    channel.push_back(node);
    for(unsigned int i=0; i<3; ++i) { low(i) = std::min(low(i), (*node)(i)); high(i) = std::max(high(i), (*node)(i)); }
  }

  std::vector<GateFace> faces;
  std::map<const Node *, Point> normal;         // of this interface, out of the semiconductor: the sum of its sides at the node
  if( !channel.empty() )
  {
    std::vector<unsigned int>       elems;
    std::vector<unsigned short int> sides;
    std::vector<short int>          bds;
    mesh.boundary_info->build_active_side_list (elems, sides, bds);
    for(size_t k=0; k<elems.size(); ++k)
    {
      BoundaryCondition * bc = bcs->get_bc_by_bd_id(bds[k]);
      if( bc == this )
      {
        const Elem * elem = mesh.elem(elems[k]);
        const Point out = elem->outside_unit_normal(sides[k])*(system.region(elem->subdomain_id()) == semiconductor_region ? 1.0 : -1.0);
        AutoPtr<Elem> side = elem->build_side(sides[k], false);
        for(unsigned int n=0; n<side->n_nodes(); ++n) normal[side->get_node(n)] += out;
      }
      if( bc == NULL || bc == this ) continue;
      const BCType type = bc->bc_type();
      if( type != GateContact && type != ChargedContact && type != IF_Insulator_Metal && type != IF_Insulator_Semiconductor ) continue;

      // conductor and insulator at the side; a gate drawn as a line has no conductor
      SimulationRegion * conductor = NULL, * insulator = NULL;
      const std::pair<SimulationRegion *, SimulationRegion *> & r = bc->bc_regions();
      SimulationRegion * both[2] = {r.first, r.second};
      for(int i=0; i<2; ++i)
      {
        if( !both[i] ) continue;
        if( both[i]->type() == InsulatorRegion ) insulator = both[i];
        else if( both[i]->type() == MetalRegion || both[i]->type() == ElectrodeRegion || both[i]->type() == SemiconductorRegion ) conductor = both[i];
      }
      if( insulator == NULL ) continue;
      if( conductor && touching.count(conductor) ) continue;
      bool shield = false;
      if( type == IF_Insulator_Semiconductor )
      {
        // two semiconductors: once, from the channel. The gate is the polysilicon of the two, else that of the higher number
        const bool gate = conductor->material() == "PolySi", self = semiconductor_region->material() == "PolySi";
        shield = (self && !gate) || (self == gate && semiconductor_region->subdomain_id() > conductor->subdomain_id());
      }

      GateFace f;
      f.elem = mesh.elem(elems[k]);
      f.bc = bc;
      f.covered = insulator->material() != insulator_region->material();
      f.shield = shield;
      f.gate = conductor ? conductor->subdomain_id() : system.n_regions() + bcs->get_bc_index_by_bd_id(bds[k]);
      f.region = (type == GateContact || type == ChargedContact) ? system.region(f.elem->subdomain_id()) : conductor;
      AutoPtr<Elem> side = f.elem->build_side(sides[k], false);
      f.low = Point(1e30, 1e30, 1e30);
      f.high = Point(-1e30, -1e30, -1e30);
      for(unsigned int n=0; n<side->n_nodes(); ++n)
      {
        f.nodes.push_back(side->get_node(n));
        for(unsigned int i=0; i<3; ++i) { f.low(i) = std::min(f.low(i), side->point(n)(i)); f.high(i) = std::max(f.high(i), side->point(n)(i)); }
      }
      bool near = true;
      for(unsigned int i=0; i<3; ++i) near = near && f.low(i) - far <= high(i) && f.high(i) + far >= low(i);
      if( near ) faces.push_back(f);
    }
  }
  std::sort(faces.begin(), faces.end());
  double width = 0;       // of the widest side
  for(size_t k=0; k<faces.size(); ++k) width = std::max(width, faces[k].high(0) - faces[k].low(0));

  std::set<const Elem *> used;
  std::set< std::pair<const Node *, SimulationRegion *> > gate_nodes;
  std::vector<double> w, best_w;
  std::vector<const Elem *> target_elem;
  std::vector<unsigned int> stacked(system.n_regions() + bcs->n_bcs(), 0);   // nodes straight below each gate, behind a second insulator
  std::vector<GateTarget> targets;
  std::vector< std::pair<unsigned int, bool> > gate_of;                       // of each target: its gate, and if that stands straight above
  for(size_t n=0; n<channel.size() && !faces.empty(); ++n)
  {
    const Point p = *channel[n];
    GateFace key;
    key.low(0) = p(0) - far - width;
    const GateFace * best = NULL, * best_covered = NULL;
    double t = far, other = far, shield = far;
    Point way, best_way, other_way;
    for(std::vector<GateFace>::const_iterator f=std::lower_bound(faces.begin(), faces.end(), key); f!=faces.end() && f->low(0) <= p(0) + std::max(t, other); ++f)
    {
      if( box_distance(*f, p) >= (f->shield ? shield : f->covered ? other : t) ) continue;
      AutoPtr<Elem> side(NULL);
      if( f->nodes.size() != 2 )
      {
        side = Elem::build(f->nodes.size() == 3 ? TRI3 : QUAD4);
        for(size_t i=0; i<f->nodes.size(); ++i) side->set_node(i) = const_cast<Node *>(f->nodes[i]);
      }
      const double d = nearest(*f, side.get(), p, w, way);
      if( f->shield ) shield = std::min(shield, d);
      else if( f->covered ) { if( d < other ) { other = d; best_covered = &*f; other_way = way; } }
      else if( d < t*(1 - 1e-9) ) { t = d; best = &*f; best_w = w; best_way = way; }
    }
    if( std::min(t, other) < 1e-3*nm || shield < std::min(t, other) || !(best || best_covered) ) continue;

    // straight above: within 15 degrees of the normal, for the surface and the gate need not be parallel (bird's beak)
    const Point & norm = normal[channel[n]];
    const bool behind = best_covered && other < t*(1 - 1e-6);              // the second insulator is in the way
    const Point & nearest_way = behind ? other_way : best_way;
    GateAbove above;
    above.t = std::min(t, other);
    above.below = nearest_way*norm > 0.966*above.t*norm.size();
    _gate_above[channel[n]] = above;
    if( behind && above.below && other <= tunneling_reach() ) ++stacked[best_covered->gate];
    if( behind || best == NULL || t > tunneling_reach() ) continue;

    GateTarget target;
    target.node = channel[n];
    target.region = best->region;
    target.bc = best->bc;
    target.t = t;
    for(size_t i=0; i<best->nodes.size(); ++i)
    {
      GateTarget::GatePoint point = {best->nodes[i], best_w[i], NULL};
      BoundaryCondition * own = bcs->get_bc_by_bd_id(mesh.boundary_info->boundary_id(best->nodes[i]));
      if( own && own->is_electrode() ) point.electrode = own;
      target.points.push_back(point);
    }
    targets.push_back(target);
    gate_of.push_back(std::make_pair(best->gate, above.below));
    target_elem.push_back(best->elem);
  }

  Parallel::sum(stacked);
  for(size_t k=0; k<targets.size(); ++k)
  {
    if( stacked[gate_of[k].first] > 0 && !gate_of[k].second ) continue;     // a path around the edge of a high-k gate
    const GateTarget & target = targets[k];
    _gate_target.push_back(target);
    _gate_regions.insert(target.region);
    for(size_t i=0; i<target.points.size(); ++i) gate_nodes.insert(std::make_pair(target.points[i].node, target.region));
    used.insert(target_elem[k]);
  }
  _stacked_total = 0;
  for(size_t g=0; g<stacked.size(); ++g) _stacked_total += stacked[g];
  _gate_target_total = _gate_target.size();
  _gate_above_total = _gate_above.size();
  Parallel::sum(_gate_target_total);
  Parallel::sum(_gate_above_total);

  // the gate may belong to another processor: keep a copy of its elements and nodes here
  std::set< std::pair<Node *, unsigned int> > copies;
  for(std::set<const Elem *>::const_iterator it=used.begin(); it!=used.end(); ++it)
  {
    Elem * elem = const_cast<Elem *>(*it);
    if( elem->on_local() ) continue;
    for(unsigned int i=0; i<elem->n_nodes(); ++i) copies.insert(std::make_pair(elem->get_node(i), elem->subdomain_id()));
    elem->on_local() = true;
  }
  for(std::set< std::pair<const Node *, SimulationRegion *> >::const_iterator it=gate_nodes.begin(); it!=gate_nodes.end(); ++it)
    copies.insert(std::make_pair(const_cast<Node *>(it->first), it->second->subdomain_id()));

  std::set<unsigned int> modified_regions;
  for(std::set< std::pair<Node *, unsigned int> >::const_iterator it=copies.begin(); it!=copies.end(); ++it)
  {
    Node * node = it->first;
    node->on_local() = true;

    SimulationRegion * region = system.region(it->second);
    if( region->region_fvm_node(node) ) continue;
    FVM_Node * fvm_node = new FVM_Node( node );
    fvm_node->set_subdomain_id(region->subdomain_id());
    region->insert_fvm_node(fvm_node);
    // mark regions need to be updated
    modified_regions.insert(region->subdomain_id());
  }

  Parallel::allgather(modified_regions);

  // rebuild region fvm node array
  std::set<unsigned int>::iterator region_it = modified_regions.begin();
  for( ; region_it != modified_regions.end(); ++region_it)
  {
    SimulationRegion * region = system.region(*region_it);
    region->rebuild_region_fvm_node_list();
    region->sync_fvm_node_volume();
  }
}
