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

#include <cstdlib>
#include <map>
#include <set>
#include <string>

#include "simulation_system.h"
// Current through the gate insulator: direct tunneling (which contains Fowler-Nordheim), the Fowler-Nordheim formula
// alone, and hot carriers of the channel. One description of the current, _gate_flow(), serves the residual, the
// Jacobian, the small-signal matrix and the currents that are reported (2026-12-31).

#include <cstdlib>
#include <map>
#include <set>
#include <string>

#include "solver_specify.h"
#include "semiconductor_region.h"
#include "insulator_region.h"
#include "boundary_condition_is.h"
#include "boundary_condition_collector.h"
#include "mathfunc.h"
#include "oxide_tunneling.h"
#include "petsc_utils.h"
#include "parallel.h"

using PhysicalUnit::kb;
using PhysicalUnit::e;
using PhysicalUnit::V;
using PhysicalUnit::cm;
using PhysicalUnit::eV;

typedef InsulatorSemiconductorInterfaceBC::GateFlow GateFlow;


/*---------------------------------------------------------------------
 * GateFlow::Value: a number with its derivatives to the columns of the flow
 */
GateFlow::Value GateFlow::Value::operator+(const Value & b) const
{
  Value r(*this);
  r.v += b.v;
  if( r.d.size() < b.d.size() ) r.d.resize(b.d.size(), 0.0);
  for(size_t i=0; i<b.d.size(); ++i) r.d[i] += b.d[i];
  return r;
}

GateFlow::Value GateFlow::Value::operator*(const Value & b) const
{
  Value r(v*b.v);
  r.d.assign(std::max(d.size(), b.d.size()), 0.0);
  for(size_t i=0; i<d.size(); ++i)   r.d[i] += d[i]*b.v;
  for(size_t i=0; i<b.d.size(); ++i) r.d[i] += b.d[i]*v;
  return r;
}

GateFlow::Value GateFlow::Value::operator*(double a) const
{
  Value r(*this);
  r.v *= a;
  for(size_t i=0; i<r.d.size(); ++i) r.d[i] *= a;
  return r;
}


namespace
{
  /// position of a variable in the unknowns of a node, invalid_uint: not solved
  unsigned int variable_offset(const SimulationRegion * region, SolutionVariable var, GateFlow::Layout layout)
  {
    const bool semi = region->type() == SemiconductorRegion;
    switch(layout)
    {
      case GateFlow::DG   : return region->dg_variable_offset(var);
      case GateFlow::EBM3 : return region->ebm_variable_offset(var);
      default:
        if( var == POTENTIAL ) return 0;
        if( semi && var == ELECTRON ) return 1;
        if( semi && var == HOLE ) return 2;
        if( layout == GateFlow::DDML2 && var == TEMPERATURE ) return semi ? 3 : 1;
        return invalid_uint;
    }
  }

  /// the solution: the vector of the solver, or (x = NULL) the values stored at the nodes
  double solution(const FVM_Node * node, unsigned int offset, SolutionVariable var, const PetscScalar * x)
  {
    if( x ) return x[node->local_offset() + offset];
    const FVM_NodeData * d = node->node_data();
    switch(var)
    {
      case POTENTIAL   : return d->psi();
      case ELECTRON    : return d->n();
      case HOLE        : return d->p();
      case TEMPERATURE : return d->T();
      case E_TEMP      : return d->n()*d->Tn();       // the solver's unknown is n Tn
      case H_TEMP      : return d->p()*d->Tp();
      case EQC         : return d->Eqc();
      case EQV         : return d->Eqv();
      default: genius_error();
    }
    return 0.0;
  }

  /// the levels at one semiconductor node, as in the fluxes of the solvers
  struct NodeLevels
  {
    AutoDScalar V, n, p, T, Tn, Tp, Ec, Ev, Efn, Efp;
    bool quantum_n, quantum_p;      // Efn, Efp from the quantum band edge; Ec and Ev are the classical ones
  };

  /**
   * first level of the triangular well of the field F that pulls the carriers to the surface: 2.338 (hbar^2 F^2/(2 m))^(1/3)
   * above the band edge there. For the density-gradient solver: its own band edge at the last node is no such level, it goes
   * up as the density goes to zero at the oxide (the current was 1e4 times too low). mass: normal to (100), in m0
   */
  AutoDScalar confinement(const AutoDScalar & field, double mass)
  {
    const double F = field.getValue(), F0 = 1e4*V/cm;
    if( F <= 0.0 ) return 0.0*field;
    const double hb = PhysicalUnit::hbar, c = 2.338*std::pow(hb*hb/(2*mass*PhysicalUnit::me), 1.0/3.0);
    const double p = std::pow(F, 5.0/3.0), D = F*F + F0*F0;       // F^(2/3), without its infinite slope at zero
    return OxideTunneling::chain(c*p*F/D, c*(8.0/3*p*D - 2*p*F*F)/(D*D), field);
  }

  /// (Fermi level - band edge)/kT at the density u (in units of the density of states) as in the fluxes: ln(u/gamma_f(u)),
  /// without the limit of gamma_f at very high densities, which intermediate solutions reach
  AutoDScalar reduced_level(const AutoDScalar & u, bool fermi)
  {
    if( !fermi ) return log(u);
    if( u < 12.0 ) return log(u) - log(gamma_f(u));
    return sqrt(adtl::pow(0.75*std::sqrt(M_PI)*u, 4.0/3.0) - M_PI*M_PI/6.0);
  }

  /// number of unknowns levels() reads at a semiconductor node
  const SolutionVariable SEMI_VAR[] = {POTENTIAL, ELECTRON, HOLE, TEMPERATURE, E_TEMP, H_TEMP, EQC, EQV};
  unsigned int n_unknowns(const SimulationRegion * region, GateFlow::Layout layout)
  {
    if( region->type() != SemiconductorRegion ) return 1;
    unsigned int n = 0;
    for(int i=0; i<8; ++i)
      if( variable_offset(region, SEMI_VAR[i], layout) != invalid_uint ) n++;
    return n;
  }

  /// an unknown as a variable of the automatic differentiation; adds its column
  bool unknown(const SimulationRegion * region, const FVM_Node * node, SolutionVariable var, const PetscScalar * x,
               GateFlow::Layout layout, std::vector<GateFlow::Column> & cols, AutoDScalar & a)
  {
    const unsigned int offset = variable_offset(region, var, layout);
    if( offset == invalid_uint ) return false;
    a = solution(node, offset, var, x);
    a.setADValue(cols.size(), 1.0);
    cols.push_back(GateFlow::Column(region, node, var, offset));
    return true;
  }

  NodeLevels levels(const SemiconductorSimulationRegion * region, const FVM_Node * node, const PetscScalar * x,
                    GateFlow::Layout layout, std::vector<GateFlow::Column> & cols)
  {
    NodeLevels l;
    const FVM_NodeData * d = node->node_data();
    l.T = region->T_external();
    unknown(region, node, POTENTIAL, x, layout, cols, l.V);
    unknown(region, node, ELECTRON, x, layout, cols, l.n);
    unknown(region, node, HOLE, x, layout, cols, l.p);
    unknown(region, node, TEMPERATURE, x, layout, cols, l.T);
    l.Tn = l.T;
    l.Tp = l.T;
    AutoDScalar nTn, pTp;
    if( unknown(region, node, E_TEMP, x, layout, cols, nTn) ) l.Tn = nTn/l.n;
    if( unknown(region, node, H_TEMP, x, layout, cols, pTp) ) l.Tp = pTp/l.p;

    Material::MaterialSemiconductor * mt = region->material();
    mt->mapping(node->root_node(), d, SolverSpecify::clock);
    mt->set_ad_num(adtl::AutoDScalar::numdir);
    // with the shifts of strain and of the van Dort correction, which are constants of Newton's iteration
    l.Ec = -(e*l.V + d->affinity() - d->dEcStrain() + mt->band->EgNarrowToEc(l.p, l.n, l.T));
    l.Ev = -(e*l.V + d->affinity() - d->dEvStrain() - mt->band->EgNarrowToEv(l.p, l.n, l.T) + mt->band->Eg(l.T));
    AutoDScalar Ec = l.Ec, Ev = l.Ev;
    l.quantum_n = unknown(region, node, EQC, x, layout, cols, Ec);
    l.quantum_p = unknown(region, node, EQV, x, layout, cols, Ev);

    // the statistics of the fluxes, so that the levels are flat in equilibrium
    const AutoDScalar un = fabs(l.n)/d->Nc() + 1e-200, up = fabs(l.p)/d->Nv() + 1e-200;
    const bool fermi = region->get_advanced_model()->Fermi;
    l.Efn = Ec + kb*l.T*reduced_level(un, fermi);
    l.Efp = Ev - kb*l.T*reduced_level(up, fermi);
    return l;
  }

  /// the hot carrier current per carrier: escape over the barrier times passage through the insulator
  double lucky(const SemiconductorSimulationRegion * region, const FVM_NodeData * d, const PMII_BandStructure * band,
               double affinity_ins, double t, double Eins, double Eeff, bool holes)
  {
    const double Eg = d->Eg(), chi = d->affinity();
    // the lowering of the barrier by the field is a fit for thick oxide at a few MV/cm; at 10 MV/cm, 3 V on 2 nm, it left
    // no barrier at all: a current without hot carriers, then NaN
    const double least = 1.0*eV;
    if( holes )
      return band->HCI_Probability_Insulator_p(t, Eins)
             *region->material()->band->HCI_Integral_Fiegna_p(std::max(double(band->HCI_Barrier_p(chi, Eg, affinity_ins, t, Eins)), least), Eeff);
    return band->HCI_Probability_Insulator_n(t, Eins)
           *region->material()->band->HCI_Integral_Fiegna_n(std::max(double(band->HCI_Barrier_n(chi, Eg, affinity_ins, t, Eins)), least), Eeff);
  }
}


/*---------------------------------------------------------------------
 * which mechanisms are on: the MODEL card of the channel or of the polysilicon gate asks for them
 */
bool InsulatorSemiconductorInterfaceBC::_gate_current_on(AdvancedModel & model) const
{
  model = bc_regions().first->advanced_model();
  for(std::set<const SimulationRegion *>::const_iterator it=_gate_regions.begin(); it!=_gate_regions.end(); ++it)
  {
    if( (*it)->type() != SemiconductorRegion ) continue;
    const AdvancedModel & m = (*it)->advanced_model();
    model.HotCarrierInjection       = model.HotCarrierInjection || m.HotCarrierInjection;
    model.DIRTunneling              = model.DIRTunneling || m.DIRTunneling;
    model.FNTunneling               = model.FNTunneling || m.FNTunneling;
    model.TunnelingSelfConsistently = model.TunnelingSelfConsistently || m.TunnelingSelfConsistently;
  }
  // no carrier is hot in equilibrium, but on the way there Newton's iterates have quasi-Fermi gradients: they made the term
  // flip between two states (like the other generation terms, it is off in this solve)
  if( SolverSpecify::Type == SolverSpecify::EQUILIBRIUM ) model.HotCarrierInjection = false;
  return model.HotCarrierInjection || model.DIRTunneling || model.FNTunneling;
}


/*---------------------------------------------------------------------
 * the current between one node of the channel (side 1) and the gate opposite to it (side 2): what the equations of
 * both sides gain, and the current of the electrodes. x = NULL: from the values stored at the nodes.
 */
void InsulatorSemiconductorInterfaceBC::_gate_flow(const GateTarget & target, const AdvancedModel & model, const PetscScalar * x,
    GateFlow::Layout layout, bool derivative, GateFlow & flow) const
{
  const SemiconductorSimulationRegion * semi = dynamic_cast<const SemiconductorSimulationRegion *>(bc_regions().first);
  const InsulatorSimulationRegion * insulator = dynamic_cast<const InsulatorSimulationRegion *>(bc_regions().second);
  const FVM_Node * node = get_region_fvm_node(target.node, semi);
  const FVM_Node * insulator_node = get_region_fvm_node(target.node, insulator);
  const PMII_BandStructure * band = insulator->material()->band;

  flow = GateFlow();
  const bool gate_semi = target.region->type() == SemiconductorRegion;
  const unsigned int n = n_unknowns(semi, layout) + target.points.size()*n_unknowns(target.region, layout);
  genius_assert( n <= ADTL_NUMBER_DIRECTIONS );
  // without directions the same code gives the values alone
  adtl::AutoDScalar::numdir = derivative ? n : 0;

  // ---- both sides ----
  const double chi = insulator_node->node_data()->affinity();
  const NodeLevels l = levels(semi, node, x, layout, flow.cols);
  OxideTunneling::Side<AutoDScalar> s1 = {l.Ec, l.Ev, l.Efn, l.Efp, AutoDScalar(-e*l.V - chi), false};
  OxideTunneling::Side<AutoDScalar> s2 = {0.0, 0.0, 0.0, 0.0, 0.0, !gate_semi};
  AutoDScalar V2 = 0.0;
  std::vector<NodeLevels> lg;
  for(size_t i=0; i<target.points.size(); ++i)
  {
    const double w = target.points[i].weight;
    const FVM_Node * gate_node = target.region->region_fvm_node(target.points[i].node);
    if( gate_semi )
    {
      lg.push_back(levels(dynamic_cast<const SemiconductorSimulationRegion *>(target.region), gate_node, x, layout, flow.cols));
      const NodeLevels & g = lg.back();
      V2 += w*g.V; s2.Ec += w*g.Ec; s2.Ev += w*g.Ev; s2.Efn += w*g.Efn; s2.Efp += w*g.Efp;
    }
    else
    {
      AutoDScalar Vg;
      unknown(target.region, gate_node, POTENTIAL, x, layout, flow.cols, Vg);
      // the Fermi level of an ideal gate follows from the contact's work function, not from the affinity of the
      // material it is drawn with
      const double wf = target.bc->bc_type() == GateContact ? target.bc->scalar("workfunction") : gate_node->node_data()->affinity();
      V2 += w*Vg;
      s2.Efn += -w*(e*Vg + wf);
    }
  }
  if( !gate_semi ) { s2.Ec = s2.Efn; s2.Ev = s2.Efn; s2.Efp = s2.Efn; }
  s2.Eins = -e*V2 - chi;

  // ---- tunneling: electrons conduction band to conduction band, holes, and electrons between the bands, 1 to 2 ----
  AutoDScalar cc = 0.0, vv = 0.0, vc = 0.0, cv = 0.0;
  const AutoDScalar field = (V2 - l.V)/target.t;
  const double eps = insulator_node->node_data()->eps();
  const double mn = OxideTunneling::NORMAL_CB, mp = 0.29;
  const AutoDScalar F1 = eps/node->node_data()->eps()*field;
  if( l.quantum_n ) s1.Ec += confinement(F1, mn);
  if( l.quantum_p ) s1.Ev -= confinement(-F1, mp);
  for(size_t i=0; i<lg.size(); ++i)
  {
    const double w = target.points[i].weight, r = eps/target.region->region_fvm_node(target.points[i].node)->node_data()->eps();
    if( lg[i].quantum_n ) s2.Ec += w*confinement(-r*field, mn);
    if( lg[i].quantum_p ) s2.Ev -= w*confinement(r*field, mp);
  }
  if( model.DIRTunneling )
  {
    const AutoDScalar kT = kb*l.T;
    const OxideTunneling::Insulator ins = {insulator_node->node_data()->Eg(), band->TunnelingMass(l.T.getValue()), target.t,
                                           band->CBET_Alpha(), band->VBHT_Alpha(), band->VBET_Alpha()};
    if( ins.alpha_cb > 0 ) cc = OxideTunneling::same_band(s1, s2, kT, ins, false);
    if( ins.alpha_vb > 0 ) vv = OxideTunneling::same_band(s1, s2, kT, ins, true);
    if( ins.alpha_ve > 0 )
    {
      vc = OxideTunneling::valence_to_conduction(s1, s2, kT, ins);
      cv = -OxideTunneling::valence_to_conduction(s2, s1, kT, ins);
    }
  }
  else if( model.FNTunneling )       // contained in the direct tunneling
  {
    const double E = field.getValue(), a = std::fabs(E), h = 1e-5*std::max(a, 1e4*V/cm), sg = E < 0 ? -1.0 : 1.0;
    const double dJ = (band->J_FN_Tunneling(a + h, 1.0) - band->J_FN_Tunneling(std::max(a - h, 0.0), 1.0))/(h + std::min(a, h));
    cc = OxideTunneling::chain(sg*band->J_FN_Tunneling(a, 1.0), dJ, field);
  }
  flow.J_CBET = cc.getValue();
  flow.J_VBHT = vv.getValue();
  flow.J_VBET = (vc + cv).getValue();

  // the area of the interface alone
  double area = 0.0;
  for(FVM_Node::fvm_ghost_node_iterator it=node->ghost_node_begin(); it!=node->ghost_node_end(); ++it)
    if( it->first == insulator_node ) area += it->second.second;
  if( area <= 0.0 ) area = std::fabs(node->outside_boundary_surface_area());

  GateFlow::Value N1((-area)*(cc + cv)), P1(area*(vc - vv)), N2(area*(cc + vc)), P2(area*(vv - cv));
  const GateFlow::Value n1(l.n), p1(l.p), T1(1.5*kb*l.T), Tn1(1.5*kb*l.Tn), Tp1(1.5*kb*l.Tp), F(field);

  // ---- hot carriers of the channel ----
  if( model.HotCarrierInjection )
  {
    // the field that heats the carriers is the gradient of their quasi-Fermi level along the interface. The gradient
    // of the potential also holds the built-in field of the junctions, which heats nothing
    const std::vector< VectorValue<Real> > & g = node->gradient();
    const VectorValue<Real> & norm = node->norm();
    const GateFlow::Value Q1[2] = {GateFlow::Value(l.Efn), GateFlow::Value(l.Efp)};
    std::vector< VectorValue<Real> > gt;
    std::vector<GateFlow::Value> Q[2];
    std::vector<GateFlow::Column> cols;
    unsigned int k = 0;
    for(FVM_Node::fvm_neighbor_node_iterator nb=node->neighbor_node_begin(); nb!=node->neighbor_node_end(); ++nb, ++k)
    {
      cols.clear();
      adtl::AutoDScalar::numdir = derivative ? n_unknowns(semi, layout) : 0;
      const NodeLevels q = levels(semi, nb->first, x, layout, cols);
      gt.push_back(g[k] - (g[k]*norm)*norm);
      for(int c=0; c<2; ++c)
      {
        GateFlow::Value v(c ? q.Efp : q.Efn);
        if( derivative ) v.d.insert(v.d.begin(), flow.cols.size(), 0.0);
        Q[c].push_back(v);
      }
      if( derivative ) flow.cols.insert(flow.cols.end(), cols.begin(), cols.end());
    }
    for(int c=0; c<2; ++c)
    {
      VectorValue<Real> grad;
      for(size_t m=0; m<gt.size(); ++m) grad += gt[m]*((Q[c][m].v - Q1[c].v)/e);
      const double Eeff = grad.size(), E = F.v;
      const double j = lucky(semi, node->node_data(), band, chi, target.t, E, Eeff, c==1);
      if( !(j > 0.0) ) continue;
      GateFlow::Value J(j);
      if( derivative )
      {
        const double hE = 1e-5*std::max(std::fabs(E), 1e4*V/cm), hF = 1e-5*Eeff;
        const double dE = (lucky(semi, node->node_data(), band, chi, target.t, E+hE, Eeff, c==1)
                         - lucky(semi, node->node_data(), band, chi, target.t, E-hE, Eeff, c==1))/(2*hE);
        const double dF = (lucky(semi, node->node_data(), band, chi, target.t, E, Eeff+hF, c==1)
                         - lucky(semi, node->node_data(), band, chi, target.t, E, Eeff-hF, c==1))/(2*hF);
        J = J + (F + GateFlow::Value(-E))*dE;
        for(size_t m=0; m<gt.size(); ++m)
          J = J + (Q[c][m] + Q1[c]*(-1.0) + GateFlow::Value(Q1[c].v - Q[c][m].v))*(dF*(grad*gt[m])/(Eeff*e));
      }
      J = J*(c ? p1 : n1)*area;
      if( c ) { P1 = P1 + J*(-1.0); P2 = P2 + J; }
      else    { N1 = N1 + J*(-1.0); N2 = N2 + J; }
    }
  }

  // ---- rows ----
  // a carrier takes the energy of its own gas along and arrives with that of the lattice
  flow.add(semi, node, variable_offset(semi, ELECTRON, layout), N1);
  flow.add(semi, node, variable_offset(semi, HOLE, layout), P1);
  flow.add(semi, node, variable_offset(semi, E_TEMP, layout), N1*(N1.v < 0 ? Tn1 : T1));
  flow.add(semi, node, variable_offset(semi, H_TEMP, layout), P1*(P1.v < 0 ? Tp1 : T1));

  const GateFlow::Value I = (N2 + P2*(-1.0))*this->z_width();       // from the electrode into the device
  if( target.bc->bc_type() == GateContact || target.bc->bc_type() == ChargedContact )
  {
    flow.electrodes.push_back(std::make_pair(target.bc, I));
    return;
  }
  for(size_t i=0; i<target.points.size(); ++i)
  {
    const GateTarget::GatePoint & p = target.points[i];
    if( p.electrode )                 // its equations are those of a contact
    {
      flow.electrodes.push_back(std::make_pair(p.electrode, I*p.weight));
      continue;
    }
    const FVM_Node * gate_node = target.region->region_fvm_node(p.node);
    if( gate_semi )
    {
      adtl::AutoDScalar::numdir = derivative ? n : 0;
      const GateFlow::Value T2(1.5*kb*lg[i].T), Tn2(1.5*kb*lg[i].Tn), Tp2(1.5*kb*lg[i].Tp);
      flow.add(target.region, gate_node, variable_offset(target.region, ELECTRON, layout), N2*p.weight);
      flow.add(target.region, gate_node, variable_offset(target.region, HOLE, layout), P2*p.weight);
      flow.add(target.region, gate_node, variable_offset(target.region, E_TEMP, layout), N2*(N2.v < 0 ? Tn2 : T2)*p.weight);
      flow.add(target.region, gate_node, variable_offset(target.region, H_TEMP, layout), P2*(P2.v < 0 ? Tp2 : T2)*p.weight);
    }
    else
      flow.add(target.region, gate_node, variable_offset(target.region, POTENTIAL, layout), (P2 + N2*(-1.0))*p.weight);
  }
}


void GateFlow::add(const SimulationRegion * region, const FVM_Node * node, unsigned int offset, const Value & f)
{
  if( offset == invalid_uint ) return;
  Row row = {region, node, offset, f};
  rows.push_back(row);
}


/*---------------------------------------------------------------------
 * the reported gate current; without Tunneling.SelfConsistent the only place where it appears
 */
void InsulatorSemiconductorInterfaceBC::_gate_current(GateFlow::Layout layout)
{
  AdvancedModel model;
  if( !_gate_current_on(model) ) return;

  const InsulatorSimulationRegion * insulator = dynamic_cast<const InsulatorSimulationRegion *>(bc_regions().second);
  if( model.DIRTunneling && !_gate_warned && insulator->material()->band->CBET_Alpha() <= 0.0 && _gate_target_total > 0 )
  {
    MESSAGE<<"Warning: Dir.Tunneling: no tunneling data for the insulator of "<<label()<<", its current is zero."<<std::endl; RECORD();
    _gate_warned = true;
  }

  BoundaryConditionCollector * bcs = system().get_bcs();
  if( !_gate_warned && _gate_target_total == 0 )
  {
    // an interface below a spacer has no gate; a device without any deserves a word
    bool any = false;
    for(unsigned int n=0; n<bcs->n_bcs(); ++n)
    {
      InsulatorSemiconductorInterfaceBC * bc = dynamic_cast<InsulatorSemiconductorInterfaceBC *>(bcs->get_bc(n));
      if( bc ) any = any || bc->_gate_target_total > 0 || bc->_gate_warned;
    }
    if( !any )
    {
      MESSAGE<<"Warning: no gate current: no gate within 30 nm of the semiconductor through a single insulator."<<std::endl; RECORD();
    }
    _gate_warned = true;
  }

  I_to_BC_Prev = I_to_BC;
  I_to_BC.clear();

  std::vector<PetscScalar> I_electrode(bcs->n_bcs(), 0.0), J(4, 0.0);
  std::map<const BoundaryCondition *, unsigned int> index;
  for(unsigned int n=0; n<bcs->n_bcs(); ++n) index[bcs->get_bc(n)] = n;

  GateFlow flow;
  unsigned int lost = 0;
  for(size_t k=0; k<_gate_target.size(); ++k)
  {
    _gate_flow(_gate_target[k], model, NULL, layout, false, flow);
    for(size_t i=0; i<flow.electrodes.size(); ++i) I_electrode[index[flow.electrodes[i].first]] += flow.electrodes[i].second.v;
    if( !model.TunnelingSelfConsistently && _gate_target[k].bc->bc_type() != GateContact && _gate_target[k].bc->bc_type() != ChargedContact ) lost++;
    J[0] += flow.J_CBET; J[1] += flow.J_VBHT; J[2] += flow.J_VBET; J[3] += 1.0;
  }
  Parallel::sum(lost);
  if( lost )
  {
    MESSAGE<<"ERROR: the gate opposite to "<<label()<<" is solved as polysilicon or as a resistive metal: its tunneling and hot "
           <<"carrier current needs MODEL ... Tunneling.SelfConsistent=true."<<std::endl; RECORD();
    genius_error();
  }
  Parallel::sum(I_electrode);
  Parallel::sum(J);

  // positive: from the electrode into the device
  this->current() = 0.0;
  for(unsigned int n=0; n<bcs->n_bcs(); ++n)
  {
    BoundaryCondition * bc = bcs->get_bc(n);
    this->current() += I_electrode[n];
    if( bc->bc_type() == ChargedContact )
    {
      const PetscScalar Ic = -I_electrode[n];
      I_to_BC[bc->label()] = Ic;
      if( SolverSpecify::TimeDependent == true )
        bc->inter_connect_hub()->scalar("qf") += 0.5*(I_to_BC_Prev[bc->label()] + Ic)*SolverSpecify::dt;
      bc->current() += Ic;
    }
    else if( I_electrode[n] != 0.0 ) bc->ext_circuit()->add_current(I_electrode[n], model.TunnelingSelfConsistently);
  }

  scalar("J_CBET") = J[3] > 0 ? J[0]/J[3] : 0.0;
  scalar("J_VBHT") = J[3] > 0 ? J[1]/J[3] : 0.0;
  scalar("J_VBET") = J[3] > 0 ? J[2]/J[3] : 0.0;

#if defined(HAVE_FENV_H) && defined(DEBUG)
  genius_assert( !fetestexcept(FE_INVALID) );
#endif
}


void InsulatorSemiconductorInterfaceBC::DDM_extra_dofs(std::map<FVM_Node *, std::pair<unsigned int, unsigned int> >& dofs) const
{
  for(size_t k=0; k<_gate_target.size(); ++k)
  {
    const GateTarget & target = _gate_target[k];
    FVM_Node * node = get_region_fvm_node(target.node, bc_regions().first);
    const unsigned int nv = target.region->type() == SemiconductorRegion ? 3 : 1;
    for(size_t i=0; i<target.points.size(); ++i)
    {
      FVM_Node * gate_node = target.region->region_fvm_node(target.points[i].node);
      if( gate_node->on_processor() ) dofs[node].first += nv;
      else                            dofs[node].second += nv;
      dofs[gate_node].first += 3;
    }
  }
}


/// factor of an electrode's current in the equation of that electrode
static PetscScalar electrode_factor(BoundaryCondition * bc)
{
  return bc->is_inter_connect_bc() ? bc->ext_circuit()->inter_connect_resistance() : bc->ext_circuit()->mna_scaling(SolverSpecify::dt);
}


/*---------------------------------------------------------------------
 * Tunneling.SelfConsistent: the current as a term of the continuity equations of both sides and of the electrode
 */
void InsulatorSemiconductorInterfaceBC::_gate_current_function(PetscScalar * x, Vec f, InsertMode & add_value_flag, GateFlow::Layout layout)
{
  AdvancedModel model;
  if( !_gate_current_on(model) || !model.TunnelingSelfConsistently ) return;

  if( (add_value_flag != ADD_VALUES) && (add_value_flag != NOT_SET_VALUES) )
  {
    VecAssemblyBegin(f);
    VecAssemblyEnd(f);
  }

  GateFlow flow;
  for(size_t k=0; k<_gate_target.size(); ++k)
  {
    _gate_flow(_gate_target[k], model, x, layout, false, flow);
    for(size_t i=0; i<flow.rows.size(); ++i)
      VecSetValue(f, flow.rows[i].node->global_offset() + flow.rows[i].offset, flow.rows[i].f.v, ADD_VALUES);
    for(size_t i=0; i<flow.electrodes.size(); ++i)
      if( flow.electrodes[i].first->bc_type() != ChargedContact )
        VecSetValue(f, flow.electrodes[i].first->global_offset(), electrode_factor(flow.electrodes[i].first)*flow.electrodes[i].second.v, ADD_VALUES);
  }
  add_value_flag = ADD_VALUES;
}


void InsulatorSemiconductorInterfaceBC::_gate_current_check(PetscScalar * x, const AdvancedModel & model, GateFlow::Layout layout) const
{
  // error and size of every row; rows far below the largest one do not count
  std::vector< std::pair<double, double> > rows;
  GateFlow flow, side[2];
  for(size_t k=0; k<_gate_target.size(); ++k)
  {
    _gate_flow(_gate_target[k], model, x, layout, true, flow);
    const size_t n_row = flow.rows.size();
    std::vector< std::map<unsigned int, double> > analytic(n_row + flow.electrodes.size());
    std::vector<double> norm(analytic.size(), 0.0), value(analytic.size(), 0.0);
    std::map<unsigned int, const GateFlow::Column *> unknowns;       // a node may be in several columns
    for(size_t i=0; i<flow.cols.size(); ++i) unknowns[flow.cols[i].node->local_offset() + flow.cols[i].offset] = &flow.cols[i];
    for(size_t r=0; r<analytic.size(); ++r)
    {
      const GateFlow::Value & f = r < n_row ? flow.rows[r].f : flow.electrodes[r-n_row].second;
      value[r] = std::fabs(f.v);
      for(size_t i=0; i<f.d.size(); ++i) analytic[r][flow.cols[i].node->local_offset() + flow.cols[i].offset] += f.d[i];
    }
    std::vector< std::map<unsigned int, double> > error(analytic.size());
    for(std::map<unsigned int, const GateFlow::Column *>::const_iterator u=unknowns.begin(); u!=unknowns.end(); ++u)
    {
      const double x0 = x[u->first];
      const bool energy = u->second->var == POTENTIAL || u->second->var == EQC || u->second->var == EQV;
      const double h = energy ? 1e-5*V : 1e-4*std::max(std::fabs(x0), 1e-30);
      for(int i=0; i<2; ++i)
      {
        x[u->first] = x0 + (i ? -h : h);
        _gate_flow(_gate_target[k], model, x, layout, false, side[i]);
      }
      x[u->first] = x0;
      // relative changes, so that potentials and densities count alike
      const double scale = energy ? 0.025*V : std::fabs(x0);
      for(size_t r=0; r<analytic.size(); ++r)
      {
        const double fp = r < n_row ? side[0].rows[r].f.v : side[0].electrodes[r-n_row].second.v;
        const double fm = r < n_row ? side[1].rows[r].f.v : side[1].electrodes[r-n_row].second.v;
        const double a = analytic[r][u->first]*scale, d = (fp - fm)/(2*h)*scale;
        norm[r] = std::max(norm[r], std::fabs(a));
        error[r][u->first] = std::fabs(a - d);
      }
    }
    for(size_t r=0; r<analytic.size(); ++r)
    {
      double err = 0.0;
      for(std::map<unsigned int, double>::const_iterator it=error[r].begin(); it!=error[r].end(); ++it) err = std::max(err, it->second);
      rows.push_back(std::make_pair(err, std::max(norm[r], value[r])));
    }
  }
  double worst = 0.0, largest = 0.0;
  for(size_t r=0; r<rows.size(); ++r) largest = std::max(largest, rows[r].second);
  Parallel::max(largest);
  for(size_t r=0; r<rows.size() && largest>0; ++r) worst = std::max(worst, rows[r].first/std::max(rows[r].second, 1e-9*largest));
  Parallel::max(worst);
  MESSAGE<<"gate current of "<<label()<<": worst derivative error "<<worst<<std::endl; RECORD();
}


void InsulatorSemiconductorInterfaceBC::_gate_current_jacobian(PetscScalar * x, SparseMatrix<PetscScalar> * jac, InsertMode & add_value_flag, GateFlow::Layout layout)
{
  AdvancedModel model;
  if( !_gate_current_on(model) || !model.TunnelingSelfConsistently ) return;

  // GENIUS_GATE_CURRENT=check: every derivative against a central difference (tests)
  const char * env = getenv("GENIUS_GATE_CURRENT");
  if( env && std::string(env) == "check" ) _gate_current_check(x, model, layout);

  GateFlow flow;
  std::vector<PetscInt> cols;
  for(size_t k=0; k<_gate_target.size(); ++k)
  {
    _gate_flow(_gate_target[k], model, x, layout, true, flow);
    cols.clear();
    for(size_t i=0; i<flow.cols.size(); ++i) cols.push_back(flow.cols[i].node->global_offset() + flow.cols[i].offset);
    // every entry, also zeros: the pattern of the matrix must not change with the bias
    for(size_t i=0; i<flow.rows.size(); ++i)
    {
      flow.rows[i].f.d.resize(cols.size(), 0.0);
      jac->add_row(static_cast<PetscInt>(flow.rows[i].node->global_offset() + flow.rows[i].offset), static_cast<int>(cols.size()), &cols[0], &flow.rows[i].f.d[0]);
    }
    for(size_t i=0; i<flow.electrodes.size(); ++i)
    {
      BoundaryCondition * bc = flow.electrodes[i].first;
      if( bc->bc_type() == ChargedContact ) continue;
      GateFlow::Value I = flow.electrodes[i].second*electrode_factor(bc);
      I.d.resize(cols.size(), 0.0);
      jac->add_row(static_cast<PetscInt>(bc->global_offset()), static_cast<int>(cols.size()), &cols[0], &I.d[0]);
    }
  }
  add_value_flag = ADD_VALUES;

#if defined(HAVE_FENV_H) && defined(DEBUG)
  genius_assert( !fetestexcept(FE_INVALID) );
#endif
}


/*---------------------------------------------------------------------
 * the same derivatives for the AC solver, whose unknowns are the real and then the imaginary parts of a node's variables
 */
void InsulatorSemiconductorInterfaceBC::gate_current_ac(const std::map<const FVM_Node *, std::map<PetscInt, double> > & shifts,
    std::vector<GateFlow::AcTerm> & terms) const
{
  AdvancedModel model;
  if( !_gate_current_on(model) || !model.TunnelingSelfConsistently ) return;

  GateFlow flow, side[2];
  for(size_t k=0; k<_gate_target.size(); ++k)
  {
    _gate_flow(_gate_target[k], model, NULL, GateFlow::EBM3, true, flow);

    // columns: the unknowns, and through the van Dort shifts of these nodes the potentials the shifts follow
    std::set<const FVM_Node *> nodes;
    for(size_t i=0; i<flow.cols.size(); ++i) nodes.insert(flow.cols[i].node);
    const size_t n_row = flow.rows.size(), n = n_row + flow.electrodes.size();
    std::vector< std::map<std::pair<PetscInt, PetscInt>, double> > d(n);
    for(size_t r=0; r<n; ++r)
    {
      const GateFlow::Value & f = r < n_row ? flow.rows[r].f : flow.electrodes[r-n_row].second;
      for(size_t i=0; i<f.d.size(); ++i)
      {
        const PetscInt col = flow.cols[i].node->global_offset() + flow.cols[i].offset;
        d[r][std::make_pair(col, col + static_cast<PetscInt>(flow.cols[i].region->ebm_n_variables()))] += f.d[i];
      }
    }
    for(std::set<const FVM_Node *>::const_iterator it=nodes.begin(); it!=nodes.end(); ++it)
    {
      std::map<const FVM_Node *, std::map<PetscInt, double> >::const_iterator s = shifts.find(*it);
      if( s == shifts.end() ) continue;
      FVM_NodeData * data = const_cast<FVM_NodeData *>((*it)->node_data());
      const double h = 1e-5*eV, Ec = data->dEcStrain(), Ev = data->dEvStrain();
      for(int i=0; i<2; ++i)
      {
        data->dEcStrain() = Ec + (i ? -h : h);
        data->dEvStrain() = Ev - (i ? -h : h);
        _gate_flow(_gate_target[k], model, NULL, GateFlow::EBM3, false, side[i]);
      }
      data->dEcStrain() = Ec;
      data->dEvStrain() = Ev;
      for(size_t r=0; r<n; ++r)
      {
        const double dF = ((r < n_row ? side[0].rows[r].f.v : side[0].electrodes[r-n_row].second.v)
                         - (r < n_row ? side[1].rows[r].f.v : side[1].electrodes[r-n_row].second.v))/(2*h/eV);
        const PetscInt n_var = bc_regions().first->ebm_n_variables();
        for(std::map<PetscInt, double>::const_iterator q=s->second.begin(); q!=s->second.end(); ++q)
          d[r][std::make_pair(q->first, q->first + n_var)] += dF*q->second;
      }
    }

    for(size_t r=0; r<n; ++r)
    {
      GateFlow::AcTerm t = {NULL, 0, 0, 0, 0, 0.0};
      if( r < n_row )
      {
        t.row = flow.rows[r].node->global_offset() + flow.rows[r].offset;
        t.row_im = t.row + flow.rows[r].region->ebm_n_variables();
      }
      else
      {
        t.electrode = flow.electrodes[r-n_row].first;
        if( t.electrode->bc_type() == ChargedContact ) continue;
        t.row = t.electrode->global_offset();
        t.row_im = t.row + 1;
      }
      for(std::map<std::pair<PetscInt, PetscInt>, double>::const_iterator it=d[r].begin(); it!=d[r].end(); ++it)
      {
        t.col = it->first.first;
        t.col_im = it->first.second;
        t.d = it->second;
        terms.push_back(t);
      }
    }
  }
}
