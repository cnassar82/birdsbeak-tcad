/********************************************************************************/
/*  DDML1 assembly of a semiconductor region from precomputed tables            */
/*                                                                              */
/*  The same discrete equations as DDM1_Function / DDM1_Jacobian in             */
/*  ddm1_semiconductor.cc, which stay as the reference and serve the cases      */
/*  this file does not cover (see ddm1_fast_usable). The difference is only     */
/*  how often a number is computed:                                             */
/*    - geometry, element flags and matrix positions once per degree of freedom */
/*      map (that is, once per SOLVE command);                                  */
/*    - band edges and the carrier/doping part of the mobility once per node,   */
/*      not once per element, edge and node;                                    */
/*    - derivatives by hand for the fluxes, by AD only for the node terms.      */
/*  GENIUS_ASSEMBLY=legacy selects the reference, GENIUS_ASSEMBLY=check runs    */
/*  both and prints the largest difference (DDM1Solver).                        */
/********************************************************************************/

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>

#include "elem.h"
#include "simulation_system.h"
#include "semiconductor_region.h"
#include "insulator_region.h"
#include "solver_specify.h"
#include "petsc_matrix.h"
#include "log.h"
#include "jflux1.h"

using PhysicalUnit::kb;
using PhysicalUnit::e;
using PhysicalUnit::cm;


struct SemiconductorSimulationRegion::DDM1Fast
{
  unsigned int generation, solver;         // the map of the degrees of freedom these tables belong to

  // nodes, in the order of on_local_nodes
  std::vector<const FVM_Node *>     node;
  std::vector<const FVM_NodeData *> data;
  std::vector<unsigned int> loc;           // position in the local solution array
  std::vector<int>          row;           // global row of psi, -1 for a ghost node
  std::vector<double>       volume;

  // edges
  std::vector<int>    edge_node;           // 2 per edge
  std::vector<double> edge_length, edge_area;
  std::vector<double> plain_area[2];       // area of the edge in the plain elements at it: [high-field mobility or not]
  std::vector<unsigned char> plain_edge;   // edges of plain elements (bits as in plain)

  // elements: element k has vertices vp[k]..vp[k+1] and edges ep[k]..ep[k+1]
  std::vector<int>  vp, ep;
  std::vector<int>  vertex;                // node of a vertex
  std::vector<double> grad;                // 3 per vertex: gradient of its shape function
  std::vector<unsigned char> ea, eb;       // vertices of an element edge
  std::vector<int>  eedge;                 // edge of the region
  std::vector<double> esign, elen, earea;
  std::vector<double> edir;                // 3 per element edge, unit vector
  std::vector<double> erec;                // 3 per element edge, current density from the edge currents
  std::vector<unsigned char> channel, stressed;
  std::vector<unsigned char> plain;        // see is_plain
  std::vector<int>  iface;                 // element on an insulator interface: its entry below, else -1
  std::vector<FVM_CellData *> cell;

  struct Interface
  {
    std::vector<unsigned int> loc;         // potential of the insulator element's nodes
    std::vector<PetscInt>     col;
    std::vector<double>       grad;
    double norm[3];
    double eps_ratio;
    std::vector<int>          slot;        // 2 (equations) * vertices * insulator nodes
  };
  std::vector<Interface> interfaces;

  // matrix positions; >= 0: diagonal block, <= -2: off-diagonal block at -(slot+2)
  Mat              mat;
  PetscObjectState mat_state;
  std::vector<int> node_slot;              // 3 per node: rows psi, n, p at the node's own psi column
  std::vector<int> edge_slot;              // 4 per edge: (1,1) (1,2) (2,1) (2,2) of Poisson's equation
  std::vector<int> elem_slot, sp;          // 2 (equations) per vertex pair, start per element
  std::vector<int> plain_slot;             // 8 per edge: rows n, p of node 1, then 2; columns of node 1, then 2
  bool             slots_missing;          // the lookup failed for this matrix

  std::vector<PMIS_BandStructure::NodeConstants> band;   // empty: the band model has no node constants

  // work arrays
  unsigned int cs;                         // numbers per node of the mobility model, 0: model has no node part
  std::vector<PetscScalar> mob, mob_n, mob_p;
  std::vector<PetscScalar> Ec, Ev, dEc, dEv, eps;
  std::vector<PetscScalar> Jn, Jp, dJn, dJp;
  std::vector<PetscScalar> In, Ip;         // the same with the mobility, for the plain elements

  DDM1Fast(): generation(0), solver(0), mat(0), mat_state(-1), slots_missing(false), cs(0) {}

  /// the mobility depends on the two nodes and the field along the edge only: it is the same in every plain element at
  /// the edge, and they are assembled together, by edge
  bool is_plain(size_t k, bool highfield) const { return plain[k] & (highfield ? 1 : 2); }
};


namespace
{
  const int MAXV = 8, MAXC = 4*MAXV;       // vertices of an element, columns of an element matrix
}

SemiconductorSimulationRegion::AssemblyMode SemiconductorSimulationRegion::ddm1_assembly = SemiconductorSimulationRegion::AssemblyUnset;


SemiconductorSimulationRegion::AssemblyMode SemiconductorSimulationRegion::ddm1_assembly_mode()
{
  if(ddm1_assembly == AssemblyUnset)
  {
    const char * s = std::getenv("GENIUS_ASSEMBLY");
    ddm1_assembly = (s && !std::strcmp(s, "legacy")) ? AssemblyLegacy : AssemblyDefault;
  }
  return ddm1_assembly;
}


void SemiconductorSimulationRegion::ddm1_fast_clear()
{
  delete _ddm1_fast;
  _ddm1_fast = 0;
}


bool SemiconductorSimulationRegion::ddm1_fast_usable() const
{
  if(ddm1_assembly_mode() == AssemblyLegacy) return false;
  if(SolverSpecify::Type == SolverSpecify::EQUILIBRIUM) return true;
  const AdvancedModel * model = get_advanced_model();
  if(model->BandBandTunneling || model->TrapAssistedTunneling || model->ImpactIonization) return false;
  return !highfield_mobility() || model->Mob_Force == ModelSpecify::ESimple;
}


void SemiconductorSimulationRegion::ddm1_fast_prepare()
{
  if(_ddm1_fast && _ddm1_fast->generation == FVM_Node::dof_map_generation() &&
     _ddm1_fast->solver == FVM_Node::solver_index()) return;
  ddm1_fast_clear();

  _ddm1_fast = new DDM1Fast;
  DDM1Fast & D = *_ddm1_fast;
  D.generation = FVM_Node::dof_map_generation();
  D.solver = FVM_Node::solver_index();

  std::map<const FVM_Node *, int> index;
  {
    const_local_node_iterator it = on_local_nodes_begin();
    const_local_node_iterator it_end = on_local_nodes_end();
    for(; it!=it_end; ++it)
    {
      const FVM_Node * n = *it;
      index[n] = D.node.size();
      D.node.push_back(n);
      D.data.push_back(n->node_data());
      D.loc.push_back(n->local_offset());
      D.row.push_back(n->on_processor() ? static_cast<int>(n->global_offset()) : -1);
      D.volume.push_back(n->volume());
    }
  }

  {
    const_edge_iterator it = edges_begin();
    const_edge_iterator it_end = edges_end();
    for(; it!=it_end; ++it)
    {
      const FVM_Node * n1 = (*it).first;
      const FVM_Node * n2 = (*it).second;
      D.edge_node.push_back(index.find(n1)->second);
      D.edge_node.push_back(index.find(n2)->second);
      D.edge_length.push_back(n1->distance(n2));
      D.edge_area.push_back(n1->cv_surface_area(n2));
    }
  }

  std::vector<char> node_stressed(D.node.size(), 0);
  for(size_t i=0; i<D.node.size(); ++i)
  {
    const TensorValue<PetscScalar> s = D.data[i]->stress();
    for(int k=0; k<9; ++k) if(s[k] != 0.0) node_stressed[i] = 1;
  }

  D.vp.push_back(0);
  D.ep.push_back(0);
  D.sp.push_back(0);
  const_element_iterator it = elements_begin();
  const_element_iterator it_end = elements_end();
  for(unsigned int nelem=0; it!=it_end; ++it, ++nelem)
  {
    const Elem * elem = *it;
    const unsigned int nv = elem->n_nodes(), ne = elem->n_edges();
    genius_assert(nv <= MAXV);
    const bool truncation =  SolverSpecify::VoronoiTruncation == SolverSpecify::VoronoiTruncationAlways ||
        (SolverSpecify::VoronoiTruncation == SolverSpecify::VoronoiTruncationBoundary && is_elem_touch_boundary(elem)) ;

    unsigned char stressed = 0;
    std::vector<PetscScalar> unit(nv, 0.0);
    for(unsigned int v=0; v<nv; ++v)
    {
      const int i = index.find(elem->get_fvm_node(v))->second;
      D.vertex.push_back(i);
      stressed |= node_stressed[i];
      // elem->gradient is linear in the vertex values
      unit[v] = 1.0;
      const VectorValue<PetscScalar> g = elem->gradient(unit);
      unit[v] = 0.0;
      for(int k=0; k<3; ++k) D.grad.push_back(g(k));
    }

    std::vector<PetscScalar> project(ne, 0.0);
    for(unsigned int k=0; k<ne; ++k)
    {
      std::pair<unsigned int, unsigned int> en;
      elem->nodes_on_edge(k, en);
      const FVM_Node * n1 = elem->get_fvm_node(en.first);
      const FVM_Node * n2 = elem->get_fvm_node(en.second);
      D.ea.push_back(en.first);
      D.eb.push_back(en.second);
      D.eedge.push_back(elem_edge_index(elem, k));
      D.esign.push_back(n1->root_node()->id() > n2->root_node()->id() ? -1.0 : 1.0);
      D.elen.push_back(elem->edge_length(k));
      D.earea.push_back(truncation ? this->truncated_partial_area(elem, k) : elem->partial_area_with_edge(k));
      const Point dir = (*n1->root_node() - *n2->root_node()).unit();
      project[k] = 1.0;
      const VectorValue<PetscScalar> r = elem->reconstruct_vector(project);
      project[k] = 0.0;
      for(int j=0; j<3; ++j) { D.edir.push_back(dir(j)); D.erec.push_back(r(j)); }
    }

    D.channel.push_back(is_elem_in_mos_channel(elem));
    D.stressed.push_back(stressed);
    D.cell.push_back(this->get_region_elem_data(nelem));

    int iface = -1;
    if(get_advanced_model()->ESurface && is_elem_on_insulator_interface(elem))
    {
      std::vector<unsigned int> sides;
      std::vector<SimulationRegion *> regions;
      elem_on_insulator_interface(elem, sides, regions);
      const Elem * insul = elem->neighbor(sides[0]);
      genius_assert(insul->n_nodes() <= MAXV);
      DDM1Fast::Interface F;
      std::vector<PetscScalar> one(insul->n_nodes(), 0.0);
      for(unsigned int v=0; v<insul->n_nodes(); ++v)
      {
        const FVM_Node * n = insul->get_fvm_node(v);
        F.loc.push_back(n->local_offset());
        F.col.push_back(n->global_offset());
        one[v] = 1.0;
        const VectorValue<PetscScalar> g = insul->gradient(one);
        one[v] = 0.0;
        for(int k=0; k<3; ++k) F.grad.push_back(g(k));
      }
      const Point norm = - elem->outside_unit_normal(sides[0]);
      for(int k=0; k<3; ++k) F.norm[k] = norm(k);
      F.eps_ratio = regions[0]->get_eps()/this->get_eps();
      iface = D.interfaces.size();
      D.interfaces.push_back(F);
    }
    D.iface.push_back(iface);

    D.vp.push_back(D.vertex.size());
    D.ep.push_back(D.ea.size());
    D.sp.push_back(D.sp.back() + 2*nv*nv);
  }

  D.band.resize(D.node.size());
  for(size_t i=0; i<D.node.size(); ++i)
  {
    mt->mapping(D.node[i]->root_node(), D.data[i], SolverSpecify::clock);
    if(!mt->band->GetNodeConstants(T_external(), D.band[i])) { D.band.clear(); break; }
  }

  D.cs = mt->mob->NodePartSize();
  const size_t nn = D.node.size(), ned = D.edge_length.size();
  D.mob.resize(D.cs*nn);
  for(size_t i=0; i<nn && D.cs; ++i)
  {
    mt->mapping(D.node[i]->root_node(), D.data[i], SolverSpecify::clock);
    mt->mob->NodeStatic(T_external(), &D.mob[D.cs*i]);
  }

  D.plain_area[0].assign(ned, 0.0);
  D.plain_area[1].assign(ned, 0.0);
  D.plain_edge.assign(ned, 0);
  D.plain.assign(D.cell.size(), 0);
  for(size_t k=0; k<D.cell.size(); ++k)
  {
    if(!D.cs || D.stressed[k]) continue;
    D.plain[k] = D.iface[k] < 0 && !D.channel[k] ? 3 : 2;
    for(int q=D.ep[k]; q<D.ep[k+1]; ++q) D.plain_edge[D.eedge[q]] |= D.plain[k];
    for(int h=0; h<2; ++h)
      if(D.is_plain(k, h))
        for(int q=D.ep[k]; q<D.ep[k+1]; ++q) D.plain_area[h][D.eedge[q]] += D.earea[q];
  }
  D.mob_n.assign(nn, std::numeric_limits<PetscScalar>::quiet_NaN());   // equal to no density: not computed yet
  D.mob_p.assign(nn, std::numeric_limits<PetscScalar>::quiet_NaN());
  D.Ec.resize(nn);  D.Ev.resize(nn);  D.eps.resize(nn);
  D.dEc.resize(3*nn);  D.dEv.resize(3*nn);
  D.Jn.resize(ned);  D.Jp.resize(ned);
  D.dJn.resize(6*ned);  D.dJp.resize(6*ned);
  D.In.resize(ned);  D.Ip.resize(ned);
}


/// the node part of the mobility, kept from the last call when the carrier densities have not changed
void SemiconductorSimulationRegion::ddm1_fast_mobility(const PetscScalar * x)
{
  DDM1Fast & D = *_ddm1_fast;
  if(!D.cs) return;
  const PetscScalar T = T_external();
  for(size_t i=0; i<D.node.size(); ++i)
  {
    const PetscScalar n = x[D.loc[i]+1], p = x[D.loc[i]+2];
    if(n == D.mob_n[i] && p == D.mob_p[i]) continue;
    mt->mapping(D.node[i]->root_node(), D.data[i], SolverSpecify::clock);
    mt->mob->NodePart(p, n, T, &D.mob[D.cs*i]);
    D.mob_n[i] = n;
    D.mob_p[i] = p;
  }
}


namespace
{
  /// mobility of one carrier at one end of an edge; d: derivatives to p, n, Ep, Et (only with derivative = true)
  template <bool electron, bool derivative>
  inline PetscScalar full_mobility(const PMIS_Mobility * mob, PetscScalar p, PetscScalar n, PetscScalar T,
                                   PetscScalar Ep, PetscScalar Et, PetscScalar * d)
  {
    if(!derivative)
      return electron ? mob->ElecMob(p, n, T, Ep, Et, T) : mob->HoleMob(p, n, T, Ep, Et, T);
    AutoDScalar ap(p), an(n), aEp(Ep), aEt(Et), aT(T);
    ap.setADValue(0, 1.0);  an.setADValue(1, 1.0);  aEp.setADValue(2, 1.0);  aEt.setADValue(3, 1.0);
    const AutoDScalar mu = electron ? mob->ElecMob(ap, an, aT, aEp, aEt, aT) : mob->HoleMob(ap, an, aT, aEp, aEt, aT);
    for(int k=0; k<4; ++k) d[k] = mu.getADValue(k);
    return mu.getValue();
  }

  /// edge part of the mobility for electrons in f[0]; for holes too when their transverse field is the same: returned
  inline const PetscScalar * edge_part(const PMIS_Mobility * mob, PetscScalar Ep, const PetscScalar * Et,
                                       PetscScalar f[2][PMIS_Mobility::EDGE_PART])
  {
    mob->EdgePart(Ep, Et[0], f[0]);
    if(Et[1] == Et[0]) return f[0];
    mob->EdgePart(Ep, Et[1], f[1]);
    return f[1];
  }

  /// PMIS_BandStructure::Recomb from the node constants; d: derivatives to p and n
  inline PetscScalar recombination(const PMIS_BandStructure::NodeConstants & c, PetscScalar p, PetscScalar n, PetscScalar * d)
  {
    const PetscScalar x = p*n - c.nie*c.nie;
    const PetscScalar q = c.taup*(n+c.nie) + c.taun*(p+c.nie);
    const PetscScalar srh = x/q, a = c.direct + c.augn*n + c.augp*p;
    d[0] = (n - srh*c.taun)/q + a*n + c.augp*x;
    d[1] = (p - srh*c.taup)/q + a*p + c.augn*x;
    return srh + a*x;
  }

  inline PetscScalar dot(const PetscScalar * a, const PetscScalar * b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
}


/// fields that drive the mobility at the edges of one element, with their derivatives to the potentials
struct SemiconductorSimulationRegion::DDM1Field
{
  PetscScalar Ep, Et[2];                   // along the current; across it for electrons and holes
  PetscScalar dEp[MAXC/4*2], dEt[2][MAXC/4*2];   // to the element's potentials, then to the insulator's
};


void SemiconductorSimulationRegion::ddm1_fast_interface_field(const PetscScalar * x, int k, DDM1Field & F, bool derivative) const
{
  const DDM1Fast & D = *_ddm1_fast;
  const DDM1Fast::Interface & I = D.interfaces[D.iface[k]];
  const int v0 = D.vp[k], nv = D.vp[k+1]-v0, ni = I.loc.size();

  // E = -grad(psi) on both sides
  PetscScalar E[3] = {0,0,0}, Ei[3] = {0,0,0};
  const PetscScalar V0 = x[D.loc[D.vertex[v0]]], Vi0 = x[I.loc[0]];
  for(int v=1; v<nv; ++v) for(int j=0; j<3; ++j) E[j]  -= D.grad[3*(v0+v)+j]*(x[D.loc[D.vertex[v0+v]]] - V0);
  for(int v=1; v<ni; ++v) for(int j=0; j<3; ++j) Ei[j] -= I.grad[3*v+j]*(x[I.loc[v]] - Vi0);

  const PetscScalar En = dot(E, I.norm), Ein = I.eps_ratio*dot(Ei, I.norm);
  const PetscScalar Zn = mt->mob->ZETAN(), Hn = mt->mob->ETAN(), Zp = mt->mob->ZETAP(), Hp = mt->mob->ETAP();
  const PetscScalar vn = Zn*En + Hn*(Ein - En), vp = -(Zp*En + Hp*(Ein - En));
  PetscScalar Epar[3];
  for(int j=0; j<3; ++j) Epar[j] = E[j] - I.norm[j]*En;
  F.Ep = std::sqrt(dot(Epar, Epar));
  F.Et[0] = std::max(0.0, vn);
  F.Et[1] = std::max(0.0, vp);
  if(!derivative) return;

  for(int v=0; v<nv; ++v)
  {
    const PetscScalar * g = &D.grad[3*(v0+v)];
    const PetscScalar gn = dot(g, I.norm);
    F.dEp[v]    = F.Ep > 0.0 ? -(dot(Epar, g) - dot(Epar, I.norm)*gn)/F.Ep : 0.0;
    F.dEt[0][v] = vn > 0.0 ? -(Zn - Hn)*gn : 0.0;
    F.dEt[1][v] = vp > 0.0 ?  (Zp - Hp)*gn : 0.0;
  }
  for(int v=0; v<ni; ++v)
  {
    const PetscScalar gn = I.eps_ratio*dot(&I.grad[3*v], I.norm);
    F.dEp[nv+v]    = 0.0;
    F.dEt[0][nv+v] = vn > 0.0 ? -Hn*gn : 0.0;
    F.dEt[1][nv+v] = vp > 0.0 ?  Hp*gn : 0.0;
  }
}


void SemiconductorSimulationRegion::DDM1_Function_fast(PetscScalar * x, Vec f, InsertMode &add_value_flag)
{
  if( (add_value_flag != ADD_VALUES) && (add_value_flag != NOT_SET_VALUES) )
  {
    VecAssemblyBegin(f);
    VecAssemblyEnd(f);
  }

  ddm1_fast_prepare();
  ddm1_fast_mobility(x);
  DDM1Fast & D = *_ddm1_fast;

  const PetscScalar T  = T_external();
  const PetscScalar Vt = kb*T/e;
  const bool highfield = highfield_mobility() && SolverSpecify::Type!=SolverSpecify::EQUILIBRIUM;
  const bool fermi     = get_advanced_model()->Fermi;
  const PMIS_Mobility * mob = mt->mob;

  PetscInt first, last;
  VecGetOwnershipRange(f, &first, &last);
  PetscScalar * ff;
  VecGetArray(f, &ff);

  // band edges at the nodes; as in DDM1_Function, only their differences have a meaning
  const PetscScalar Eg = mt->band->Eg(T);
  for(size_t i=0; i<D.node.size(); ++i)
  {
    const FVM_NodeData * d = D.data[i];
    const PetscScalar V = x[D.loc[i]], n = x[D.loc[i]+1], p = x[D.loc[i]+2];
    PetscScalar bc, bv;
    if(!D.band.empty()) { bc = D.band[i].narrow_c;  bv = D.band[i].narrow_v; }
    else
    {
      mt->mapping(D.node[i]->root_node(), d, SolverSpecify::clock);
      bc = mt->band->EgNarrowToEc(p, n, T);
      bv = mt->band->EgNarrowToEv(p, n, T);
    }
    D.Ec[i] = -(e*V + d->affinity() - d->dEcStrain() + bc + kb*T*log(d->Nc()));
    D.Ev[i] = -(e*V + d->affinity() - d->dEvStrain() - bv - kb*T*log(d->Nv()) + Eg);
    if(fermi)
    {
      D.Ec[i] = D.Ec[i] - kb*T*log(gamma_f(fabs(n)/d->Nc()));
      D.Ev[i] = D.Ev[i] + kb*T*log(gamma_f(fabs(p)/d->Nv()));
    }
    D.eps[i] = d->eps();
  }

  // Scharfetter-Gummel currents without the mobility, and Poisson's equation
  for(size_t k=0; k<D.edge_length.size(); ++k)
  {
    const int i1 = D.edge_node[2*k], i2 = D.edge_node[2*k+1];
    const PetscScalar * x1 = x + D.loc[i1], * x2 = x + D.loc[i2];
    const PetscScalar L = D.edge_length[k];
    D.Jn[k] = In_dd(Vt, (D.Ec[i2]-D.Ec[i1])/e, x1[1], x2[1], L);
    D.Jp[k] = Ip_dd(Vt, (D.Ev[i2]-D.Ev[i1])/e, x1[2], x2[2], L);
    const PetscScalar flux = 0.5*(D.eps[i1]+D.eps[i2])*D.edge_area[k]*(x2[0]-x1[0])/L;
    if(D.row[i1] >= 0) ff[D.row[i1]-first] += flux;
    if(D.row[i2] >= 0) ff[D.row[i2]-first] -= flux;
  }

  // continuity equations in the plain elements, edge by edge
  if(D.cs)
  {
    const std::vector<double> & area = D.plain_area[highfield];
    for(size_t k=0; k<D.edge_length.size(); ++k)
    {
      if(!(D.plain_edge[k] & (highfield ? 1 : 2))) continue;
      const int i1 = D.edge_node[2*k], i2 = D.edge_node[2*k+1];
      const PetscScalar * c1 = &D.mob[D.cs*i1], * c2 = &D.mob[D.cs*i2];
      PetscScalar f[PMIS_Mobility::EDGE_PART];
      mob->EdgePart(highfield ? std::abs(x[D.loc[i1]]-x[D.loc[i2]])/D.edge_length[k] : 0.0, 0.0, f);
      D.In[k] = 0.5*(mob->ElecMobNode(c1, f, 0) + mob->ElecMobNode(c2, f, 0))*D.Jn[k];
      D.Ip[k] = 0.5*(mob->HoleMobNode(c1, f, 0) + mob->HoleMobNode(c2, f, 0))*D.Jp[k];
      const PetscScalar fn = D.In[k]*area[k], fp = D.Ip[k]*area[k];
      if(D.row[i1] >= 0) { ff[D.row[i1]-first+1] += fn;  ff[D.row[i1]-first+2] -= fp; }
      if(D.row[i2] >= 0) { ff[D.row[i2]-first+1] -= fn;  ff[D.row[i2]-first+2] += fp; }
    }
  }

  // and in the others, element by element
  const size_t nelem = D.cell.size();
  for(size_t k=0; k<nelem; ++k)
  {
    const int v0 = D.vp[k], nv = D.vp[k+1]-v0;
    const int * vertex = &D.vertex[v0];
    const bool iface = highfield && D.iface[k] >= 0;
    const bool channel = highfield && !iface && D.channel[k];
    const bool cached = D.cs && !D.stressed[k];

    DDM1Field F;
    F.Ep = F.Et[0] = F.Et[1] = 0.0;
    if(iface) ddm1_fast_interface_field(x, k, F, false);
    PetscScalar E[3] = {0,0,0};
    if(channel)
    {
      const PetscScalar V0 = x[D.loc[vertex[0]]];
      for(int v=1; v<nv; ++v) for(int j=0; j<3; ++j) E[j] -= D.grad[3*(v0+v)+j]*(x[D.loc[vertex[v]]] - V0);
    }

    PetscScalar cn[3] = {0,0,0}, cp[3] = {0,0,0};
    const bool plain = D.is_plain(k, highfield);
    if(plain)
      for(int q=D.ep[k]; q<D.ep[k+1]; ++q)
      {
        const PetscScalar Jn = D.esign[q]*D.In[D.eedge[q]], Jp = D.esign[q]*D.Ip[D.eedge[q]];
        for(int j=0; j<3; ++j) { cn[j] += D.erec[3*q+j]*Jn;  cp[j] += D.erec[3*q+j]*Jp; }
      }
    for(int q=D.ep[k]; q<D.ep[k+1] && !plain; ++q)
    {
      const int i1 = vertex[D.ea[q]], i2 = vertex[D.eb[q]];
      const PetscScalar * x1 = x + D.loc[i1], * x2 = x + D.loc[i2];
      if(highfield && !iface) F.Ep = std::abs((x1[0]-x2[0])/D.elen[q]);
      if(channel)
      {
        const PetscScalar * dir = &D.edir[3*q];
        const PetscScalar a = dot(E, dir), t[3] = {E[0]-dir[0]*a, E[1]-dir[1]*a, E[2]-dir[2]*a};
        F.Et[0] = F.Et[1] = std::sqrt(dot(t, t));
      }

      PetscScalar mun1, mun2, mup1, mup2, d[4];
      if(cached)
      {
        const PetscScalar * c1 = &D.mob[D.cs*i1], * c2 = &D.mob[D.cs*i2];
        PetscScalar f[2][PMIS_Mobility::EDGE_PART];
        const PetscScalar * fp = edge_part(mob, F.Ep, F.Et, f);
        mun1 = mob->ElecMobNode(c1, f[0], 0);
        mup1 = mob->HoleMobNode(c1, fp, 0);
        mun2 = mob->ElecMobNode(c2, f[0], 0);
        mup2 = mob->HoleMobNode(c2, fp, 0);
      }
      else
      {
        mt->mob->set_direction(crystal_direction(*D.node[i1]->root_node(), *D.node[i2]->root_node()));
        mt->mapping(D.node[i1]->root_node(), D.data[i1], SolverSpecify::clock);
        mun1 = full_mobility<true,  false>(mob, x1[2], x1[1], T, F.Ep, F.Et[0], d);
        mup1 = full_mobility<false, false>(mob, x1[2], x1[1], T, F.Ep, F.Et[1], d);
        mt->mapping(D.node[i2]->root_node(), D.data[i2], SolverSpecify::clock);
        mun2 = full_mobility<true,  false>(mob, x2[2], x2[1], T, F.Ep, F.Et[0], d);
        mup2 = full_mobility<false, false>(mob, x2[2], x2[1], T, F.Ep, F.Et[1], d);
        mt->mob->set_direction(VectorValue<PetscScalar>());
      }

      const PetscScalar Jn = 0.5*(mun1+mun2)*(D.esign[q]*D.Jn[D.eedge[q]]);
      const PetscScalar Jp = 0.5*(mup1+mup2)*(D.esign[q]*D.Jp[D.eedge[q]]);
      for(int j=0; j<3; ++j) { cn[j] += D.erec[3*q+j]*Jn;  cp[j] += D.erec[3*q+j]*Jp; }

      const PetscScalar fn = Jn*D.earea[q], fp = Jp*D.earea[q];
      if(D.row[i1] >= 0) { ff[D.row[i1]-first+1] += fn;  ff[D.row[i1]-first+2] -= fp; }
      if(D.row[i2] >= 0) { ff[D.row[i2]-first+1] -= fn;  ff[D.row[i2]-first+2] += fp; }
    }
    // the average cell electron/hole current density vector
    D.cell[k]->Jn() = VectorValue<PetscScalar>(-cn[0], -cn[1], -cn[2]);
    D.cell[k]->Jp() = VectorValue<PetscScalar>( cp[0],  cp[1],  cp[2]);
  }

  // charge and recombination at the nodes
  const bool ionization = get_advanced_model()->IncompleteIonization, trap = get_advanced_model()->Trap;
  for(size_t i=0; i<D.node.size(); ++i)
  {
    if(D.row[i] < 0) continue;
    const FVM_NodeData * d = D.data[i];
    const PetscScalar n = x[D.loc[i]+1], p = x[D.loc[i]+2], vol = D.volume[i];
    if(D.band.empty() || ionization || trap) mt->mapping(D.node[i]->root_node(), d, SolverSpecify::clock);

    PetscScalar dR[2];
    const PetscScalar R = - (D.band.empty() ? mt->band->Recomb(p, n, T) : recombination(D.band[i], p, n, dR))*vol;
    PetscScalar doping = d->Net_doping();
    if(ionization)
      doping = mt->band->Nd_II(n, T, fermi) - mt->band->Na_II(p, T, fermi);
    const PetscScalar G = d->Field_G()*vol;
    PetscScalar * ri = ff + (D.row[i] - first);
    ri[0] += e*(doping + p - n)*vol;
    ri[1] += R + G + d->EIn();
    ri[2] += R + G + d->HIn();

    if(trap)
    {
      const PetscScalar ni = mt->band->nie(p, n, T);
      mt->trap->Calculate(true, p, n, ni, T);
      ri[0] += mt->trap->Charge(true)*vol;
      ri[1] -= mt->trap->ElectronTrapRate(true, n, ni, T)*vol;
      ri[2] -= mt->trap->HoleTrapRate(true, p, ni, T)*vol;
    }
  }

  VecRestoreArray(f, &ff);
  add_value_flag = ADD_VALUES;
}


namespace
{
  /// compressed rows of this processor's part of an AIJ matrix, for looking up entries
  struct Rows
  {
    Mat A, B;                              // diagonal and off-diagonal block, B = 0 on one processor
    const PetscInt * ia, * ja, * ib, * jb, * garray;
    PetscInt first, last, cfirst, clast, nb;

    bool open(Mat mat)
    {
      PetscBool seq, mpi, done;
      A = mat;  B = 0;  ib = jb = garray = 0;  nb = 0;
      PetscObjectTypeCompare((PetscObject)mat, MATSEQAIJ, &seq);
      PetscObjectTypeCompare((PetscObject)mat, MATMPIAIJ, &mpi);
      if(!seq && !mpi) return false;
      if(mpi) MatMPIAIJGetSeqAIJ(mat, &A, &B, &garray);
      MatGetOwnershipRange(mat, &first, &last);
      MatGetOwnershipRangeColumn(mat, &cfirst, &clast);
      PetscInt n;
      MatGetRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done);
      if(!done) return false;
      if(B)
      {
        MatGetRowIJ(B, 0, PETSC_FALSE, PETSC_FALSE, &n, &ib, &jb, &done);
        if(!done)
        {
          MatRestoreRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done);
          return false;
        }
        MatGetSize(B, 0, &nb);
      }
      return true;
    }

    void close()
    {
      PetscInt n;
      PetscBool done;
      MatRestoreRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done);
      if(B) MatRestoreRowIJ(B, 0, PETSC_FALSE, PETSC_FALSE, &n, &ib, &jb, &done);
    }

    /// position of the entries (row, col) .. (row, col+count-1), which must be next to each other; ok = false if not
    int find(PetscInt row, PetscInt col, int count, bool & ok) const
    {
      const PetscInt i = row - first;
      if(col >= cfirst && col < clast)
      {
        const PetscInt * b = ja + ia[i], * z = ja + ia[i+1], c = col - cfirst;
        const PetscInt * q = std::lower_bound(b, z, c);
        for(int k=0; k<count; ++k) if(q+k >= z || q[k] != c+k) { ok = false; return -1; }
        return static_cast<int>(q - ja);
      }
      if(!B) { ok = false; return -1; }
      const PetscInt * b = jb + ib[i], * z = jb + ib[i+1];
      const PetscInt * g = std::lower_bound(garray, garray+nb, col);
      if(g == garray+nb || *g != col) { ok = false; return -1; }
      const PetscInt * q = std::lower_bound(b, z, static_cast<PetscInt>(g - garray));
      for(int k=0; k<count; ++k) if(q+k >= z || garray[q[k]] != col+k) { ok = false; return -1; }
      return -2 - static_cast<int>(q - jb);
    }
  };
}


/// matrix positions of all entries this region adds; false: the matrix does not have them (then the reference is used)
bool SemiconductorSimulationRegion::ddm1_fast_slots(Mat mat)
{
  DDM1Fast & D = *_ddm1_fast;
  PetscObjectState state;
  MatGetNonzeroState(mat, &state);
  if(D.mat == mat && D.mat_state == state) return !D.slots_missing;
  const bool highfield = highfield_mobility() && SolverSpecify::Type != SolverSpecify::EQUILIBRIUM;

  Rows R;
  if(!R.open(mat)) return false;
  bool ok = true;

  D.node_slot.assign(3*D.node.size(), 0);
  for(size_t i=0; i<D.node.size() && ok; ++i)
    if(D.row[i] >= 0)
      for(int q=0; q<3; ++q) D.node_slot[3*i+q] = R.find(D.row[i]+q, D.row[i], 3, ok);

  D.edge_slot.assign(4*D.edge_length.size(), 0);
  for(size_t k=0; k<D.edge_length.size() && ok; ++k)
    for(int a=0; a<2; ++a)
      for(int b=0; b<2; ++b)
        if(D.row[D.edge_node[2*k+a]] >= 0)
          D.edge_slot[4*k+2*a+b] = R.find(D.row[D.edge_node[2*k+a]], D.node[D.edge_node[2*k+b]]->global_offset(), 1, ok);

  D.plain_slot.assign(8*D.edge_length.size(), 0);
  for(size_t k=0; k<D.edge_length.size() && ok; ++k)
    for(int a=0; a<2; ++a)
      for(int q=0; q<2; ++q)
        for(int b=0; b<2; ++b)
          if(D.row[D.edge_node[2*k+a]] >= 0)
            D.plain_slot[8*k+4*a+2*q+b] = R.find(D.row[D.edge_node[2*k+a]]+1+q, D.node[D.edge_node[2*k+b]]->global_offset(), 3, ok);

  D.elem_slot.assign(D.sp.back(), 0);
  for(size_t k=0; k<D.cell.size() && ok; ++k)
  {
    const int * vertex = &D.vertex[D.vp[k]], nv = D.vp[k+1]-D.vp[k];
    int * s = &D.elem_slot[D.sp[k]];
    for(int a=0; a<nv; ++a)
      for(int q=0; q<2; ++q)
        for(int b=0; b<nv; ++b, ++s)
          if(D.row[vertex[a]] >= 0)
            *s = R.find(D.row[vertex[a]]+1+q, D.node[vertex[b]]->global_offset(), 3, ok);
    if(D.iface[k] < 0) continue;
    DDM1Fast::Interface & I = D.interfaces[D.iface[k]];
    I.slot.assign(2*nv*I.col.size(), 0);
    if(!highfield) continue;               // no field in the mobility: not in the matrix
    int * t = &I.slot[0];
    for(int a=0; a<nv; ++a)
      for(int q=0; q<2; ++q)
        for(size_t b=0; b<I.col.size(); ++b, ++t)
          if(D.row[vertex[a]] >= 0)
            *t = R.find(D.row[vertex[a]]+1+q, I.col[b], 1, ok);
  }
  R.close();

  D.mat = mat;
  D.mat_state = state;
  D.slots_missing = !ok;
  return ok;
}


bool SemiconductorSimulationRegion::DDM1_Jacobian_fast(PetscScalar * x, SparseMatrix<PetscScalar> *jac, InsertMode &add_value_flag)
{
  PetscMatrix<PetscScalar> * pm = dynamic_cast<PetscMatrix<PetscScalar> *>(jac);
  if(!pm) return false;
  ddm1_fast_prepare();
  const bool buffered = pm->buffered();    // the first Jacobian also finds the nonzero pattern: entries go in by row
  if(!buffered && !ddm1_fast_slots(pm->mat())) return false;
  ddm1_fast_mobility(x);
  DDM1Fast & D = *_ddm1_fast;

  const PetscScalar T  = T_external();
  const PetscScalar Vt = kb*T/e;
  const bool highfield = highfield_mobility() && SolverSpecify::Type!=SolverSpecify::EQUILIBRIUM;
  const bool fermi     = get_advanced_model()->Fermi;
  const PMIS_Mobility * mob = mt->mob;

  Mat A = 0, B = 0;
  PetscScalar * va = 0, * vb = 0;
  if(!buffered)
  {
    PetscBool mpi;
    PetscObjectTypeCompare((PetscObject)pm->mat(), MATMPIAIJ, &mpi);
    A = pm->mat();
    if(mpi) MatMPIAIJGetSeqAIJ(pm->mat(), &A, &B, NULL);
    MatSeqAIJGetArray(A, &va);
    if(B) MatSeqAIJGetArray(B, &vb);
  }
  #define AT(slot) ((slot) >= 0 ? va + (slot) : vb - ((slot)+2))

  // band edges at the nodes, with their derivatives to psi, n, p
  adtl::AutoDScalar::numdir = 3;
  mt->set_ad_num(adtl::AutoDScalar::numdir);
  const PetscScalar Eg = mt->band->Eg(T);
  for(size_t i=0; i<D.node.size(); ++i)
  {
    const FVM_NodeData * d = D.data[i];
    D.eps[i] = d->eps();
    if(!D.band.empty() && !fermi)
    {
      const PetscScalar V = x[D.loc[i]];
      D.Ec[i] = -(e*V + d->affinity() - d->dEcStrain() + D.band[i].narrow_c + kb*T*log(d->Nc()));
      D.Ev[i] = -(e*V + d->affinity() - d->dEvStrain() - D.band[i].narrow_v - kb*T*log(d->Nv()) + Eg);
      D.dEc[3*i] = D.dEv[3*i] = -1.0;
      D.dEc[3*i+1] = D.dEc[3*i+2] = D.dEv[3*i+1] = D.dEv[3*i+2] = 0.0;
      continue;
    }
    AutoDScalar V = x[D.loc[i]];    V.setADValue(0, 1.0);
    AutoDScalar n = x[D.loc[i]+1];  n.setADValue(1, 1.0);
    AutoDScalar p = x[D.loc[i]+2];  p.setADValue(2, 1.0);
    mt->mapping(D.node[i]->root_node(), d, SolverSpecify::clock);
    AutoDScalar Ec = -(e*V + d->affinity() - d->dEcStrain() + mt->band->EgNarrowToEc(p, n, T) + kb*T*log(d->Nc()));
    AutoDScalar Ev = -(e*V + d->affinity() - d->dEvStrain() - mt->band->EgNarrowToEv(p, n, T) - kb*T*log(d->Nv()) + Eg);
    if(fermi)
    {
      Ec = Ec - kb*T*log(gamma_f(fabs(n)/d->Nc()));
      Ev = Ev + kb*T*log(gamma_f(fabs(p)/d->Nv()));
    }
    D.Ec[i] = Ec.getValue();
    D.Ev[i] = Ev.getValue();
    for(int j=0; j<3; ++j) { D.dEc[3*i+j] = Ec.getADValue(j)/e;  D.dEv[3*i+j] = Ev.getADValue(j)/e; }
  }

  for(size_t k=0; k<D.edge_length.size(); ++k)
  {
    const int i1 = D.edge_node[2*k], i2 = D.edge_node[2*k+1];
    const PetscScalar * x1 = x + D.loc[i1], * x2 = x + D.loc[i2];
    const PetscScalar L = D.edge_length[k];
    const PetscScalar n1 = x1[1], p1 = x1[2], n2 = x2[1], p2 = x2[2];

    // Jn = Vt*(n2*bern(-u) - n1*bern(u))/L, Jp = Vt*(p1*bern(-w) - p2*bern(w))/L
    const PetscScalar u = (D.Ec[i2]-D.Ec[i1])/e/Vt, w = (D.Ev[i2]-D.Ev[i1])/e/Vt;
    const PetscScalar bu = bern(u), bmu = bern(-u), bw = bern(w), bmw = bern(-w);
    D.Jn[k] = Vt*(n2*bmu - n1*bu)/L;
    D.Jp[k] = Vt*(p1*bmw - p2*bw)/L;
    const PetscScalar an = (-n2*pd1bern(-u) - n1*pd1bern(u))/L;
    const PetscScalar ap = (-p1*pd1bern(-w) - p2*pd1bern(w))/L;
    PetscScalar * jn = &D.dJn[6*k], * jp = &D.dJp[6*k];
    for(int j=0; j<3; ++j)
    {
      jn[j] = -an*D.dEc[3*i1+j];  jn[3+j] = an*D.dEc[3*i2+j];
      jp[j] = -ap*D.dEv[3*i1+j];  jp[3+j] = ap*D.dEv[3*i2+j];
    }
    jn[1] -= Vt*bu/L;   jn[4] += Vt*bmu/L;
    jp[2] += Vt*bmw/L;  jp[5] -= Vt*bw/L;

    const PetscScalar c = 0.5*(D.eps[i1]+D.eps[i2])*D.edge_area[k]/L;
    if(buffered)
    {
      const PetscInt col[2] = {static_cast<PetscInt>(D.node[i1]->global_offset()), static_cast<PetscInt>(D.node[i2]->global_offset())};
      const PetscScalar v1[2] = {-c, c}, v2[2] = {c, -c};
      if(D.row[i1] >= 0) jac->add_row(D.row[i1], 2, col, v1);
      if(D.row[i2] >= 0) jac->add_row(D.row[i2], 2, col, v2);
      continue;
    }
    const int * s = &D.edge_slot[4*k];
    if(D.row[i1] >= 0) { *AT(s[0]) -= c;  *AT(s[1]) += c; }
    if(D.row[i2] >= 0) { *AT(s[2]) += c;  *AT(s[3]) -= c; }
  }

  // continuity equations in the plain elements, edge by edge; the first Jacobian fixes the nonzero pattern, which has
  // every element's entries, and goes element by element
  const std::vector<double> & area = D.plain_area[highfield];
  for(size_t k=0; k<D.edge_length.size() && D.cs && !buffered; ++k)
  {
    if(area[k] == 0.0) continue;
    const int i1 = D.edge_node[2*k], i2 = D.edge_node[2*k+1];
    const PetscScalar * c1 = &D.mob[D.cs*i1], * c2 = &D.mob[D.cs*i2];
    PetscScalar f[PMIS_Mobility::EDGE_PART], mu[2][2], d[2][2][4];
    const PetscScalar dV = x[D.loc[i1]]-x[D.loc[i2]];
    mob->EdgePart(highfield ? std::abs(dV)/D.edge_length[k] : 0.0, 0.0, f);
    mu[0][0] = mob->ElecMobNode(c1, f, d[0][0]);
    mu[1][0] = mob->HoleMobNode(c1, f, d[1][0]);
    mu[0][1] = mob->ElecMobNode(c2, f, d[0][1]);
    mu[1][1] = mob->HoleMobNode(c2, f, d[1][1]);
    const PetscScalar s = highfield ? 1.0/D.edge_length[k] : 0.0;
    const PetscScalar dEp1 = dV >= 0.0 ? s : -s, dEp2 = dV > 0.0 ? -s : s;

    for(int c=0; c<2; ++c)
    {
      // electrons: +J*area into node 1, -J*area into node 2; holes the other way round
      const PetscScalar A = c == 0 ? area[k] : -area[k];
      const PetscScalar m = 0.5*(mu[c][0]+mu[c][1])*A, h = 0.5*A*(c == 0 ? D.Jn[k] : D.Jp[k]);
      const PetscScalar * dJ = c == 0 ? &D.dJn[6*k] : &D.dJp[6*k];
      const PetscScalar hp = h*(d[c][0][2]+d[c][1][2]);
      const PetscScalar g[6] = { m*dJ[0] + hp*dEp1, m*dJ[1] + h*d[c][0][1], m*dJ[2] + h*d[c][0][0],
                                 m*dJ[3] + hp*dEp2, m*dJ[4] + h*d[c][1][1], m*dJ[5] + h*d[c][1][0] };
      const int * t = &D.plain_slot[8*k+2*c];
      if(D.row[i1] >= 0)
      {
        PetscScalar * v = AT(t[0]), * w = AT(t[1]);
        for(int j=0; j<3; ++j) { v[j] += g[j];  w[j] += g[3+j]; }
      }
      if(D.row[i2] >= 0)
      {
        PetscScalar * v = AT(t[4]), * w = AT(t[5]);
        for(int j=0; j<3; ++j) { v[j] -= g[j];  w[j] -= g[3+j]; }
      }
    }
  }

  // and in the others, element by element
  adtl::AutoDScalar::numdir = 4;
  mt->set_ad_num(adtl::AutoDScalar::numdir);
  const size_t nelem = D.cell.size();
  for(size_t k=0; k<nelem; ++k)
  {
    if(!buffered && D.is_plain(k, highfield)) continue;
    const int v0 = D.vp[k], nv = D.vp[k+1]-v0;
    const int * vertex = &D.vertex[v0];
    const bool iface = highfield && D.iface[k] >= 0;
    const bool channel = highfield && !iface && D.channel[k];
    const bool cached = D.cs && !D.stressed[k];
    const int ni = iface ? D.interfaces[D.iface[k]].loc.size() : 0;

    DDM1Field F;
    F.Ep = F.Et[0] = F.Et[1] = 0.0;
    if(iface) ddm1_fast_interface_field(x, k, F, true);
    PetscScalar E[3] = {0,0,0};
    if(channel)
    {
      const PetscScalar V0 = x[D.loc[vertex[0]]];
      for(int v=1; v<nv; ++v) for(int j=0; j<3; ++j) E[j] -= D.grad[3*(v0+v)+j]*(x[D.loc[vertex[v]]] - V0);
    }

    // element matrix: rows 2*vertex (electrons, holes), columns 3*vertex, then the insulator potentials
    const int nc = 3*nv + ni;
    PetscScalar K[2*MAXV][MAXC];
    for(int a=0; a<2*nv; ++a) std::memset(K[a], 0, nc*sizeof(PetscScalar));

    for(int q=D.ep[k]; q<D.ep[k+1]; ++q)
    {
      const int a = D.ea[q], b = D.eb[q], i1 = vertex[a], i2 = vertex[b];
      const PetscScalar * x1 = x + D.loc[i1], * x2 = x + D.loc[i2];
      PetscScalar dEp1 = 0.0, dEp2 = 0.0;
      if(highfield && !iface)
      {
        const PetscScalar dV = x1[0]-x2[0], g = 1.0/D.elen[q];
        F.Ep = std::abs(dV/D.elen[q]);
        dEp1 = dV >= 0.0 ? g : -g;
        dEp2 = dV >  0.0 ? -g : g;
      }
      if(channel)
      {
        const PetscScalar * dir = &D.edir[3*q];
        const PetscScalar s = dot(E, dir), t[3] = {E[0]-dir[0]*s, E[1]-dir[1]*s, E[2]-dir[2]*s};
        const PetscScalar Et = std::sqrt(dot(t, t)), td = dot(t, dir);
        F.Et[0] = F.Et[1] = Et;
        for(int v=0; v<nv; ++v)
        {
          const PetscScalar * g = &D.grad[3*(v0+v)];
          F.dEt[0][v] = F.dEt[1][v] = Et > 0.0 ? -(dot(t, g) - td*dot(g, dir))/Et : 0.0;
        }
      }

      PetscScalar mu[2][2], d[2][2][4];    // [carrier][end of the edge]
      if(cached)
      {
        const PetscScalar * c1 = &D.mob[D.cs*i1], * c2 = &D.mob[D.cs*i2];
        PetscScalar f[2][PMIS_Mobility::EDGE_PART];
        const PetscScalar * fp = edge_part(mob, F.Ep, F.Et, f);
        mu[0][0] = mob->ElecMobNode(c1, f[0], d[0][0]);
        mu[1][0] = mob->HoleMobNode(c1, fp, d[1][0]);
        mu[0][1] = mob->ElecMobNode(c2, f[0], d[0][1]);
        mu[1][1] = mob->HoleMobNode(c2, fp, d[1][1]);
      }
      else
      {
        mt->mob->set_direction(crystal_direction(*D.node[i1]->root_node(), *D.node[i2]->root_node()));
        mt->mapping(D.node[i1]->root_node(), D.data[i1], SolverSpecify::clock);
        mu[0][0] = full_mobility<true,  true>(mob, x1[2], x1[1], T, F.Ep, F.Et[0], d[0][0]);
        mu[1][0] = full_mobility<false, true>(mob, x1[2], x1[1], T, F.Ep, F.Et[1], d[1][0]);
        mt->mapping(D.node[i2]->root_node(), D.data[i2], SolverSpecify::clock);
        mu[0][1] = full_mobility<true,  true>(mob, x2[2], x2[1], T, F.Ep, F.Et[0], d[0][1]);
        mu[1][1] = full_mobility<false, true>(mob, x2[2], x2[1], T, F.Ep, F.Et[1], d[1][1]);
        mt->mob->set_direction(VectorValue<PetscScalar>());
      }

      const int edge = D.eedge[q];
      const int o1 = D.esign[q] > 0 ? 0 : 3, o2 = 3 - o1;   // the edge's own direction may be the other one
      for(int c=0; c<2; ++c)
      {
        // electrons: +J*area into vertex a, -J*area into vertex b; holes the other way round
        const PetscScalar s  = (c == 0 ? 1.0 : -1.0)*D.esign[q]*D.earea[q];
        const PetscScalar J  = s*(c == 0 ? D.Jn[edge] : D.Jp[edge]);
        const PetscScalar m  = 0.5*(mu[c][0]+mu[c][1])*s;
        const PetscScalar * dJ = c == 0 ? &D.dJn[6*edge] : &D.dJp[6*edge];
        PetscScalar g[MAXC];
        std::memset(g, 0, nc*sizeof(PetscScalar));
        for(int j=0; j<3; ++j) { g[3*a+j] = m*dJ[o1+j];  g[3*b+j] = m*dJ[o2+j]; }
        const PetscScalar h = 0.5*J;
        g[3*a+2] += h*d[c][0][0];  g[3*a+1] += h*d[c][0][1];
        g[3*b+2] += h*d[c][1][0];  g[3*b+1] += h*d[c][1][1];
        const PetscScalar hp = h*(d[c][0][2]+d[c][1][2]), ht = h*(d[c][0][3]+d[c][1][3]);
        if(iface)
        {
          for(int v=0; v<nv; ++v) g[3*v] += hp*F.dEp[v] + ht*F.dEt[c][v];
          for(int v=0; v<ni; ++v) g[3*nv+v] += ht*F.dEt[c][nv+v];
        }
        else
        {
          g[3*a] += hp*dEp1;
          g[3*b] += hp*dEp2;
          if(channel) for(int v=0; v<nv; ++v) g[3*v] += ht*F.dEt[c][v];
        }
        PetscScalar * Ka = K[2*a+c], * Kb = K[2*b+c];
        for(int j=0; j<nc; ++j) { Ka[j] += g[j];  Kb[j] -= g[j]; }
      }
    }

    if(buffered)
    {
      PetscInt col[MAXC];
      for(int v=0; v<nv; ++v) for(int j=0; j<3; ++j) col[3*v+j] = D.node[vertex[v]]->global_offset() + j;
      for(int v=0; v<ni; ++v) col[3*nv+v] = D.interfaces[D.iface[k]].col[v];
      for(int a=0; a<nv; ++a)
        if(D.row[vertex[a]] >= 0)
          for(int c=0; c<2; ++c) jac->add_row(D.row[vertex[a]]+1+c, nc, col, K[2*a+c]);
      continue;
    }

    const int * s = &D.elem_slot[D.sp[k]];
    for(int a=0; a<nv; ++a)
    {
      if(D.row[vertex[a]] < 0) { s += 2*nv; continue; }
      for(int c=0; c<2; ++c)
        for(int b=0; b<nv; ++b, ++s)
        {
          PetscScalar * v = AT(*s);
          const PetscScalar * g = &K[2*a+c][3*b];
          v[0] += g[0];  v[1] += g[1];  v[2] += g[2];
        }
    }
    if(iface)
    {
      const std::vector<int> & slot = D.interfaces[D.iface[k]].slot;
      for(int a=0; a<nv; ++a)
        if(D.row[vertex[a]] >= 0)
          for(int c=0; c<2; ++c)
            for(int b=0; b<ni; ++b) *AT(slot[(2*a+c)*ni+b]) += K[2*a+c][3*nv+b];
    }
  }

  // charge and recombination at the nodes
  adtl::AutoDScalar::numdir = 3;
  mt->set_ad_num(adtl::AutoDScalar::numdir);
  const bool ionization = get_advanced_model()->IncompleteIonization, trap = get_advanced_model()->Trap;
  for(size_t i=0; i<D.node.size(); ++i)
  {
    if(D.row[i] < 0) continue;
    const PetscScalar vol = D.volume[i];
    PetscScalar v[3][3] = {{0,0,0}, {0,0,0}, {0,0,0}};

    const bool generic = D.band.empty() || ionization || trap;
    if(!D.band.empty())
    {
      PetscScalar dR[2];
      recombination(D.band[i], x[D.loc[i]+2], x[D.loc[i]+1], dR);
      v[1][1] = v[2][1] = -dR[1]*vol;
      v[1][2] = v[2][2] = -dR[0]*vol;
    }
    AutoDScalar n(0.0), p(0.0);
    if(generic)
    {
      n = x[D.loc[i]+1];  n.setADValue(1, 1.0);
      p = x[D.loc[i]+2];  p.setADValue(2, 1.0);
      mt->mapping(D.node[i]->root_node(), D.data[i], SolverSpecify::clock);
    }
    if(D.band.empty())
    {
      const AutoDScalar R = - mt->band->Recomb(p, n, T)*vol;
      for(int j=0; j<3; ++j) { v[1][j] += R.getADValue(j);  v[2][j] += R.getADValue(j); }
    }
    v[0][1] -= e*vol;
    v[0][2] += e*vol;
    if(ionization)
    {
      const AutoDScalar q = e*vol*(mt->band->Nd_II(n, T, fermi) - mt->band->Na_II(p, T, fermi));
      for(int j=0; j<3; ++j) v[0][j] += q.getADValue(j);
    }
    if(trap)
    {
      const AutoDScalar ni = mt->band->nie(p, n, T);
      mt->trap->Calculate(true, p, n, ni, T);
      const AutoDScalar q  = mt->trap->ChargeAD(true)*vol;
      const AutoDScalar ge = mt->trap->ElectronTrapRate(true, n, ni, T)*vol;
      const AutoDScalar gh = mt->trap->HoleTrapRate(true, p, ni, T)*vol;
      for(int j=0; j<3; ++j) { v[0][j] += q.getADValue(j);  v[1][j] -= ge.getADValue(j);  v[2][j] -= gh.getADValue(j); }
    }

    const PetscInt row = D.row[i], col[3] = {row, row+1, row+2};
    for(int q=0; q<3; ++q)
    {
      if(buffered) { jac->add_row(row+q, 3, col, v[q]); continue; }
      PetscScalar * m = AT(D.node_slot[3*i+q]);
      for(int j=0; j<3; ++j) m[j] += v[q][j];
    }
  }

  #undef AT
  if(B) MatSeqAIJRestoreArray(B, &vb);
  if(A) MatSeqAIJRestoreArray(A, &va);
  add_value_flag = ADD_VALUES;
  return true;
}
