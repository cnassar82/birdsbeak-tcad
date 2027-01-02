// Parts shared by the boundary conditions of the AC solver (Open_TCAD addition, 2026-12-31)

#include <vector>

#include "semiconductor_region.h"
#include "petsc_utils.h"
#include "solver_specify.h"
#include "ddm_ac/ddmac_utils.h"

using PhysicalUnit::kb;

void DDMAC::add(Mat A, PetscInt row_re, PetscInt row_im, PetscInt col_re, PetscInt col_im, std::complex<PetscScalar> c)
{
  MatSetValue(A, row_re, col_re,  c.real(), ADD_VALUES);
  MatSetValue(A, row_re, col_im, -c.imag(), ADD_VALUES);
  MatSetValue(A, row_im, col_re,  c.imag(), ADD_VALUES);
  MatSetValue(A, row_im, col_im,  c.real(), ADD_VALUES);
}


void DDMAC::add_row(Mat J, PetscInt src_re, PetscInt src_im, Mat A, PetscInt row_re, PetscInt row_im, std::complex<PetscScalar> c)
{
  PetscUtils::MatAddRowToMat(J, src_re, A, row_re,  c.real());
  PetscUtils::MatAddRowToMat(J, src_im, A, row_im,  c.real());
  if( c.imag() == 0.0 ) return;
  PetscUtils::MatAddRowToMat(J, src_im, A, row_re, -c.imag());
  PetscUtils::MatAddRowToMat(J, src_re, A, row_im,  c.imag());
}


/// flux from node to its neighbour for 1 V between them
static PetscScalar coupling(const FVM_Node * node, const FVM_Node * nb)
{
  const PetscScalar eps = 0.5*(node->node_data()->eps() + nb->node_data()->eps());
  return eps*node->cv_surface_area(nb)/node->distance(nb);
}


void DDMAC::add_electric_flux(Mat A, PetscInt row_re, PetscInt row_im, const SimulationRegion * region, const FVM_Node * node, std::complex<PetscScalar> c)
{
  const PetscInt psi = region->ebm_variable_offset(POTENTIAL), im = region->ebm_n_variables();
  const PetscInt col = node->global_offset() + psi;
  FVM_Node::fvm_neighbor_node_iterator it = node->neighbor_node_begin();
  for(; it != node->neighbor_node_end(); ++it)
  {
    const FVM_Node * nb = (*it).first;
    const std::complex<PetscScalar> d = c*coupling(node, nb);
    const PetscInt nb_col = nb->global_offset() + psi;
    add(A, row_re, row_im, col, col+im, d);
    add(A, row_re, row_im, nb_col, nb_col+im, -d);
  }
}


std::complex<PetscScalar> DDMAC::electric_flux(const PetscScalar * lxx, const SimulationRegion * region, const FVM_Node * node)
{
  const unsigned int psi = region->ebm_variable_offset(POTENTIAL), im = region->ebm_n_variables();
  const PetscScalar * V = lxx + node->local_offset() + psi;
  std::complex<PetscScalar> flux(0.0, 0.0);
  FVM_Node::fvm_neighbor_node_iterator it = node->neighbor_node_begin();
  for(; it != node->neighbor_node_end(); ++it)
  {
    const PetscScalar * Vn = lxx + (*it).first->local_offset() + psi;
    flux += coupling(node, (*it).first)*std::complex<PetscScalar>(V[0]-Vn[0], V[im]-Vn[im]);
  }
  return flux;
}


/// the state of a node as AD numbers, in the order of the region's variables
struct NodeState
{
  AutoDScalar n, p, T, Tn, Tp;
};

static NodeState ad_state(const SemiconductorSimulationRegion * region, const FVM_Node * node, PetscScalar T_external)
{
  const unsigned int n_var = region->ebm_n_variables();
  adtl::AutoDScalar::numdir = n_var;
  region->material()->set_ad_num(n_var);
  const FVM_NodeData * node_data = node->node_data();
  const AdvancedModel * model = region->get_advanced_model();
  region->material()->mapping(node->root_node(), node_data, SolverSpecify::clock);
  NodeState s;
  s.n = node_data->n();  s.n.setADValue(region->ebm_variable_offset(ELECTRON), 1.0);
  s.p = node_data->p();  s.p.setADValue(region->ebm_variable_offset(HOLE), 1.0);
  s.T = T_external;  s.Tn = T_external;  s.Tp = T_external;
  if( model->enable_Tl() )
  {
    s.T = node_data->T();
    s.T.setADValue(region->ebm_variable_offset(TEMPERATURE), 1.0);
  }
  if( model->enable_Tn() )
  {
    AutoDScalar nTn = node_data->n()*node_data->Tn();
    nTn.setADValue(region->ebm_variable_offset(E_TEMP), 1.0);
    s.Tn = nTn/s.n;
  }
  if( model->enable_Tp() )
  {
    AutoDScalar pTp = node_data->p()*node_data->Tp();
    pTp.setADValue(region->ebm_variable_offset(H_TEMP), 1.0);
    s.Tp = pTp/s.p;
  }
  return s;
}


void DDMAC::add_surface_recombination(Mat A, const SemiconductorSimulationRegion * region, const FVM_Node * node, PetscScalar T_external, bool heat)
{
  const NodeState s = ad_state(region, node, T_external);
  const unsigned int n_var = region->ebm_n_variables();
  const AdvancedModel * model = region->get_advanced_model();
  const AutoDScalar G = - region->material()->band->R_Surf(s.p, s.n, s.T)*node->outside_boundary_surface_area();

  std::vector< std::pair<SolutionVariable, AutoDScalar> > equation;
  equation.push_back(std::make_pair(ELECTRON, G));
  equation.push_back(std::make_pair(HOLE, G));
  if( heat && model->enable_Tn() ) equation.push_back(std::make_pair(E_TEMP, AutoDScalar(1.5*kb*s.Tn*G)));
  if( heat && model->enable_Tp() ) equation.push_back(std::make_pair(H_TEMP, AutoDScalar(1.5*kb*s.Tp*G)));
  if( heat && model->enable_Tl() )
    equation.push_back(std::make_pair(TEMPERATURE, AutoDScalar(-G*(region->material()->band->Eg(s.T) + 1.5*kb*s.Tn + 1.5*kb*s.Tp))));

  const PetscInt re = node->global_offset(), im = re + n_var;
  for(size_t q=0; q<equation.size(); ++q)
  {
    const PetscInt row = region->ebm_variable_offset(equation[q].first);
    for(unsigned int v=0; v<n_var; ++v)
      if( equation[q].second.getADValue(v) != 0.0 ) add(A, re+row, im+row, re+v, im+v, equation[q].second.getADValue(v));
  }
}


void DDMAC::add_trap_response(Mat A, const SemiconductorSimulationRegion * region, const FVM_Node * node, bool bulk,
                              PetscScalar size, PetscScalar T_external, PetscScalar omega,
                              const SimulationRegion * row_region, const FVM_Node * row_node)
{
  Material::MaterialSemiconductor * mt = region->material();
  const AdvancedModel * model = region->get_advanced_model();
  const unsigned int n_var = region->ebm_n_variables();
  const NodeState s = ad_state(region, node, T_external);
  const AutoDScalar ni = mt->band->nie(s.p, s.n, s.T);
  mt->trap->Calculate(bulk, s.p, s.n, ni, s.T);

  const PetscScalar T = s.T.getValue(), Tn = s.Tn.getValue(), Tp = s.Tp.getValue();
  const PetscScalar Eg = mt->band->Eg(T), dEi = 0.5*kb*T*std::log(mt->band->Nc(T)/mt->band->Nv(T));
  std::vector<std::complex<PetscScalar> > charge(n_var), electron(n_var), hole(n_var), heat(n_var);
  if( !mt->trap->Dynamic(bulk, s.p.getValue(), s.n.getValue(), ni.getValue(), Tp, Tn, T, 0.5*Eg + dEi, 0.5*Eg - dEi, omega, n_var,
                         &charge[0], &electron[0], &hole[0], &heat[0]) ) return;

  // what each equation gains: the charge, the lost carriers, the energy they take out of their gas, and the heat of the lattice
  struct Equation { SolutionVariable variable; const std::vector<std::complex<PetscScalar> > * source; PetscScalar factor; bool on; };
  const Equation equation[6] = { {POTENTIAL, &charge, 1.0, true}, {ELECTRON, &electron, -1.0, true}, {HOLE, &hole, -1.0, true},
                                 {E_TEMP, &electron, -1.5*kb*Tn, model->enable_Tn()}, {H_TEMP, &hole, -1.5*kb*Tp, model->enable_Tp()},
                                 {TEMPERATURE, &heat, 1.0, model->enable_Tl()} };
  const PetscInt re = node->global_offset(), im = re + n_var;
  if( !row_region || !row_node ) { row_region = region; row_node = node; }
  for(int q=0; q<6; ++q)
  {
    const unsigned int offset = row_region->ebm_variable_offset(equation[q].variable);
    if( !equation[q].on || offset == invalid_uint ) continue;
    const PetscInt row = row_node->global_offset() + offset;
    for(unsigned int v=0; v<n_var; ++v)
      add(A, row, row + row_region->ebm_n_variables(), re+v, im+v, (*equation[q].source)[v]*(equation[q].factor*size));
  }
}
