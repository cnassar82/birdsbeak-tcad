// Parts shared by the boundary conditions of the AC solver (Open_TCAD addition, 2026-12-31)

#include <vector>

#include "semiconductor_region.h"
#include "petsc_utils.h"
#include "solver_specify.h"
#include "ddm_ac/ddmac_utils.h"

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


/// carrier densities and temperature as AD numbers, in the order of the region's variables
static void ad_variables(const SemiconductorSimulationRegion * region, const FVM_Node * node, PetscScalar T_external,
                         AutoDScalar & n, AutoDScalar & p, AutoDScalar & T)
{
  const FVM_NodeData * node_data = node->node_data();
  region->material()->mapping(node->root_node(), node_data, SolverSpecify::clock);
  n = node_data->n();  n.setADValue(region->ebm_variable_offset(ELECTRON), 1.0);
  p = node_data->p();  p.setADValue(region->ebm_variable_offset(HOLE), 1.0);
  T = T_external;
  if( !region->get_advanced_model()->enable_Tl() ) return;
  T = node_data->T();
  T.setADValue(region->ebm_variable_offset(TEMPERATURE), 1.0);
}


void DDMAC::add_surface_recombination(Mat A, const SemiconductorSimulationRegion * region, const FVM_Node * node, PetscScalar T_external)
{
  const unsigned int n_var = region->ebm_n_variables();
  adtl::AutoDScalar::numdir = n_var;
  region->material()->set_ad_num(n_var);
  AutoDScalar n, p, T;
  ad_variables(region, node, T_external, n, p, T);
  const AutoDScalar G = - region->material()->band->R_Surf(p, n, T)*node->outside_boundary_surface_area();
  const PetscInt re = node->global_offset(), im = re + n_var;
  const PetscInt row[2] = { (PetscInt)region->ebm_variable_offset(ELECTRON), (PetscInt)region->ebm_variable_offset(HOLE) };
  for(unsigned int v=0; v<n_var; ++v)
    if( G.getADValue(v) != 0.0 )
      for(int i=0; i<2; ++i) add(A, re+row[i], im+row[i], re+v, im+v, G.getADValue(v));
}


void DDMAC::add_trap_response(Mat A, const SemiconductorSimulationRegion * region, const FVM_Node * node, bool bulk,
                              PetscScalar size, PetscScalar T_external, PetscScalar omega,
                              const SimulationRegion * row_region, const FVM_Node * row_node)
{
  Material::MaterialSemiconductor * mt = region->material();
  const unsigned int n_var = region->ebm_n_variables();

  adtl::AutoDScalar::numdir = n_var;
  mt->set_ad_num(n_var);
  AutoDScalar n, p, T;
  ad_variables(region, node, T_external, n, p, T);
  const AutoDScalar ni = mt->band->nie(p, n, T);
  mt->trap->Calculate(bulk, p, n, ni, T);

  std::vector<std::complex<PetscScalar> > charge(n_var), electron(n_var), hole(n_var);
  if( !mt->trap->Dynamic(bulk, p.getValue(), n.getValue(), ni.getValue(), T.getValue(), omega, n_var, &charge[0], &electron[0], &hole[0]) ) return;

  const PetscInt re = node->global_offset(), im = re + n_var;
  if( !row_region || !row_node ) { row_region = region; row_node = node; }
  const SolutionVariable equation[3] = { POTENTIAL, ELECTRON, HOLE };
  const std::vector<std::complex<PetscScalar> > * source[3] = { &charge, &electron, &hole };
  for(int q=0; q<3; ++q)
  {
    const PetscInt row = row_node->global_offset() + row_region->ebm_variable_offset(equation[q]);
    for(unsigned int v=0; v<n_var; ++v)
      add(A, row, row + row_region->ebm_n_variables(), re+v, im+v, (*source[q])[v]*(q ? -size : size));
  }
}
