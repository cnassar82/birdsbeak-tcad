#ifndef __ddmac_utils_h__
#define __ddmac_utils_h__

// Parts shared by the boundary conditions of the AC solver (Open_TCAD addition, 2026-12-31)

#include <complex>

#include "petscmat.h"
#include "genius_common.h"

class SimulationRegion;
class SemiconductorSimulationRegion;
class FVM_Node;

namespace DDMAC
{
  /**
   * A(row,col) += c for the complex equation \p row and unknown \p col, each stored as a real and an imaginary part
   */
  void add(Mat A, PetscInt row_re, PetscInt row_im, PetscInt col_re, PetscInt col_im, std::complex<PetscScalar> c);

  /**
   * A(row,:) += c * J(src,:), the whole row: with field-dependent mobility the flux out of a node depends on all
   * nodes of the surrounding elements, not only on those at the other end of an edge
   */
  void add_row(Mat J, PetscInt src_re, PetscInt src_im, Mat A, PetscInt row_re, PetscInt row_im, std::complex<PetscScalar> c);

  /**
   * A(row,:) += c * (electric flux out of the control volume of \p node in \p region), the flux of Poisson's equation.
   * Times j*omega it is the displacement current
   */
  void add_electric_flux(Mat A, PetscInt row_re, PetscInt row_im, const SimulationRegion * region, const FVM_Node * node, std::complex<PetscScalar> c);

  /**
   * the same flux for the solution \p lxx
   */
  std::complex<PetscScalar> electric_flux(const PetscScalar * lxx, const SimulationRegion * region, const FVM_Node * node);

  /**
   * what the traps at \p node add to Poisson's, the continuity and the temperature equations at the angular frequency \p omega,
   * beyond their quasi-static response in the DC Jacobian. \p size is the volume (bulk) or area (interface).
   * The equations are those of \p row_node in \p row_region (at a homojunction another region's), if given
   */
  void add_trap_response(Mat A, const SemiconductorSimulationRegion * region, const FVM_Node * node, bool bulk,
                         PetscScalar size, PetscScalar T_external, PetscScalar omega,
                         const SimulationRegion * row_region=0, const FVM_Node * row_node=0);

  /**
   * recombination at the surface \p node lies on, as in the DC boundary conditions: \p heat: with its terms in the equations of the
   * temperatures (at insulators; the free surface of a device has none)
   */
  void add_surface_recombination(Mat A, const SemiconductorSimulationRegion * region, const FVM_Node * node, PetscScalar T_external, bool heat);
}

#endif
