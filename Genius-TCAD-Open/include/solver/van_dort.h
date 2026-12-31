#ifndef __van_dort_h__
#define __van_dort_h__

// State of the van Dort quantum shift (Open_TCAD addition), see ddm_solver.cc

#include <vector>
#include <map>

#include "petscvec.h"
#include "elem.h"
#include "fvm_node_info.h"

class SimulationSystem;

struct DDMVanDortState
{
  // sa/sb: mesh node ids of the nearest interface side point (the side may live on another processor)
  struct Node { FVM_Node * node; unsigned int sa; unsigned int sb; double t; double G; double base_c; double base_v; double shift; };
  // faces of the elements this processor owns (their field is computed here)
  struct Face { const Elem * elem; double n[3]; double w; std::vector<FVM_Node *> fnodes; };
  // every processor's faces, same order on all processors (2026-12-17, MPI): weight and node ids
  struct GFace { double w; std::vector<unsigned int> ids; };
  bool on; bool lsq; int strict; double beta, lambda, tol, e0, kT; int maxit; double where_x, where_y;
  unsigned int unconverged, solves;
  std::vector<Node> nodes;
  std::vector<Face> faces;
  std::vector<GFace> gfaces;
  // converged shifts of the last three DC sweep points (s.nodes order), newest first (2026-12-17)
  std::vector<double> hist[3];
  unsigned int n_hist = 0;
  // [begin, end) of each region's own sides in faces; gfaces holds the regions in the same order, each region's
  // sides gathered over all processors, so update must gather En region by region too (2026-12-17, audit G0.1)
  std::vector<std::pair<unsigned int, unsigned int> > franges;
  std::vector<FVM_Node *> surf;
  DDMVanDortState(): on(false), lsq(false), strict(0), beta(4.1e-8), lambda(2.5e-7), tol(1e-3), e0(1e2), kT(0.025852), maxit(8),
    where_x(0), where_y(0), unconverged(0), solves(0) {}
};

/**
 * the shifts outside the DC solvers: the AC solver needs them, and their derivative
 */
namespace VanDort
{
  /**
   * puts the shifts of the last DC solution back into the band offsets; 0 when van Dort is off.
   * \p x holds the solution (potential first at every node), \p lx is a work vector
   */
  DDMVanDortState * begin(SimulationSystem & system, Vec x, Vec lx, VecScatter scatter);

  /**
   * sets the band offsets of node \p k to those of the given shift (eV); s.nodes[k].shift is not changed
   */
  void offset(DDMVanDortState & s, unsigned int k, double shift);

  /**
   * derivative of every shift (eV) to the solution, by global column.
   * @return false for GENIUS_VANDORT_FIELD=lsq, which has none
   */
  bool derivative(const DDMVanDortState & s, const PetscScalar * lxx, std::vector<std::map<PetscInt, double> > & D);

  /**
   * takes the shifts out of the band offsets again
   */
  void end(DDMVanDortState * s);
}

#endif
