#ifndef __nonlocal_tunneling_h__
#define __nonlocal_tunneling_h__

#include <map>
#include <vector>

#include "petscvec.h"
#include "genius_common.h"

class SimulationSystem;
class SemiconductorSimulationRegion;
class FVM_Node;
template <typename T> class SparseMatrix;

/**
 * Band-to-band tunneling along a path (MODEL BBT=nonlocal), phonon-assisted: Kane, J. Appl. Phys. 32, 83 (1961), for a band
 * edge of any shape, as in Kao et al., IEEE Trans. Electron Devices 59, 292 (2012).
 *
 * An electron leaves the valence band at a point v, moves at its energy E = Ev(v) against the slope of the valence band and
 * arrives where the conduction band edge has come down to E, at c. Pairs per volume and time at v:
 *
 *   G = C |grad Ev(v)| sqrt(l)/(Iv Ic) exp(-2 S) (fv - fc)
 *   S  = Int kv dx + Int kc dx,   kv = sqrt(2 mv (E - Ev))/hbar up to where it meets kc = sqrt(2 mc (Ec - E))/hbar
 *   Iv = Int dx/kv,  Ic = Int dx/kc,  l: length of the path
 *
 * C makes this A (F/(1 V/cm))^2.5 exp(-B/F) in a uniform field F (Kane, indirect gap). fv and fc are the occupations at the
 * two ends, from the hole quasi-Fermi level at v and the electron one at c: no net tunneling in equilibrium. The hole appears
 * at v and the electron at c, as many of one as of the other.
 *
 * With the density-gradient model the conduction band edge is the higher one of the potential's and the quantum model's, the
 * valence band edge the lower one: confinement keeps electrons and holes away from the band edges, but where the quantum
 * model moves them into the gap, in a barrier, it stands for tunneling itself.
 *
 * Trap-assisted tunneling (MODEL TAT=nonlocal): Shockley-Read-Hall traps at the intrinsic level that exchange electrons and
 * holes not only with the bands at their own place but also, by tunneling, with the bands along such a path. A state at the
 * conduction band edge E = Ec(x) counts for the trap like Nc dE/kT exp(-2 S) states at its own place, S = Int sqrt(2 m
 * (Ec - E))/hbar dx from the trap to x, with the occupation at x. The steady state of the trap gives the rates; the carriers
 * leave and arrive at x. With flat quasi-Fermi levels and a uniform field this is the model of Hurkx, Klaassen and Knuvers,
 * IEEE Trans. Electron Devices 39, 331 (1992), TAT=hurkx. That one takes the carriers from the place of the trap, where at
 * low temperatures there are none.
 *
 * 2D only. The points v (and traps) are three per triangle (quadrilaterals are cut in two). A path is a straight line; the
 * surface of the region reflects it. Every processor holds the triangles and the band edges of the whole region, because paths
 * cross from one processor's part to another's.
 */
class NonlocalTunneling
{
public:

  /// position of the unknowns at a node
  enum Layout { DDML1, DG };

  NonlocalTunneling(const SimulationSystem & system, Layout layout);
  ~NonlocalTunneling();

  /// @return true if a region asks for one of the models
  static bool on(const SimulationSystem & system);

  /// adds the generation to the continuity equations
  void function(const PetscScalar * x, Vec r);

  /// adds its derivatives; terms that change the rate of the strongest path by less than 1e-9 are left out
  void jacobian(const PetscScalar * x, SparseMatrix<PetscScalar> * jac);

  /**
   * adds what the van Dort shifts of the band edges change (DDML1): \p shifts, derivative of the shift (eV) of a node to the
   * potentials, by global column. For the AC solver; Newton's iteration keeps the shifts constant.
   */
  void shift_jacobian(const PetscScalar * x, const std::map<const FVM_Node *, std::map<PetscInt, double> > & shifts,
                      SparseMatrix<PetscScalar> * jac);

private:

  class Walker;

  struct Triangle
  {
    int node[3];
    int next[3];              // the triangle beyond the edge opposite to node i, -1: surface
    double gx[3], gy[3];      // gradients of the barycentric coordinates
    double area;
    int owner;
  };

  /// band edges and quasi-Fermi levels at a node. dn, dp: derivative of Efn to n, of Efp to p; quantum_c, quantum_v: the
  /// band edge is the one of the density-gradient model
  struct Levels { double Ec, Ev, Efn, Efp, dn, dp; bool quantum_c, quantum_v; };

  /// one semiconductor region
  struct Part
  {
    const SemiconductorSimulationRegion * region;
    std::vector<double> x, y;
    std::vector<PetscInt> offset;                                        // global offset of the node's unknowns
    std::vector< std::pair<int, const FVM_Node *> > own;                 // nodes of this processor
    std::vector<Triangle> triangles;
    std::vector<Levels> levels;
    double Ec_min;
    bool on[2];                                                          // band-to-band, trap-assisted
    double strongest[2];                                                 // largest Path::pairs of the last function()
    double C, kv, kc, kT, mv, mc;                                        // kv, kc: wave number at 1 unit of energy
    double kt;                                                           // the same for the mass of trap-assisted tunneling
    std::vector<double> Nc, Nv, taun, taup;                              // of the nodes
    unsigned int psi, n, p, Eqc, Eqv;                                    // offsets of the unknowns, invalid_uint: none
  };

  /// derivative to the levels of a node; a node may have several terms
  struct Term { int node; double Ec, Ev, Efn, Efp; };
  typedef std::vector<Term> Gradient;
  typedef std::vector< std::pair<int, double> > Weights;

  /// what one point v generates: pairs per time, the part of the holes and of the electrons at each node
  struct Path
  {
    double rate, pairs;                                                  // pairs: without the occupations
    Weights holes, electrons;
    // derivatives: of the rate, of the end of the path between two mesh lines, and of the electrons' weights to that end
    Gradient d_rate, d_end;
    Weights d_electrons;
  };

  /// derivatives of what one point v gives to the nodes: electrons (0) and holes (1), rows x columns
  struct Block
  {
    std::vector<int> rows[2], columns;                                   // nodes, each once
    std::vector<Term> values[2];
    std::vector<int> slot[3];                                            // node -> place in rows[0], rows[1], columns, or -1
    void clear(size_t n_node);
    int place(int which, int node);
    Term & at(int s, int row, int column) { return values[s][row*columns.size() + column]; }
  };

  std::vector<Part> _parts;
  Layout _layout;

  void _build(const SemiconductorSimulationRegion * region);
  void _levels(Part & part, const PetscScalar * x) const;
  bool _walk(const Part & part, const Triangle & t, int point, double turn, bool derivative, Path & path) const;

  /// a trap: the path of one carrier (0: electrons, 1: holes), turned by an angle; then the rates of both. Path::electrons and
  /// holes hold the generation itself, rate is 1
  struct Branch;
  bool _trace(const Part & part, const Triangle & t, int point, int carrier, double turn, Branch & branch) const;
  bool _trap(const Part & part, const Triangle & t, int point, const Branch & electrons, const Branch & holes, Path & path, Block * block) const;

  /// model 0: _walk, model 1: _trap
  bool _path(const Part & part, const Triangle & t, int point, int model, Path & path) const;

  bool _block(const Part & part, const Triangle & t, int point, int model, Path & path, Block & block) const;
  bool _walk_block(const Part & part, const Triangle & t, int point, Path & path, Block & block) const;

  /// GENIUS_NONLOCAL_BBT=check: these derivatives against differences, path by path; writes the largest error
  void _check(Part & part, int model) const;
};

#endif
