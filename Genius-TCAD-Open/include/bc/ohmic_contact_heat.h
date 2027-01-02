#ifndef __ohmic_contact_heat_h__
#define __ohmic_contact_heat_h__

#include <map>
#include <vector>

#include "enum_solution.h"
#include "fvm_node_info.h"
#include "petscmat.h"
#include "petscvec.h"
#include "physical_unit.h"
#include "simulation_region.h"
#include "sparse_matrix.h"

/**
 * Heat that carriers leave at an ohmic contact. An electron that arrives gives the lattice its energy above the Fermi level
 * of the contact, Ec-Ef+3/2kT, and a hole Ef-Ev+3/2kT; one that starts there takes it. In a forward junction with a contact
 * near by this is nearly all the heat: the minority carriers recombine at the contact. With J*E and R*(Eg+3kT) in the
 * semiconductor the heat of the whole device is then the electrical power I*V.
 *
 * A carrier with an energy equation of its own brings its kinetic energy with the energy flux. The contact sets the
 * temperature of that carrier, so what arrives in its energy equation goes to the lattice.
 *
 * The rows of a contact node hold the arriving carriers before the contact clears them: read them in the preprocess step,
 * add the heat afterwards.
 */
class OhmicContactHeat
{
public:

  /// where the variables of a node are; -1: not solved
  struct Layout
  {
    int n_var, psi, n, p, Tl, Tn, Tp;

    static Layout ddm2()
    { Layout l = {4, 0, 1, 2, 3, -1, -1}; return l; }

    static Layout ebm3(const SimulationRegion * region)
    {
      const AdvancedModel * model = region->get_advanced_model();
      Layout l = { static_cast<int>(region->ebm_n_variables()), static_cast<int>(region->ebm_variable_offset(POTENTIAL)),
                   static_cast<int>(region->ebm_variable_offset(ELECTRON)), static_cast<int>(region->ebm_variable_offset(HOLE)),
                   model->enable_Tl() ? static_cast<int>(region->ebm_variable_offset(TEMPERATURE)) : -1,
                   model->enable_Tn() ? static_cast<int>(region->ebm_variable_offset(E_TEMP)) : -1,
                   model->enable_Tp() ? static_cast<int>(region->ebm_variable_offset(H_TEMP)) : -1 };
      return l;
    }
  };

  /// energy that an electron and a hole leave at the contact
  struct Energy
  {
    PetscScalar n, p;
    Energy(const Layout & l, PetscScalar V, PetscScalar Ve, PetscScalar T, PetscScalar affinity, PetscScalar Eg)
    {
      const PetscScalar Ec_Ef = PhysicalUnit::e*(Ve - V) - affinity;
      n =  Ec_Ef      + (l.Tn < 0 ? 1.5*PhysicalUnit::kb*T : 0.0);
      p = -Ec_Ef + Eg + (l.Tp < 0 ? 1.5*PhysicalUnit::kb*T : 0.0);
    }
  };

  /// electrons and holes that arrive at a contact node per time, in the last function evaluation
  struct Flow
  {
    PetscScalar n, p;
    Flow() : n(0), p(0) {}
  };

  Flow flow(const FVM_Node * node) const
  {
    std::map<const FVM_Node *, Flow>::const_iterator it = _flow.find(node);
    return it == _flow.end() ? Flow() : it->second;
  }

  void clear_function() { _flow.clear(); _row.clear(); _heat.clear(); }

  /// function, before the rows of the contact are cleared
  void read_function(const FVM_Node * node, const Layout & l, const Energy & energy, Vec f)
  {
    if( l.Tl < 0 ) return;
    const PetscInt base = node->global_offset();
    PetscInt    ix[4] = {base + l.n, base + l.p, 0, 0};
    PetscScalar r[4]  = {0, 0, 0, 0};
    PetscInt    m = 2;
    if( l.Tn >= 0 ) ix[m++] = base + l.Tn;
    if( l.Tp >= 0 ) ix[m++] = base + l.Tp;
    VecGetValues(f, m, ix, r);
    Flow & flow = _flow[node];
    flow.n = r[0]; flow.p = r[1];
    _row.push_back(base + l.Tl);
    _heat.push_back(r[0]*energy.n + r[1]*energy.p + r[2] + r[3]);
  }

  void add_function(std::vector<PetscInt> & iy, std::vector<PetscScalar> & y) const
  {
    iy.insert(iy.end(), _row.begin(), _row.end());
    y.insert(y.end(), _heat.begin(), _heat.end());
  }

  void clear_jacobian() { _jac_row.clear(); _jac_col.clear(); _jac_value.clear(); }

  /// Jacobian, before the rows of the contact are cleared. \p dEg_dT is the change of the band gap with temperature
  void read_jacobian(const FVM_Node * node, const Layout & l, const Energy & energy, PetscScalar dEg_dT, PetscInt electrode, SparseMatrix<PetscScalar> * jac)
  {
    if( l.Tl < 0 ) return;
    read_block(node, node, l, energy, jac);

    const Flow in = flow(node);
    std::vector<PetscInt>    col(3);
    std::vector<PetscScalar> value(3);
    col[0] = node->global_offset() + l.psi; value[0] = -PhysicalUnit::e*(in.n - in.p);
    col[1] = node->global_offset() + l.Tl;  value[1] = temperature_slope(l, in, dEg_dT);
    col[2] = electrode;                     value[2] = -value[0];
    push(node->global_offset() + l.Tl, col, value);

    FVM_Node::fvm_neighbor_node_iterator nb_it = node->neighbor_node_begin();
    for(; nb_it != node->neighbor_node_end(); ++nb_it)
      read_block(node, (*nb_it).first, l, energy, jac);
  }

  void add_jacobian(SparseMatrix<PetscScalar> * jac) const
  {
    for(unsigned int i=0; i<_jac_row.size(); ++i)
      jac->add_row( _jac_row[i], _jac_col[i].size(), &(_jac_col[i])[0], &(_jac_value[i])[0] );
  }

  /// d(heat)/dT of the contact node at fixed arriving carriers
  static PetscScalar temperature_slope(const Layout & l, const Flow & in, PetscScalar dEg_dT)
  { return (l.Tn < 0 ? 1.5*PhysicalUnit::kb*in.n : 0.0) + (l.Tp < 0 ? 1.5*PhysicalUnit::kb*in.p : 0.0) + dEg_dT*in.p; }

private:

  void push(PetscInt row, const std::vector<PetscInt> & col, const std::vector<PetscScalar> & value)
  { _jac_row.push_back(row); _jac_col.push_back(col); _jac_value.push_back(value); }

  void read_block(const FVM_Node * node, const FVM_Node * other, const Layout & l, const Energy & energy, SparseMatrix<PetscScalar> * jac)
  {
    std::vector<PetscInt>    col(l.n_var);
    std::vector<PetscScalar> a(l.n_var), value(l.n_var, 0.0);
    for(int k=0; k<l.n_var; ++k) col[k] = other->global_offset() + k;
    const int         source[4] = {l.n, l.p, l.Tn, l.Tp};
    const PetscScalar weight[4] = {energy.n, energy.p, 1.0, 1.0};
    for(int s=0; s<4; ++s)
    {
      if( source[s] < 0 ) continue;
      jac->get_row( node->global_offset() + source[s], l.n_var, &col[0], &a[0] );
      for(int k=0; k<l.n_var; ++k) value[k] += weight[s]*a[k];
    }
    push(node->global_offset() + l.Tl, col, value);
  }

  std::map<const FVM_Node *, Flow>        _flow;
  std::vector<PetscInt>                   _row;
  std::vector<PetscScalar>                _heat;
  std::vector<PetscInt>                   _jac_row;
  std::vector< std::vector<PetscInt> >    _jac_col;
  std::vector< std::vector<PetscScalar> > _jac_value;
};

#endif
