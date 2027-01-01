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

#include <iomanip>
#include "petsc_matrix.h"
#include "parallel.h"
#include "van_dort.h"
#include "nonlocal_tunneling.h"
#include "ddm_solver.h"
#include "semiconductor_region.h"
#include "ddm_solver.h"
#include "ddm_ac/ddm_ac.h"
#include "ddm_ac/ddmac_utils.h"
#include "insulator_displacement.h"
#include "parallel.h"
#include "mathfunc.h"  // for PI


using PhysicalUnit::kb;
using PhysicalUnit::e;
using PhysicalUnit::cm;
using PhysicalUnit::K;



/**
 * free all the contex
 */
DDMACSolver::~DDMACSolver()
{
  FVM_Node::set_solver_index(0);
  BoundaryCondition::set_solver_index(0);
}


// MatCopy with a different pattern scales the target first, and PETSc (3.2x) refuses that for a
// matrix that was never assembled ("Not for unassembled matrix"; every ACSWEEP aborted, 2026-12-30)
static void copy_matrix(Mat from, Mat to)
{
  PetscBool assembled;
  MatAssembled(to, &assembled);
  if( !assembled )
  {
    MatAssemblyBegin(to, MAT_FINAL_ASSEMBLY);
    MatAssemblyEnd(to, MAT_FINAL_ASSEMBLY);
  }
  MatCopy(from, to, DIFFERENT_NONZERO_PATTERN);
}


/*------------------------------------------------------------------
 * create linear solver contex and adjust some parameters
 */
int DDMACSolver::create_solver()
{
  int ierr=0;

  MESSAGE<< '\n' << "AC Small Signal Solver init..." << std::endl;
  RECORD();


  if( SolverSpecify::Electrode_ACScan.empty() )
  {
    MESSAGE<<"ERROR: You must specify one electrode for AC scan."<<std::endl; RECORD();
    genius_error();
  }

  if( SolverSpecify::FMultiple <= 1.0 && SolverSpecify::FStart < SolverSpecify::FStop )
  {
    MESSAGE<<"ERROR: F.Multiple of an AC sweep must be larger than 1."<<std::endl; RECORD();
    genius_error();
  }

  // the quantum potential of a density-gradient solution (QDDM) has no small-signal equation here
  for(unsigned int n=0; n<_system.n_regions(); n++)
  {
    const SimulationRegion * region = _system.region(n);
    if( region->type() != SemiconductorRegion ) continue;
    if( !region->get_advanced_model()->QNEnabled && !region->get_advanced_model()->QPEnabled ) continue;
    MESSAGE<<"ERROR: Region "<<region->name()<<": the AC solver does not work with the density gradient (DG.Elec, DG.Hole). "
           <<"The van Dort correction (GENIUS_VANDORT=1) works."<<std::endl; RECORD();
    genius_error();
  }

  // set ac variables for each region
  set_variables();

  set_solver_index(3);

  set_linear_solver_type    ( SolverSpecify::LS );
  set_preconditioner_type   ( SolverSpecify::PC );

  // must setup linear contex here!
  setup_linear_data();

  // rtol    - the relative convergence tolerance (relative decrease in the residual norm)
  // abstol  - the absolute convergence tolerance (absolute size of the residual norm)
  KSPSetTolerances ( ksp, 1e-15, SolverSpecify::ksp_atol, PETSC_DEFAULT, std::max ( 50, static_cast<int> ( n_global_dofs/10 ) ) );

  // user can do further adjusment from command line
  KSPSetFromOptions ( ksp );

  // set extra 2 vecs we needed here
  ierr = VecDuplicate ( x, &s );  genius_assert ( !ierr );
  ierr = VecDuplicate ( lx, &ls );  genius_assert ( !ierr );

  // extra matrix for store Jacobian
  ierr = MatCreate ( PETSC_COMM_WORLD, &J_ );  genius_assert ( !ierr );
  ierr = MatSetSizes ( J_, n_local_dofs, n_local_dofs, n_global_dofs, n_global_dofs );genius_assert ( !ierr );
  if ( Genius::n_processors() >1 )
  {
    ierr = MatSetType ( J_, MATMPIAIJ );  genius_assert ( !ierr );
    ierr = MatMPIAIJSetPreallocation ( J_, 0, n_nz.data(), 0, n_oz.data() );  genius_assert ( !ierr );
  }
  else
  {
    ierr = MatSetType ( J_, MATSEQAIJ );    genius_assert ( !ierr );
    // alloc memory for sequence matrix here
    ierr = MatSeqAIJSetPreallocation ( J_, 0, n_nz.data() );    genius_assert ( !ierr );
  }
  // we have to set this flag since preallocation is not exact
  ierr = MatSetOption(J_, MAT_NEW_NONZERO_LOCATIONS, PETSC_TRUE); genius_assert(!ierr);
  // preallocation is an estimate (exact in serial, not in parallel): allow new nonzeros
  ierr = MatSetOption(J_, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE); genius_assert(!ierr);


  // extra matrix for store A
  ierr = MatCreate ( PETSC_COMM_WORLD, &A_ );  genius_assert ( !ierr );
  ierr = MatSetSizes ( A_, n_local_dofs, n_local_dofs, n_global_dofs, n_global_dofs );genius_assert ( !ierr );
  if ( Genius::n_processors() >1 )
  {
    ierr = MatSetType ( A_, MATMPIAIJ );  genius_assert ( !ierr );
    ierr = MatMPIAIJSetPreallocation ( A_, 0, n_nz.data(), 0, n_oz.data() );  genius_assert ( !ierr );
  }
  else
  {
    ierr = MatSetType ( A_, MATSEQAIJ );    genius_assert ( !ierr );
    // alloc memory for sequence matrix here
    ierr = MatSeqAIJSetPreallocation ( A_, 0, n_nz.data() );    genius_assert ( !ierr );
  }
  // we have to set this flag since preallocation is not exact
  ierr = MatSetOption(A_, MAT_NEW_NONZERO_LOCATIONS, PETSC_TRUE); genius_assert(!ierr);
  // preallocation is an estimate (exact in serial, not in parallel): allow new nonzeros
  ierr = MatSetOption(A_, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE); genius_assert(!ierr);


  // extra matrix for transformation matrix, each row has only 2 entry
  ierr = MatCreate ( PETSC_COMM_WORLD, &T_ );  genius_assert ( !ierr );
  ierr = MatSetSizes ( T_, n_local_dofs, n_local_dofs, n_global_dofs, n_global_dofs );  genius_assert ( !ierr );
  if ( Genius::n_processors() >1 )
  {
    ierr = MatSetType ( T_, MATMPIAIJ );    genius_assert ( !ierr );
    ierr = MatMPIAIJSetPreallocation ( T_, 2, PETSC_NULL, 0, PETSC_NULL );    genius_assert ( !ierr );
  }
  else
  {
    ierr = MatSetType ( T_, MATSEQAIJ );    genius_assert ( !ierr );
    // alloc memory for sequence matrix here
    ierr = MatSeqAIJSetPreallocation ( T_, 2, PETSC_NULL );    genius_assert ( !ierr );
  }


  // extra vector for store T*b
  VecDuplicate ( b, &b_ );

  MESSAGE<< "AC Small Signal Solver init finished." << std::endl;
  RECORD();

  return FVM_LinearSolver::create_solver();

}



/*------------------------------------------------------------------
 * prepare solution and aux variables used by this solver
 */
int DDMACSolver::set_variables()
{
  for ( unsigned int n=0; n<_system.n_regions(); n++ )
  {
    SimulationRegion * region = _system.region ( n );

    switch ( region->type() )
    {
      case SemiconductorRegion :
      {
        region->add_variable("electron.ac", POINT_CENTER);
        region->add_variable("hole.ac", POINT_CENTER);
        region->add_variable("potential.ac", POINT_CENTER);
        region->add_variable("temperature.ac", POINT_CENTER);
        region->add_variable("elec_temperature.ac", POINT_CENTER);
        region->add_variable("hole_temperature.ac", POINT_CENTER);
        break;
      }
      case InsulatorRegion :
      case ElectrodeRegion :
      case MetalRegion :
      {
        region->add_variable("potential.ac", POINT_CENTER);
        region->add_variable("temperature.ac", POINT_CENTER);
        break;
      }
      default: break;
    }
  }

  return 0;
}




/*------------------------------------------------------------------
 * call this function before each solution process
 */
int DDMACSolver::pre_solve_process ( bool /*load_solution*/ )
{
  /*
   * fill previous system (DC) solution into Vec s.
   * Then Vec s is used for pre-build Jacobian matrix J.
   *
   * load_solution is ignored, we always need to fill solution
   */

  // for all the regions
  for ( unsigned int n=0; n<_system.n_regions(); n++ )
  {
    SimulationRegion * region = _system.region ( n );
    region->DDMAC_Fill_Value ( s, L );
  }

  VecAssemblyBegin ( s );
  VecAssemblyEnd ( s );

  VecAssemblyBegin ( L );
  VecAssemblyEnd ( L );

  /*
   * the Jacobian of the regions at the DC solution
   */

  // the van Dort shifts belong to the operating point
  DDMVanDortState * vandort = isothermal() ? VanDort::begin(_system, s, ls, scatter) : 0;

  // scatte global solution vector s to local vector ls
  VecScatterBegin ( scatter, s, ls, INSERT_VALUES, SCATTER_FORWARD );
  VecScatterEnd ( scatter, s, ls, INSERT_VALUES, SCATTER_FORWARD );

  PetscScalar *lss;
  // get PetscScalar array contains solution from local solution vector lx
  VecGetArray ( ls, &lss );

  // flag for indicate ADD_VALUES operator.
  InsertMode add_value_flag = NOT_SET_VALUES;

  // around a steady state, also after a transient
  for ( unsigned int n=0; n<_system.n_regions(); n++ )
    if( PMIS_Trap * trap = DDMSolverBase::region_traps(_system.region(n)) ) trap->set_time(0, 0, 0);

  // psi, n and p have the same place in DDML1 and in the energy balance model without temperature equations
  PetscMatrix<PetscScalar> *Jac = new PetscMatrix<PetscScalar>(n_global_dofs, n_global_dofs, n_local_dofs, n_local_dofs);
  for ( unsigned int n=0; n<_system.n_regions(); n++ )
  {
    SimulationRegion * region = _system.region(n);
    if( isothermal() )
      region->DDM1_Jacobian(lss, Jac, add_value_flag);
    else
      region->EBM3_Jacobian(lss, Jac, add_value_flag);
  }
  Jac->close(true);
  build_jacobian(Jac->mat());
  delete Jac;

  vandort_shifts.clear();
  if( vandort ) add_vandort_derivative(*vandort, lss);
  if( NonlocalTunneling::on(_system) ) add_nonlocal_tunneling(lss);

  // currents through the gate insulator, with the shifts still in place
  gate_terms.clear();
  for ( unsigned int n=0; n<_system.get_bcs()->n_bcs(); ++n )
  {
    const InsulatorSemiconductorInterfaceBC * bc = dynamic_cast<const InsulatorSemiconductorInterfaceBC *>(_system.get_bcs()->get_bc(n));
    if( bc ) bc->gate_current_ac(vandort_shifts, gate_terms);
  }

  if( vandort ) VanDort::end(vandort);

  // restore array back to Vec
  VecRestoreArray ( ls, &lss );



  /*
   * assign VAC to corresponding electrode
   */

  // clear VAC for all the electrode
  for ( unsigned int n=0; n<_system.get_bcs()->n_bcs(); ++n )
  {
    BoundaryCondition * bc = _system.get_bcs()->get_bc ( n );
    if ( bc->is_electrode() )
      bc->ext_circuit()->Vac() = 0.0;
  }

  for ( unsigned int n=0; n<SolverSpecify::Electrode_ACScan.size(); ++n )
  {
    std::vector<BoundaryCondition *> bcs = _system.get_bcs()->get_bcs_by_electrode_label( SolverSpecify::Electrode_ACScan[n] );
    for(size_t b=0; b<bcs.size(); b++)
    {
      BoundaryCondition * bc = bcs[b];
      if(bc && bc->is_electrode())
        bc->ext_circuit()->Vac() = SolverSpecify::VAC;
    }
  }

  return FVM_LinearSolver::pre_solve_process ( true );

}





/*------------------------------------------------------------------
 * true without lattice and carrier temperature equations
 */
bool DDMACSolver::isothermal() const
{
  for ( unsigned int n=0; n<_system.n_regions(); n++ )
  {
    const SimulationRegion * region = _system.region(n);
    if( region->ebm_n_variables() > 0 && region->get_advanced_model()->EB_Level != ModelSpecify::NONE ) return false;
  }
  return true;
}


/*------------------------------------------------------------------
 * J_ = the DC Jacobian for the real part, and again for the imaginary part.
 * The number of variables between the two parts belongs to the node of a column, not to the row: rows of the
 * silicon hold potentials of the oxide when the mobility depends on the field across the interface
 */
void DDMACSolver::build_jacobian(Mat Jac)
{
  std::vector<PetscInt> imag_row(n_local_dofs, -1);
  std::map<PetscInt, PetscInt> imag_col;
  PetscInt first, last;
  MatGetOwnershipRange(J_, &first, &last);
  for ( unsigned int n=0; n<_system.n_regions(); n++ )
  {
    const SimulationRegion * region = _system.region(n);
    const PetscInt n_var = region->ebm_n_variables();
    SimulationRegion::const_local_node_iterator it = region->on_local_nodes_begin();
    for(; it != region->on_local_nodes_end(); ++it)
      for(PetscInt v=0; v<n_var; ++v)
      {
        const PetscInt re = (*it)->global_offset() + v;
        imag_col[re] = re + n_var;
        if( re >= first && re < last ) imag_row[re-first] = re + n_var;
      }
  }

  MatZeroEntries(J_);
  std::vector<PetscInt> cols_im;
  for(PetscInt re=first; re<last; ++re)
  {
    const PetscInt im = imag_row[re-first];
    if( im < 0 ) continue;
    PetscInt ncols;
    const PetscInt * cols;
    const PetscScalar * vals;
    MatGetRow(Jac, re, &ncols, &cols, &vals);
    cols_im.resize(ncols);
    for(PetscInt i=0; i<ncols; ++i)
    {
      std::map<PetscInt, PetscInt>::const_iterator c = imag_col.find(cols[i]);
      genius_assert( c != imag_col.end() );
      cols_im[i] = c->second;
    }
    MatSetValues(J_, 1, &re, ncols, cols, vals, ADD_VALUES);
    MatSetValues(J_, 1, &im, ncols, cols_im.data(), vals, ADD_VALUES);
    MatRestoreRow(Jac, re, &ncols, &cols, &vals);
  }
  MatAssemblyBegin(J_, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(J_, MAT_FINAL_ASSEMBLY);
}


/*------------------------------------------------------------------
 * The DC solver finds the van Dort shifts in a loop outside Newton's, so the DDML1 Jacobian does not contain
 * them; in the small-signal response they follow the field at the interface:
 * J += dF/dshift * dshift/dpsi, the first factor from differences of the residual (nodes that share no
 * equation are moved together), the second in closed form.
 */
void DDMACSolver::add_vandort_derivative(DDMVanDortState & vd, PetscScalar * lss)
{
  std::vector<std::map<PetscInt, double> > D;
  if( !VanDort::derivative(vd, lss, D) )
  {
    MESSAGE<<"Warning: GENIUS_VANDORT_FIELD=lsq: the van Dort shifts are kept constant in the AC analysis."<<std::endl; RECORD();
    return;
  }

  for(unsigned int k=0; k<vd.nodes.size(); ++k) vandort_shifts[vd.nodes[k].node] = D[k];

  // shifted nodes by their global offset, and those each equation depends on: the nodes of a common element
  std::map<PetscInt, unsigned int> node_of;
  for(unsigned int k=0; k<vd.nodes.size(); ++k) node_of[vd.nodes[k].node->global_offset()] = k;
  std::map<const FVM_Node *, std::set<PetscInt> > touch;
  for ( unsigned int n=0; n<_system.n_regions(); n++ )
  {
    const SimulationRegion * region = _system.region(n);
    if( region->type() != SemiconductorRegion ) continue;
    SimulationRegion::const_element_iterator it = region->elements_begin();
    for(; it != region->elements_end(); ++it)
    {
      const Elem * elem = *it;
      std::vector<PetscInt> moved;
      for(unsigned int i=0; i<elem->n_nodes(); ++i)
      {
        const FVM_Node * node = elem->get_fvm_node(i);
        if( node->on_local() && node_of.count(node->global_offset()) ) moved.push_back(node->global_offset());
      }
      if( moved.empty() ) continue;
      for(unsigned int i=0; i<elem->n_nodes(); ++i)
        if( elem->get_fvm_node(i)->on_processor() ) touch[elem->get_fvm_node(i)].insert(moved.begin(), moved.end());
    }
  }

  // colour the shifted nodes, the same way on every processor
  std::vector<int> groups;
  for(std::map<const FVM_Node *, std::set<PetscInt> >::const_iterator it=touch.begin(); it!=touch.end(); ++it)
  {
    groups.push_back(it->second.size());
    groups.insert(groups.end(), it->second.begin(), it->second.end());
  }
  Parallel::allgather(groups);
  std::map<PetscInt, std::set<PetscInt> > conflict;
  for(size_t g=0; g<groups.size(); g+=groups[g]+1)
    for(int a=1; a<=groups[g]; ++a)
      for(int b=1; b<=groups[g]; ++b) conflict[groups[g+a]].insert(groups[g+b]);
  std::map<PetscInt, int> color;
  int n_color = 0;
  for(std::map<PetscInt, std::set<PetscInt> >::const_iterator it=conflict.begin(); it!=conflict.end(); ++it)
  {
    std::set<int> used;
    for(std::set<PetscInt>::const_iterator nb=it->second.begin(); nb!=it->second.end(); ++nb)
      if( color.count(*nb) ) used.insert(color[*nb]);
    int c = 0;
    while( used.count(c) ) ++c;
    color[it->first] = c;
    n_color = std::max(n_color, c+1);
  }

  const double h = 1e-5;       // eV; the error of the central difference is (h/kT)^2/6
  PetscInt first, last;
  Vec f[2];
  VecDuplicate(s, &f[0]);
  VecDuplicate(s, &f[1]);
  VecGetOwnershipRange(f[0], &first, &last);
  for(int c=0; c<n_color; ++c)
  {
    PetscScalar * ff[2];
    for(int side=0; side<2; ++side)
    {
      for(unsigned int k=0; k<vd.nodes.size(); ++k)
      {
        std::map<PetscInt, int>::const_iterator it = color.find(vd.nodes[k].node->global_offset());
        const bool move = it != color.end() && it->second == c;
        VanDort::offset(vd, k, vd.nodes[k].shift + (move ? (side ? -h : h) : 0.0));
      }
      VecZeroEntries(f[side]);
      InsertMode flag = NOT_SET_VALUES;
      for ( unsigned int n=0; n<_system.n_regions(); n++ )
        if( _system.region(n)->type() == SemiconductorRegion ) _system.region(n)->DDM1_Function(lss, f[side], flag);
      VecAssemblyBegin(f[side]);
      VecAssemblyEnd(f[side]);
      VecGetArray(f[side], &ff[side]);
    }

    for(std::map<const FVM_Node *, std::set<PetscInt> >::const_iterator it=touch.begin(); it!=touch.end(); ++it)
      for(std::set<PetscInt>::const_iterator m=it->second.begin(); m!=it->second.end(); ++m)
      {
        if( color[*m] != c ) continue;
        const std::map<PetscInt, double> & d = D[node_of[*m]];
        for(int v=0; v<3; ++v)   // psi, n and p; no thermal equations here
        {
          const PetscInt row = it->first->global_offset() + v;
          const PetscScalar dF = (ff[0][row-first] - ff[1][row-first])/(2*h);
          if( dF == 0.0 ) continue;
          for(std::map<PetscInt, double>::const_iterator q=d.begin(); q!=d.end(); ++q)
          {
            MatSetValue(J_, row,   q->first,   dF*q->second, ADD_VALUES);
            MatSetValue(J_, row+3, q->first+3, dF*q->second, ADD_VALUES);
          }
        }
      }
    VecRestoreArray(f[0], &ff[0]);
    VecRestoreArray(f[1], &ff[1]);
  }
  for(unsigned int k=0; k<vd.nodes.size(); ++k) VanDort::offset(vd, k, vd.nodes[k].shift);
  VecDestroy(PetscDestroyObject(f[0]));
  VecDestroy(PetscDestroyObject(f[1]));
  MatAssemblyBegin(J_, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(J_, MAT_FINAL_ASSEMBLY);
}


void DDMACSolver::add_nonlocal_tunneling(const PetscScalar * lss)
{
  if( !isothermal() )
  {
    MESSAGE<<"ERROR: MODEL BBT=nonlocal and TAT=nonlocal: no AC analysis with the energy balance model."<<std::endl; RECORD();
    genius_error();
  }
  NonlocalTunneling tunneling(_system, NonlocalTunneling::DDML1);
  PetscMatrix<PetscScalar> D(n_global_dofs, n_global_dofs, n_local_dofs, n_local_dofs);
  tunneling.jacobian(lss, &D);
  tunneling.shift_jacobian(lss, vandort_shifts, &D);
  D.close(true);

  PetscInt first, last;
  MatGetOwnershipRange(D.mat(), &first, &last);
  std::vector<PetscInt> cols_im;
  for(PetscInt re=first; re<last; ++re)
  {
    PetscInt ncols;
    const PetscInt * cols;
    const PetscScalar * vals;
    MatGetRow(D.mat(), re, &ncols, &cols, &vals);
    if( ncols )
    {
      // psi, n and p of semiconductor nodes only: the imaginary parts are three places further
      const PetscInt im = re + 3;
      cols_im.assign(cols, cols + ncols);
      for(PetscInt i=0; i<ncols; ++i) cols_im[i] += 3;
      MatSetValues(J_, 1, &re, ncols, cols, vals, ADD_VALUES);
      MatSetValues(J_, 1, &im, ncols, cols_im.data(), vals, ADD_VALUES);
    }
    MatRestoreRow(D.mat(), re, &ncols, &cols, &vals);
  }
  MatAssemblyBegin(J_, MAT_FINAL_ASSEMBLY);
  MatAssemblyEnd(J_, MAT_FINAL_ASSEMBLY);
}


/*------------------------------------------------------------------
 * solve implimention!
 */
int DDMACSolver::solve()
{
  START_LOG ( "solve()", "DDMACSolver" );

  set_solver_index(3);

  this->pre_solve_process();

  for ( SolverSpecify::Freq = SolverSpecify::FStart; SolverSpecify::Freq <= SolverSpecify::FStop;  )
  {

    double omega = 2*PI*SolverSpecify::Freq;

    MESSAGE
    <<"AC Scan: f("<<SolverSpecify::Electrode_ACScan[0]<<") = "
    << std::scientific
    <<SolverSpecify::Freq*PhysicalUnit::s/1e6<<" MHz "<<"\n";
    RECORD();

    build_ddm_ac ( omega );

    KSPSolve ( ksp, b, x );

    KSPConvergedReason reason;
    KSPGetConvergedReason ( ksp, &reason );

    PetscInt   its;
    KSPGetIterationNumber ( ksp, &its );

    PetscReal  rnorm;
    KSPGetResidualNorm ( ksp, &rnorm );

    MESSAGE<<"------> residual norm = "<<rnorm<<" its = "<<its<<" with "<<KSPConvergedReasons[reason]<<"\n\n";
    RECORD();

    this->post_solve_process();

    // the last frequency is F.Stop itself, once: the product may miss it by rounding
    const double last = SolverSpecify::FStop*(1-1e-6);
    if( SolverSpecify::Freq >= last ) break;
    SolverSpecify::Freq *= SolverSpecify::FMultiple;
    if( SolverSpecify::Freq > last ) SolverSpecify::Freq = SolverSpecify::FStop;
  }


  STOP_LOG ( "solve()", "DDMACSolver" );

  return 0;
}




/*------------------------------------------------------------------
 * call this function after each solution process
 */
int DDMACSolver::post_solve_process()
{

  PetscScalar omega = 2*PI*SolverSpecify::Freq;

  VecScatterBegin ( scatter, x, lx, INSERT_VALUES, SCATTER_FORWARD );
  VecScatterEnd ( scatter, x, lx, INSERT_VALUES, SCATTER_FORWARD );

  PetscScalar *lxx;
  VecGetArray ( lx, &lxx );

  //update solution for all regions
  for ( unsigned int n=0; n<_system.n_regions(); n++ )
  {
    SimulationRegion * region = _system.region ( n );
    region->DDMAC_Update_Solution ( lxx );
  }

  // small-signal conduction current out of each node, both parts (s and ls are free after pre_solve_process)
  MatMult ( J_, x, s );
  VecScatterBegin ( scatter, s, ls, INSERT_VALUES, SCATTER_FORWARD );
  VecScatterEnd ( scatter, s, ls, INSERT_VALUES, SCATTER_FORWARD );
  PetscScalar *lJx;
  VecGetArray ( ls, &lJx );

  //update solution for all bcs
  for ( unsigned int n=0; n<_system.get_bcs()->n_bcs(); ++n )
  {
    BoundaryCondition * bc = _system.get_bcs()->get_bc ( n );
    bc->DDMAC_Update_Solution ( lxx, lJx, omega );
  }

  VecRestoreArray ( ls, &lJx );

  VecRestoreArray ( lx, &lxx );

  // the field that ends on the other faces of a contact's metal (its own nodes are in its boundary condition)
  VecGetArray ( lx, &lxx );
  std::vector<ContactInsulator> contacts;
  contact_insulators ( _system.get_bcs(), contacts );
  for ( size_t n=0; n<contacts.size(); ++n )
  {
    std::complex<PetscScalar> I ( 0.0, 0.0 );
    for ( size_t i=0; i<contacts[n].faces.size(); ++i )
    {
      const FVM_Node * node = contacts[n].faces[i];
      I += DDMAC::electric_flux ( lxx, _system.region ( node->subdomain_id() ), node );
    }
    Parallel::sum ( I );
    contacts[n].bc->ext_circuit()->current_ac() += I*std::complex<PetscScalar> ( 0.0, omega*_system.z_width() );
  }
  VecRestoreArray ( lx, &lxx );

  add_gate_current();

  return FVM_LinearSolver::post_solve_process();
}


void DDMACSolver::add_gate_current()
{
  unsigned int n_term = gate_terms.size();
  Parallel::sum(n_term);
  if( n_term == 0 ) return;

  // the potentials behind the van Dort shifts may belong to another processor
  std::vector<PetscInt> index;
  std::vector<const InsulatorSemiconductorInterfaceBC::GateFlow::AcTerm *> terms;
  for(size_t i=0; i<gate_terms.size(); ++i)
    if( gate_terms[i].electrode )
    {
      terms.push_back(&gate_terms[i]);
      index.push_back(gate_terms[i].col);
      index.push_back(gate_terms[i].col_im);
    }
  IS is;
  Vec part;
  VecScatter gather;
  ISCreateGeneral(PETSC_COMM_WORLD, index.size(), index.data(), PETSC_COPY_VALUES, &is);
  VecCreateSeq(PETSC_COMM_SELF, index.size(), &part);
  VecScatterCreate(x, is, part, PETSC_NULLPTR, &gather);
  VecScatterBegin(gather, x, part, INSERT_VALUES, SCATTER_FORWARD);
  VecScatterEnd(gather, x, part, INSERT_VALUES, SCATTER_FORWARD);
  const PetscScalar * v;
  VecGetArrayRead(part, &v);

  BoundaryConditionCollector * bcs = _system.get_bcs();
  std::map<const BoundaryCondition *, unsigned int> number;
  for(unsigned int n=0; n<bcs->n_bcs(); ++n) number[bcs->get_bc(n)] = n;
  std::vector<PetscScalar> I(2*bcs->n_bcs(), 0.0);
  for(size_t i=0; i<terms.size(); ++i)
  {
    const unsigned int n = number[terms[i]->electrode];
    I[2*n]   += terms[i]->d*v[2*i];
    I[2*n+1] += terms[i]->d*v[2*i+1];
  }
  VecRestoreArrayRead(part, &v);
  Parallel::sum(I);
  for(unsigned int n=0; n<bcs->n_bcs(); ++n)
    if( I[2*n] != 0.0 || I[2*n+1] != 0.0 ) bcs->get_bc(n)->ext_circuit()->current_ac() += std::complex<Real>(I[2*n], I[2*n+1]);

  VecScatterDestroy(PetscDestroyObject(gather));
  VecDestroy(PetscDestroyObject(part));
  ISDestroy(PetscDestroyObject(is));
}








/*------------------------------------------------------------------
 * restore the solution to each region
 */
int DDMACSolver::destroy_solver()
{
  int ierr = 0;

  // clear linear matrix/vector
  clear_linear_data();

  // destroy the Vec and Mat we defined in class DDMACSolver
  ierr = VecDestroy ( PetscDestroyObject(s) );
  genius_assert ( !ierr );
  ierr = VecDestroy ( PetscDestroyObject(ls) );
  genius_assert ( !ierr );
  ierr = MatDestroy ( PetscDestroyObject(J_) );
  genius_assert ( !ierr );
  ierr = MatDestroy ( PetscDestroyObject(A_) );
  genius_assert ( !ierr );
  ierr = MatDestroy ( PetscDestroyObject(T_) );
  genius_assert ( !ierr );
  ierr = VecDestroy ( PetscDestroyObject(b_) );
  genius_assert ( !ierr );

  if ( !_first_create ) MatDestroy ( PetscDestroyObject(C_) );

  return FVM_LinearSolver::destroy_solver();
}






///////////////////////////////////////////////////////////////
//        Provide matrix evaluation for DDM AC solver        //
///////////////////////////////////////////////////////////////







/*------------------------------------------------------------------
 * build the matrix and right hand side vector b with certain freq omega
 */
void DDMACSolver::build_ddm_ac ( PetscScalar omega )
{

  START_LOG ( "build_ddm_ac()", "DDMACSolver" );

  // flag for indicate ADD_VALUES operator.
  InsertMode add_value_flag = NOT_SET_VALUES;

  MatZeroEntries ( A_ );
  VecZeroEntries ( b_ );

  // evaluate Jacobian matrix of governing equations of EBM for all the regions
  for ( unsigned int n=0; n<_system.n_regions(); n++ )
  {
    SimulationRegion * region = _system.region ( n );
    region->DDMAC_Fill_Matrix_Vector ( A_, b_, J_, omega, add_value_flag );
  }

  // evaluate Jacobian matrix of governing equations of EBM for all the boundaries
  for ( unsigned int n=0; n<_system.get_bcs()->n_bcs(); ++n )
  {
    BoundaryCondition * bc = _system.get_bcs()->get_bc ( n );
    bc->DDMAC_Fill_Matrix_Vector ( A_, b_, J_, omega, add_value_flag );
  }

  // the field that ends on the other faces of a contact's metal (its own nodes are in its boundary condition)
  std::vector<ContactInsulator> contacts;
  contact_insulators ( _system.get_bcs(), contacts );
  if( add_value_flag != ADD_VALUES && add_value_flag != NOT_SET_VALUES )
  {
    MatAssemblyBegin ( A_, MAT_FLUSH_ASSEMBLY );
    MatAssemblyEnd ( A_, MAT_FLUSH_ASSEMBLY );
  }
  for ( size_t n=0; n<contacts.size(); ++n )
  {
    BoundaryCondition * bc = contacts[n].bc;
    const std::complex<PetscScalar> c = bc->ext_circuit()->mna_ac_scaling ( omega ) *std::complex<PetscScalar> ( 0.0, omega*_system.z_width() );
    for ( size_t i=0; i<contacts[n].faces.size(); ++i )
    {
      const FVM_Node * node = contacts[n].faces[i];
      DDMAC::add_electric_flux ( A_, bc->global_offset(), bc->global_offset() +1, _system.region ( node->subdomain_id() ), node, c );
    }
  }
  // the gate currents follow the DC solution without delay
  for(size_t i=0; i<gate_terms.size(); ++i)
  {
    const InsulatorSemiconductorInterfaceBC::GateFlow::AcTerm & t = gate_terms[i];
    const std::complex<Real> s = t.electrode ? t.electrode->ext_circuit()->mna_ac_scaling(omega) : std::complex<Real>(1.0, 0.0);
    MatSetValue ( A_, t.row,    t.col,     s.real()*t.d, ADD_VALUES );
    MatSetValue ( A_, t.row_im, t.col_im,  s.real()*t.d, ADD_VALUES );
    if( s.imag() == 0.0 ) continue;
    MatSetValue ( A_, t.row,    t.col_im, -s.imag()*t.d, ADD_VALUES );
    MatSetValue ( A_, t.row_im, t.col,     s.imag()*t.d, ADD_VALUES );
  }

  // assembly the matrix A
  MatAssemblyBegin ( A_, MAT_FINAL_ASSEMBLY );
  MatAssemblyEnd ( A_, MAT_FINAL_ASSEMBLY );

  // assembly the vec b
  VecAssemblyBegin ( b_ );
  VecAssemblyEnd ( b_ );


  // process transformation matrix
  {
    MatZeroEntries ( T_ );
    add_value_flag = NOT_SET_VALUES;
    for ( unsigned int n=0; n<_system.n_regions(); n++ )
    {
      SimulationRegion * region = _system.region ( n );
      region->DDMAC_Fill_Transformation_Matrix ( T_, J_, omega, add_value_flag );
    }

    if(Genius::processor_id() == Genius::n_processors() -1)
    {
      for ( unsigned int n=0; n<_system.get_bcs()->n_bcs(); ++n )
      {
        BoundaryCondition * bc = _system.get_bcs()->get_bc ( n );
        if ( !bc->is_electrode() ) continue;
        MatSetValue ( T_, bc->global_offset(), bc->global_offset(), 1.0, ADD_VALUES );
        MatSetValue ( T_, bc->global_offset() +1, bc->global_offset() +1, 1.0, ADD_VALUES );
      }
    }

    // assembly the transformation matrix
    MatAssemblyBegin ( T_, MAT_FINAL_ASSEMBLY );
    MatAssemblyEnd ( T_, MAT_FINAL_ASSEMBLY );


    // do transport
    if ( _first_create )
    {
      MatMatMult ( T_, A_, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &C_ );
      _first_create = false;
    }
    else
      MatMatMult ( T_, A_, MAT_REUSE_MATRIX , PETSC_DEFAULT, &C_ );
    copy_matrix(C_, A);

    MatMult ( T_, b_, b );
  }


  //MatView(A, PETSC_VIEWER_DRAW_WORLD);
  //getchar();

  STOP_LOG ( "build_ddm_ac()", "DDMACSolver" );

}


