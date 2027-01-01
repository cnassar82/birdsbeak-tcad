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

#ifndef __boundary_condition_is_h__
#define __boundary_condition_is_h__


#include "advanced_model.h"
#include "boundary_condition.h"


struct AgingLaw;
struct HotSource;

/**
 * The insulator-to-semiconductor interface
 */
class InsulatorSemiconductorInterfaceBC : public BoundaryCondition
{
public:

  /**
   * constructor
   */
  InsulatorSemiconductorInterfaceBC(SimulationSystem  & system, const std::string & label="");

  /**
   * destructor
   */
  virtual ~InsulatorSemiconductorInterfaceBC(){}


  /**
   * @return boundary condition type
   */
  virtual BCType bc_type() const
    { return IF_Insulator_Semiconductor; }

  /**
   * @return boundary condition type in string
   */
  virtual std::string bc_type_name() const
  { return "IF_Insulator_Semiconductor"; }

  /**
   * @return boundary type
   */
  virtual BoundaryType boundary_type() const
    { return INTERFACE; }

  /**
   * @return the current flow of this boundary.
   */
  virtual PetscScalar current() const
  {return _current_flow;}

  /**
   * @return writable reference to current flow of this boundary
   */
  virtual PetscScalar & current()
  { return _current_flow;}


  /**
   * @return false
   */
  virtual bool is_electrode()  const
    {return false;}

  /**
   * @return true iff this boundary has a current flow
   */
  virtual bool has_current_flow() const
  { return true; }


  /**
   * find nearest points in gate region
   * find elements near the semiconductor-insulator interface
   */
  virtual void prepare_for_use()
  {
    _find_nearest_points_in_gate_region();
    _find_mos_channel_elem();
  }

  /**
   * @return the string which indicates the boundary condition
   */
  virtual std::string boundary_condition_in_string() const;


private:

  /**
   * current flow in/out ( HotCarrierInjection, FNTunneling, etc )
   */
  PetscScalar   _current_flow;

private:

  void _find_mos_channel_elem();

public:

  /**
   * the current between one node of the channel and the gate opposite to it (src/solver/ddm_common/gate_current.cc)
   */
  struct GateFlow
  {
    /// position of the unknowns at a node: that of the solver
    enum Layout { DDML1, DDML2, DG, EBM3 };

    /// an unknown the current depends on
    struct Column
    {
      const SimulationRegion * region; const FVM_Node * node; SolutionVariable var; unsigned int offset;
      Column(const SimulationRegion * r, const FVM_Node * n, SolutionVariable v, unsigned int o) : region(r), node(n), var(v), offset(o) {}
    };

    /// a number with its derivatives to the columns (a shorter vector: zeros)
    struct Value
    {
      double v; std::vector<double> d;
      Value(double a=0.0) : v(a) {}
      Value(const AutoDScalar & a) : v(a.getValue()), d(a.getADValue(), a.getADValue() + adtl::AutoDScalar::numdir) {}
      Value operator+(const Value & b) const;
      Value operator*(const Value & b) const;
      Value operator*(double a) const;
    };

    /// one entry of the small-signal matrix: rows and columns of the real and the imaginary part, or the electrode
    struct AcTerm { BoundaryCondition * electrode; PetscInt row, row_im, col, col_im; double d; };

    /// what the equation of an unknown gains
    struct Row { const SimulationRegion * region; const FVM_Node * node; unsigned int offset; Value f; };

    std::vector<Column> cols;
    std::vector<Row> rows;
    /// currents from an electrode into the device
    std::vector< std::pair<BoundaryCondition *, Value> > electrodes;
    /// current densities of the three tunneling channels
    PetscScalar J_CBET, J_VBHT, J_VBET;
    /// field of the insulator, positive: V(gate) > V(channel)
    PetscScalar E;

    GateFlow() : J_CBET(0.0), J_VBHT(0.0), J_VBET(0.0), E(0.0) {}
    void add(const SimulationRegion * region, const FVM_Node * node, unsigned int offset, const Value & f);
  };

  /**
   * derivatives of the self-consistent gate current at the stored DC solution, for the AC solver. \p shifts: derivative
   * of the van Dort shift (eV) of a node to the potentials, by global column
   */
  void gate_current_ac(const std::map<const FVM_Node *, std::map<PetscInt, double> > & shifts, std::vector<GateFlow::AcTerm> & terms) const;

  /**
   * a node of the interface under stress, and its damage (src/solver/ddm_common/aging.cc)
   */
  struct AgingNode
  {
    const Node * node;
    double area, t;              // of the interface; to the gate, 0: no gate opposite
    double E, n, p;              // field of the insulator, positive: V(gate) > V(channel); carriers
    double F, K;                 // field that heated the carriers which arrive [V/cm]; these carriers [A/cm]
    double charge;               // interface charge without the damage
    double Nf, Nit;              // damage, cm^-2
  };

  bool has_gate() const { return _gate_target_total + _far_gate_target_total > 0; }
  /// nodes of all processors whose gate lies behind a second insulator, so that the field is unknown
  unsigned int covered_nodes() const { return _covered_gate_total; }
  /// distance of the nearest gate, of this processor's nodes; 1e30: none
  double gate_distance() const;
  const std::vector<AgingNode> & aging_nodes() const { return _aging; }
  /// \p farthest: nodes whose gate is farther away are not below the gate, their field is left at zero
  void aging_stress(const std::vector<HotSource> & sources, const double reach, const double farthest);
  void aging_damage(const AgingLaw & law);

private:

  /**
   * a node of this interface and the nearest point of a gate
   */
  struct GateTarget
  {
    struct GatePoint { const Node * node; double weight; BoundaryCondition * electrode; };
    const Node * node;
    SimulationRegion * region;           // of the gate's nodes; the insulator's for a gate drawn as a line
    BoundaryCondition * bc;              // of the gate's surface
    std::vector<GatePoint> points;       // nodes of the surface element and their weights; electrode: node of a contact
    double t;                            // distance
    unsigned int gate;                   // number of its region
    bool covered;                        // the gate lies behind another insulator, and this is a path around its edge
  };

  std::vector<GateTarget> _gate_target;            // near enough for a gate current
  std::vector<GateTarget> _far_gate_target;        // others, for the field alone
  std::vector<AgingNode> _aging;
  std::vector<int> _aging_levels;        // of the traps in the semiconductor
  std::set<const SimulationRegion *> _gate_regions;
  unsigned int _gate_target_total;       // of all processors
  unsigned int _far_gate_target_total;
  unsigned int _covered_gate_total;      // nodes below gates that lie behind another insulator
  bool _gate_warned;

  /// the mechanisms that are switched on. @return false: none
  bool _gate_current_on(AdvancedModel & model) const;

  void _gate_flow(const GateTarget & target, const AdvancedModel & model, const PetscScalar * x, GateFlow::Layout layout,
                  bool derivative, GateFlow & flow) const;

  /**
   * gate current as post processor
   */
  void _gate_current(GateFlow::Layout layout);

  /**
   * gate current as part of the equations
   */
  void _gate_current_function(PetscScalar * , Vec , InsertMode &, GateFlow::Layout layout);
  void _gate_current_jacobian(PetscScalar * , SparseMatrix<PetscScalar> *, InsertMode &, GateFlow::Layout layout);

  /// prints the largest error of the derivatives against central differences
  void _gate_current_check(PetscScalar * x, const AdvancedModel & model, GateFlow::Layout layout) const;

  void _find_nearest_points_in_gate_region();

  /// tunneling current dst
  std::map<std::string, PetscScalar> I_to_BC;
  std::map<std::string, PetscScalar> I_to_BC_Prev;

public:

#ifdef TCAD_SOLVERS

  //////////////////////////////////////////////////////////////////////////////////////////////
  //----------------Function and Jacobian evaluate for Poisson's Equation---------------------//
  //////////////////////////////////////////////////////////////////////////////////////////////

  /**
   * fill solution data and scaling constant into petsc vector
   */
  virtual void Poissin_Fill_Value(Vec x, Vec L);

  /**
   * preprocess Jacobian function for poisson solver
   */
  virtual void Poissin_Function_Preprocess(PetscScalar *, Vec, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * build function and its jacobian for poisson solver, nothing to do
   */
  virtual void Poissin_Function(PetscScalar * , Vec , InsertMode &);

  /**
   * preprocess Jacobian Matrix for poisson solver
   */
  virtual void Poissin_Jacobian_Preprocess(PetscScalar *, SparseMatrix<PetscScalar> *, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * build function and its jacobian for poisson solver, nothing to do
   */
  virtual void Poissin_Jacobian(PetscScalar * , SparseMatrix<PetscScalar> *, InsertMode &);


  //////////////////////////////////////////////////////////////////////////////////
  //------------------------ Common for all DDM solver ---------------------------//
  //////////////////////////////////////////////////////////////////////////////////

  /**
   * some bc node has extra dofs for nonlocal coupled pyhsical term i.e. tunneling
   */
  virtual void DDM_extra_dofs(std::map<FVM_Node *, std::pair<unsigned int, unsigned int> >&) const;


  //////////////////////////////////////////////////////////////////////////////////
  //----------------Function and Jacobian evaluate for L1 DDM---------------------//
  //////////////////////////////////////////////////////////////////////////////////


  /**
   * fill solution data and scaling constant into petsc vector
   */
  virtual void DDM1_Fill_Value(Vec x, Vec L);

  /**
   * preprocess function for level 1 DDM solver
   */
  virtual void DDM1_Function_Preprocess(PetscScalar *, Vec, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * build function and its jacobian for DDML1 solver
   */
  virtual void DDM1_Function(PetscScalar * , Vec , InsertMode &);

  /**
   * preprocess Jacobian Matrix of level 1 DDM equation.
   */
  virtual void DDM1_Jacobian_Preprocess(PetscScalar *, SparseMatrix<PetscScalar> *, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * build function and its jacobian for DDML1 solver
   */
  virtual void DDM1_Jacobian(PetscScalar * , SparseMatrix<PetscScalar> *, InsertMode &);

  /**
   * update solution data of DDML1 solver.
   */
  virtual void DDM1_Update_Solution(PetscScalar *);

  /**
   * post process of level 1 DDM equation.
   */
  virtual void DDM1_Post_Process()
  { this->_gate_current(GateFlow::DDML1); }

  virtual void DG_Post_Process()
  { this->_gate_current(GateFlow::DG); }



  //////////////////////////////////////////////////////////////////////////////////
  //-------------Function and Jacobian evaluate for Density Gradient--------------//
  //////////////////////////////////////////////////////////////////////////////////

  /**
   * fill solution data into petsc vector of Density Gradient equation.
   */
  virtual void DG_Fill_Value(Vec x, Vec L);

  /**
   * preprocess function for Density Gradient solver
   */
  virtual void DG_Function_Preprocess(PetscScalar *, Vec, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * build function and its jacobian for Density Gradient solver
   */
  virtual void DG_Function(PetscScalar * , Vec , InsertMode &);

  /**
   * preprocess Jacobian Matrix of Density Gradient equation.
   */
  virtual void DG_Jacobian_Preprocess(PetscScalar *, SparseMatrix<PetscScalar> *, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * build function and its jacobian for Density Gradient solver
   */
  virtual void DG_Jacobian(PetscScalar * , SparseMatrix<PetscScalar> *, InsertMode &);



  //////////////////////////////////////////////////////////////////////////////////
  //----------------Function and Jacobian evaluate for L2 DDM---------------------//
  //////////////////////////////////////////////////////////////////////////////////

  /**
   * preprocess function for level 2 DDM solver
   */
  virtual void DDM2_Function_Preprocess(PetscScalar * ,Vec, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * build function and its jacobian for DDML2 solver
   */
  virtual void DDM2_Function(PetscScalar * , Vec , InsertMode &);

  /**
   * preprocess Jacobian Matrix of level 2 DDM equation.
   */
  virtual void DDM2_Jacobian_Preprocess(PetscScalar *,SparseMatrix<PetscScalar> *, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * build function and its jacobian for DDML2 solver
   */
  virtual void DDM2_Jacobian(PetscScalar * , SparseMatrix<PetscScalar> *, InsertMode &);

  /**
   * post process of level 2 DDM equation.
   */
  virtual void DDM2_Post_Process()
  { this->_gate_current(GateFlow::DDML2); }

  //////////////////////////////////////////////////////////////////////////////////
  //----------------Function and Jacobian evaluate for EBM   ---------------------//
  //////////////////////////////////////////////////////////////////////////////////

  /**
   * preprocess function for EBM3 solver
   */
  virtual void EBM3_Function_Preprocess(PetscScalar *,Vec, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * build function and its jacobian for EBM3 solver
   */
  virtual void EBM3_Function(PetscScalar * , Vec , InsertMode &);

  /**
   * preprocess Jacobian Matrix of EBM3 solver
   */
  virtual void EBM3_Jacobian_Preprocess(PetscScalar * ,SparseMatrix<PetscScalar> *, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * build function and its jacobian for EBM3 solver
   */
  virtual void EBM3_Jacobian(PetscScalar * , SparseMatrix<PetscScalar> *, InsertMode &);

  /**
   * post process of EBM3 equation.
   */
  virtual void EBM3_Post_Process()
  { this->_gate_current(GateFlow::EBM3); }


  //////////////////////////////////////////////////////////////////////////////////
  //--------------Matrix and RHS Vector evaluate for DDM AC Solver----------------//
  //////////////////////////////////////////////////////////////////////////////////

  /**
   *  evaluating matrix and rhs vector for ddm ac solver
   */
  virtual void DDMAC_Fill_Matrix_Vector( Mat A, Vec b, const Mat J, const PetscScalar omega, InsertMode & add_value_flag );


#ifdef COGENDA_COMMERCIAL_PRODUCT
  //////////////////////////////////////////////////////////////////////////////////
  //----------------- functions for Gummel DDML1 solver --------------------------//
  //////////////////////////////////////////////////////////////////////////////////

  /**
   * function for reserve none zero pattern in petsc matrix.
   */
  virtual void DDM1_Half_Implicit_Current_Reserve(Mat A, InsertMode &add_value_flag);

  /**
   * function for preprocess build RHS and matrix for half implicit current continuity equation.
   */
  virtual void DDM1_Half_Implicit_Current_Preprocess(Vec f, Mat A, std::vector<PetscInt> &src,  std::vector<PetscInt> &dst, std::vector<PetscInt> &clear);

  /**
   * function for build RHS and matrix for half implicit current continuity equation.
   */
  virtual void DDM1_Half_Implicit_Current(PetscScalar * x, Mat A, Vec r, InsertMode &add_value_flag);


  /**
   * function for preprocess build RHS and matrix for half implicit poisson correction equation.
   */
  virtual void DDM1_Half_Implicit_Poisson_Correction_Preprocess(Vec f, std::vector<PetscInt> &src,  std::vector<PetscInt> &dst, std::vector<PetscInt> &clear);

  /**
   * function for build RHS and matrix for half implicit poisson correction equation.
   */
  virtual void DDM1_Half_Implicit_Poisson_Correction(PetscScalar * x, Mat A, Vec r, InsertMode &add_value_flag);

#endif

#endif

#ifdef COGENDA_COMMERCIAL_PRODUCT

  //////////////////////////////////////////////////////////////////////////////////
  //-------------- Function and Jacobian evaluate for TID Solver -----------------//
  //////////////////////////////////////////////////////////////////////////////////


  /**
   * fill vector of TID drift equation.
   */
  virtual void TID_Drift_Fill_Value(Vec , Vec );

  /**
   * preprocess for TID drift equation
   */
  virtual void TID_Drift_Function_Preprocess(PetscScalar *, Vec, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * evaluating TID drift equation
   */
  virtual void TID_Drift_Function(PetscScalar * x, Vec f, InsertMode &add_value_flag);

  /**
   * preprocess Jacobian Matrix of TID drift equation.
   */
  virtual void TID_Drift_Jacobian_Preprocess(PetscScalar *, SparseMatrix<PetscScalar> *, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * evaluating Jacobian of TID drift equation.
   */
  virtual void TID_Drift_Jacobian(PetscScalar * x, SparseMatrix<PetscScalar> *jac, InsertMode &add_value_flag);


  //////////////////////////////////////////////////////////////////////////////////
  //----------Function and Jacobian evaluate for TID drift-reaction Solver--------//
  //////////////////////////////////////////////////////////////////////////////////


  /**
   * fill vector of TID drift-reaction equation.
   */
  virtual void TID_DriftReaction_Fill_Value(Vec , Vec );

  /**
   * preprocess for TID drift-reaction equation
   */
  virtual void TID_DriftReaction_Function_Preprocess(PetscScalar *, Vec, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * evaluating TID drift-reaction equation
   */
  virtual void TID_DriftReaction_Function(PetscScalar * x, Vec f, InsertMode &add_value_flag);

  /**
   * preprocess Jacobian Matrix of TID drift-reaction equation.
   */
  virtual void TID_DriftReaction_Jacobian_Preprocess(PetscScalar *, SparseMatrix<PetscScalar> *, std::vector<PetscInt>&, std::vector<PetscInt>&, std::vector<PetscInt>&);

  /**
   * evaluating Jacobian of TID drift-reaction equation.
   */
  virtual void TID_DriftReaction_Jacobian(PetscScalar * x, SparseMatrix<PetscScalar> *, InsertMode &add_value_flag);

  /**
   * update solution value of TID drift-reaction equation.
   */
  virtual void TID_DriftReaction_Update_Solution(PetscScalar *);


#endif

};





#endif

