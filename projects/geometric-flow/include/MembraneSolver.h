#pragma once

#include <Eigen/Core>
#include <omp.h>
#include "geometrycentral/surface/barycentric_coordinate_helpers.h"
#include "geometrycentral/surface/manifold_surface_mesh.h"
#include "geometrycentral/surface/vertex_position_geometry.h"
#include "geometrycentral/surface/mutation_manager.h"
#include "geometrycentral/surface/remeshing.h"

#include "Beads.h"
#include <deque>
#include "Energy_Handler.h"

using namespace geometrycentral;
using namespace geometrycentral::surface;

// L-BFGS variants ("lbfgs" block of the input file). The defaults are the
// textbook method; each option can be set back to the original behaviour to
// reproduce older runs: curvature pairs from force differences (s.y < 0 where
// the energy is convex), a first loop of the recursion that skips the oldest of
// the m stored pairs, and an Armijo test with |d|^2.
struct LbfgsOptions
{
  bool gradient_y = true;        // y = F_old - F_new, the gradient difference
  bool consistent_window = true; // both loops of the recursion use the same m pairs
  // Armijo test of Backtracking_BFGS with the slope F.d the force predicts along
  // the step, instead of |d|^2 (equal for steepest descent, not for L-BFGS
  // steps). An L-BFGS direction with r.F <= 0 is then replaced by the force.
  bool gradient_armijo = true;
  // Initial inverse Hessian H0 = gamma I with gamma = s.y / y.y of the newest
  // pair (Nocedal-Wright eq. 7.20) instead of H0 = I, which leaves the step
  // length in the units of the force: the searches then halved from alpha = 1
  // 6-13 times per step. gamma <= 0 or not finite falls back to I. Use it with
  // the displacement bead test (line_search_bead_test): with the force test,
  // runs with beads stopped making progress.
  bool scaling = true;
};

class MembraneSolver
{

public:
  ManifoldSurfaceMesh *mesh = nullptr;
  VertexPositionGeometry *geometry = nullptr;
  E_Handler *Sim_handler = nullptr; // energies and gradients (not owned)
  std::vector<Bead *> Beads;        // external agents moved by the integrators (not owned)
  Bead Bead_1;                      // used by the test programs' constructor only
  VertexData<double> H_Vector_0;
  VertexData<double> dH_Vector;
  VertexData<int> No_remesh_list_v;
  std::string basic_name; // output folder, for the line search logs

  // Integration settings
  bool backtrack = true;
  double timestep = 1e-4; // fixed step when backtrack is false
  // Gradient descent line search ("line_search_warm_start"): with a factor c > 0
  // each search starts at min(1, c * the last accepted step) instead of 1
  double warm_start_factor = 0.0;
  double last_alpha = 1.0;
  // Line searches ("line_search_skip_bead_rejected"): a trial that moves a bead
  // too far (|F_b| alpha >= 0.1 sigma) is rejected whatever its energy, so its
  // energy is not computed. The searches end the same way, except that a NaN
  // energy at such a trial no longer aborts the step: the search goes on.
  bool skip_bead_rejected = false;
  long skipped_trials = 0; // trials not evaluated (Timing.txt)
  // The bead test of the line searches ("line_search_bead_test"): a trial may
  // move each bead by less than 0.1 sigma. false ("force") estimates the move
  // as |F_b| alpha, true ("displacement") measures it from the bead's position
  // before the search, so beads that do not move (frozen, or every bead in a
  // BFGS-Normal step) no longer limit the step. Default true, to go with
  // LbfgsOptions::scaling.
  bool bead_test_displacement = true;
  // The largest bead move per trial, in units of the bead radius sigma
  // ("line_search_bead_step")
  double bead_step = 0.1;
  bool momentum = false;
  double learn_rate = 0.5;
  bool recentering = true;
  bool boundary = false;
  std::string Field = "None";
  std::vector<double> Field_vals;

  // State
  size_t discreteTs = 0;
  size_t system_time = 0;
  bool small_TS = false;
  bool remesh_flag = false;
  bool step_failed = false; // the last L-BFGS line search hit a nan, positions are restored
  double grad_norm = 0.0;
  double Old_norm2 = 0;
  double Current_norm2 = 0;
  double A = 0.0;
  double V = 0.0;
  double E_Vol = 0.0;
  double E_Sur = 0.0;
  double E_Ben = 0.0;
  double E_Bead = 0.0;
  std::vector<double> Energy_vals;
  Vector3 Total_force{0.0, 0.0, 0.0};

  // Legacy flags still read by the test programs
  double Area_evol_steps = 100000;
  bool is_test = false;
  bool pulling = false;
  bool Save_SS = false;
  bool stop_increasing = false;
  double pulling_force = 0.0;

  // L-BFGS
  int BFGS_iter = 0;
  int m = 10;
  LbfgsOptions lbfgs;
  std::vector<Eigen::VectorXd> s_list;
  std::vector<Eigen::VectorXd> y_list;
  std::vector<double> rho_list;
  // Curvature pairs stored, how many had s.y < 0, and restarts (Timing.txt)
  long lbfgs_pairs = 0;
  long lbfgs_negative_sy = 0;
  long lbfgs_restarts = 0;
  long lbfgs_uphill = 0; // L-BFGS directions with r.F <= 0 replaced by the force (gradient_armijo)
  // Energy at the start of the last L-BFGS line search and after the step,
  // for the stopping criteria (ConvergenceMonitor.h)
  double E_step_start = 0.0;
  double E_step_end = 0.0;

  // Newton
  int Newton_iter = 0;
  double mu = 0.0;

  // Convergence estimators
  int N_data = 0;
  double mean_E = 0;
  double var_E = 0;
  double mean_Grad = 0;
  double var_Grad = 0;
  bool Turn_normal_iter = false;

  // constructors
  MembraneSolver() {};
  MembraneSolver(ManifoldSurfaceMesh *inputMesh, VertexPositionGeometry *inputGeo);
  MembraneSolver(ManifoldSurfaceMesh *inputMesh, VertexPositionGeometry *inputGeo, Bead input_Bead);
  MembraneSolver(ManifoldSurfaceMesh *inputMesh, VertexPositionGeometry *inputGeo, bool test);

  // Rule of five: declare destructor and disable copying to avoid
  // accidental shallow copies of raw pointers held by this class.
  ~MembraneSolver();
  MembraneSolver(const MembraneSolver &) = delete;
  MembraneSolver &operator=(const MembraneSolver &) = delete;
  MembraneSolver(MembraneSolver &&) = default;
  MembraneSolver &operator=(MembraneSolver &&) = default;

  void Add_bead(Bead *bead);

  // Integrators: each takes one step and returns the time step used (negative on failure).
  double integrate(std::ofstream &Sim_data, double time, std::vector<std::string> Bead_data_filenames, bool Save_output_data);
  double integrate_BFGS(std::ofstream &Sim_data, double time, std::vector<std::string> Bead_data_filenames, bool Save_output_data);
  double integrate_BFGS_Normal(std::ofstream &Sim_data, double time, std::vector<std::string> Bead_data_filenames, bool Save_output_data);
  double integrate_Newton(std::ofstream &Sim_data, double time, std::vector<std::string> Bead_data_filenames, bool Save_output_data, std::vector<std::string> Constraints, std::vector<std::string> Data_filenames);
  double integrate_Newton_Normal(std::ofstream &Sim_data, double time, std::vector<std::string> Bead_data_filenames, bool Save_output_data, std::vector<std::string> Constraints, std::vector<std::string> Data_filenames);
  // Newton step in the normal direction without moving the mesh (main_visualize)
  VertexData<Vector3> Newton_Normal_step(std::ofstream &Sim_data, double time, std::vector<std::string> Bead_data_filenames, bool Save_output_data, std::vector<std::string> Constraints, std::vector<std::string> Data_filenames);

  // Output rows shared by the integrators
  void write_output_row(std::ofstream &Sim_data, double t, double Volume, double Area, double tot_E, double step) const;
  void write_bead_rows(const std::vector<std::string> &Bead_data_filenames) const;

  Eigen::VectorXd lbfgs_direction(Eigen::VectorXd &q) const;
  // The bead test of the line searches at step alpha (bead_test_displacement)
  bool beads_within_reach(double alpha, const std::vector<Vector3> &Bead_init) const;
  void count_curvature_pair(double sy);

  double constraint_rhs(const std::string &name, double area) const;

  // Line searches
  Vector3 recenter_membrane(bool field_aware);
  double Backtracking();
  double Backtracking_grad(Eigen::VectorXd pk, double Projection, double Current_grad_norm);
  double Backtracking_grad_Normal(Eigen::VectorXd pk, double Projection, double Current_grad_norm);
  double Backtracking_newton(Eigen::VectorXd pk, double Projection, double Current_grad_norm, bool normal);
  double lagrangian_norm(bool normal);
  double Backtracking_BFGS(VertexData<Vector3> Force, std::vector<Vector3> Bead_forces);

  // Remeshing sizing field (diagnostics and main_visualize)
  Eigen::Matrix2d Face_sizing(Face f);
  FaceData<double> Face_sizings();
  VertexData<double> Vert_sizing(FaceData<double> Face_sizings);

  // Finite difference checks used by the test programs
  virtual VertexData<Vector3> SurfaceGrad() const;
  VertexData<Vector3> Grad_Bead(std::ofstream &Gradient_file, bool Save, bool Projection);
  virtual VertexData<Vector3> Grad_tot_Area(std::ofstream &Gradient_file, bool Save) const;
  virtual bool Area_sanity_check();
};