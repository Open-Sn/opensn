// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include "framework/math/quadratures/angular/legendre_poly/legendrepoly.h"
#include "framework/math/quadratures/angular/angular_quadrature.h"
#include "framework/math/linear_solver/linear_system_solver.h"
#include "framework/math/unknown_manager/unknown_manager.h"
#include "framework/utils/utils.h"
#include <memory>

namespace opensn
{

class DiffusionMIPSolver;
class LBSProblem;
class QuadratureCarrier;

/**
 * Configuration and runtime state for one contiguous energy-group range.
 *
 * LBSProblem owns the ordered groupsets. Together they cover every problem group exactly once,
 * from zero through `num_groups - 1`. Each groupset holds iteration settings and transport data.
 */
class LBSGroupset
{
public:
  explicit LBSGroupset(const InputParameters& params, int id, const LBSProblem& lbs_problem);

  explicit LBSGroupset(int id);

  LBSGroupset();

  void PrintSweepInfoFile(size_t ev_tag, const std::string& file_name);

  /// Initialize carrier for copying quadrature data to GPU.
  void InitializeQuadratureCarrier();

  /// Delete carrier and deallocate memory on GPU.
  void ResetQuadratureCarrier();

  ~LBSGroupset();

  /// Return number of energy groups in the groupset.
  unsigned int GetNumGroups() const;

  int id;
  /// First energy-group index in this inclusive range.
  unsigned int first_group;
  /// Last energy-group index in this inclusive range.
  unsigned int last_group;
  /// Number of groups in the groupset.
  unsigned int size;

  // Sweep/discrete-ordinates data kept in the shared groupset by design.
  // This avoids duplicating generic groupset data.
  std::shared_ptr<AngularQuadrature> quadrature;
  std::shared_ptr<AngleAggregation> angle_agg;
  UniqueSOGroupings unique_so_groupings;
  DirIDToSOMap dir_id_to_so_map;

  LinearSystemSolver::IterativeMethod iterative_method;
  AngleAggregationType angleagg_method;
  double residual_tolerance;
  unsigned int max_iterations;
  unsigned int gmres_restart_intvl;

  bool allow_cycles;

  bool apply_wgdsa;
  /// Couple the WGDSA corrections of the groupset groups in energy (see wgdsa_group_solvers).
  bool wgdsa_energy_coupling;
  bool apply_tgdsa;
  unsigned int wgdsa_max_iters;
  unsigned int tgdsa_max_iters;
  double wgdsa_tol;
  double tgdsa_tol;
  std::string wgdsa_solver_policy;
  std::string tgdsa_solver_policy;
  unsigned int wgdsa_direct_solve_threshold;
  unsigned int tgdsa_direct_solve_threshold;
  /// Boundary closure of the DSA correction on vacuum, isotropic and arbitrary boundaries:
  /// "closure_r" (default), "marshak" or "dirichlet" (OpenSn's original).
  std::string wgdsa_boundary_closure;
  std::string tgdsa_boundary_closure;
  /// MIP penalty length convention: "face_side" (default) or "cell" (OpenSn's original).
  std::string wgdsa_h_perp_convention;
  std::string tgdsa_h_perp_convention;
  bool wgdsa_verbose;
  bool tgdsa_verbose;
  std::string wgdsa_string;
  std::string tgdsa_string;

  std::shared_ptr<QuadratureCarrier> quad_carrier = nullptr;

  std::shared_ptr<DiffusionMIPSolver> wgdsa_solver = nullptr;
  std::shared_ptr<DiffusionMIPSolver> tgdsa_solver = nullptr;
  /// WGDSA coupled in energy (wgdsa_energy_coupling, or CSDA with charged-particle groups):
  /// one single-group diffusion solver per groupset group, solved in energy order.
  std::vector<std::shared_ptr<DiffusionMIPSolver>> wgdsa_group_solvers;

  struct TwoGridAccelerationInfo
  {
    std::map<unsigned int, TwoGridCollapsedInfo> map_mat_id_2_tginfo;
    EnergyCollapseScheme scheme = EnergyCollapseScheme::JFULL;
    /// Whether the absorption collapsed over this groupset is negative beyond roundoff for any
    /// material assigned to the problem, used by a cell or not. Every rank holds all assigned
    /// materials, so all ranks agree.
    bool has_negative_sig_a = false;
  } tg_acceleration_info_;

  UnknownManager psi_uk_man_;

private:
  void Init(int id);

public:
  static InputParameters GetInputParameters();
};

} // namespace opensn
