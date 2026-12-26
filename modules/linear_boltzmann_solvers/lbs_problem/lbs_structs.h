// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/math.h"
#include <chrono>
#include <map>
#include <filesystem>
#include <memory>

namespace opensn
{

using BlockID2XSMap = std::map<unsigned int, std::shared_ptr<MultiGroupXS>>;

enum class LBSBoundaryType
{
  VACUUM = 1,     ///< Zero for all angles, space
  ISOTROPIC = 2,  ///< One value for all angles, homogenous in space
  REFLECTING = 3, ///< Reflecting boundary condition about a normal
  ARBITRARY = 4   ///< Complex different for each angle and face node
};

/// Order in which the across-groupset iteration solves the groupsets.
enum class AGSGroupsetOrder
{
  ASCENDING = 0,  ///< Groupset 0 first, from high to low energy.
  DESCENDING = 1, ///< The last groupset first, from low to high energy.
  AUTO = 2        ///< Ascending in forward mode and descending in adjoint mode.
};

/// Convergence check of the across-groupset iteration.
enum class AGSConvergenceCheck
{
  RESIDUAL = 0,  ///< Largest residual of the iterate that a groupset solve starts from.
  POINTWISE = 1, ///< Largest change of any flux moment relative to the local flux.
  L2 = 2         ///< Absolute L2 norm of the change of all flux moments.
};

enum class PhiSTLOption
{
  PHI_OLD = 1,
  PHI_NEW = 2
};

/// Restart read/write policy and derived per-rank paths.
struct LBSRestartOptions
{
  bool writes_enabled = false;
  bool write_delayed_psi = true;
  bool write_angular_flux = true;
  std::filesystem::path read_path;
  std::filesystem::path read_initial_condition_path;
  std::filesystem::path write_path;
  std::chrono::time_point<std::chrono::system_clock> last_write_time;
  std::chrono::seconds write_time_interval = std::chrono::seconds(0);

  bool IsWriteDue() const
  {
    if (write_time_interval <= std::chrono::seconds(0))
      return false;

    const auto elapsed = std::chrono::system_clock::now() - last_write_time;
    return elapsed >= write_time_interval;
  }

  void MarkWriteComplete() { last_write_time = std::chrono::system_clock::now(); }
};

/// Struct for storing LBS options.
struct LBSOptions
{
  int max_mpi_message_size = 4194304;
  /// Maximum number of posted, incomplete sweep sends per rank in CPU AAH sweeps (0: no limit).
  int max_mpi_outstanding_sends = 0;

  LBSRestartOptions restart;

  /// Delayed-neutron precursor treatment. Unless use_precursors_given, this follows whether the
  /// active cross sections have a fissionable material, and is updated when they change.
  bool use_precursors = true;
  /// Whether the user gave use_precursors (or its alias delayed_neutrons).
  bool use_precursors_given = false;
  bool use_src_moments = false;
  bool save_angular_flux = false;
  /// Flag for rebuilding flux moments and outflows from stored angular fluxes in a fixed order.
  bool deterministic_sweeps = false;
  /// Accept a quadrature that aliases a large part of the scattering source
  /// (DiscreteOrdinatesProblem only).
  bool allow_quadrature_aliasing = false;

  bool adjoint = false;

  bool verbose_inner_iterations = true;
  bool verbose_outer_iterations = true;

  double power_default_kappa = 3.20435e-11; // 200MeV to Joule

  bool csda_enabled = false;

  /// Transport cross section (1/cm) below which a group of a material is void for the diffusion
  /// acceleration methods (see DiscreteOrdinatesProblem::GetDSADiffusionCoefficient).
  double dsa_void_sigma_tr = MultiGroupXS::TRANSPORT_XS_TOLERANCE;

  /// Flag for the fused all-at-once GPU scheduler for AAH sweeps (DiscreteOrdinatesProblem only).
  bool fused_aao_sweep = false;
  /// Number of fused runs that may be in flight at once on each rank with fused_aao_sweep.
  unsigned int fused_aao_lanes = 8;
  /// Additional cap on the thread budget for sweep setup. Zero uses the full budget.
  unsigned int sweep_setup_threads = 0;
  /// Requested number of sweep workers on each rank for each groupset of a GPU CBC sweep.
  unsigned int gpu_cbc_sweep_workers = 8;

  std::string field_function_prefix_option = "prefix";
  std::string field_function_prefix; // Default is empty

  LBSOptions() = default;
};

} // namespace opensn
