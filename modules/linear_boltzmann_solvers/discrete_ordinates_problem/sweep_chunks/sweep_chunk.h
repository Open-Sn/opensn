// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/math/spatial_discretization/finite_element/unit_cell_matrix_store.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/outflow/cell_outflow_view.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/flux_moment_layout.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_view.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset_blocked_vector.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/psi_local_storage.h"
#include <algorithm>
#include <functional>
#include <span>
#include <utility>
#include <vector>

namespace opensn
{

/// Sweep work function
class SweepChunk
{
public:
  /// Convenient typdef for the moment call back function. See moment_callbacks.
  using MomentCallbackFunc = std::function<void(SweepChunk* sweeper, AngleSet* angle_set)>;

  /**
   * `destination_phi` and `source_moments` are the problem's flux-moment vectors, and
   * `flux_block` is the groupset's block in them. The chunk reads and writes only that block, and
   * fetches it with FetchFluxBlocks at the start of each sweep, because a solver may redirect it.
   */
  SweepChunk(GroupsetBlockedVector& destination_phi,
             PsiLocalStorage& destination_psi,
             const std::shared_ptr<Mesh>& grid,
             const SpatialDiscretization& discretization,
             const UnitCellMatrixStore& unit_cell_matrices,
             const std::vector<CellLBSView>& cell_transport_views,
             std::vector<CellOutflowView>& cell_outflow_views,
             const GroupsetBlockedVector& source_moments,
             std::size_t flux_block,
             const LBSGroupset& groupset,
             const BlockID2XSMap& xs,
             unsigned int num_moments,
             unsigned int max_num_cell_dofs,
             unsigned int min_num_cell_dofs)
    : grid_(grid),
      discretization_(discretization),
      unit_cell_matrices_(unit_cell_matrices),
      cell_transport_views_(cell_transport_views),
      cell_outflow_views_(cell_outflow_views),
      source_moments_owner_(source_moments),
      groupset_(groupset),
      xs_(xs),
      num_moments_(num_moments),
      max_num_cell_dofs_(max_num_cell_dofs),
      min_num_cell_dofs_(min_num_cell_dofs),
      destination_phi_owner_(destination_phi),
      flux_block_(flux_block),
      destination_psi_(destination_psi),
      cell_(nullptr)
  {
  }

  /**
   * Fetches the current groupset blocks of the scalar flux and source moments, which the kernels
   * index with CellLBSView::MapBlockDOF. Call it on the main thread before a sweep, and not while
   * kernels run.
   */
  void FetchFluxBlocks()
  {
    destination_phi_ = destination_phi_owner_.Block(flux_block_);
    source_moments_ = std::as_const(source_moments_owner_).Block(flux_block_);
  }

  /// Sweep chunks should override this.
  virtual void Sweep(AngleSet& angle_set);

  /// Block of the groupset in the flux-moment vectors.
  std::size_t GetFluxBlock() const { return flux_block_; }

  /// Sets the currently active angleset.
  virtual void SetAngleSet(AngleSet& angle_set);

  /// Sets the active cell for cell-by-cell sweeps.
  void SetCell(Cell const* cell_ptr);

  /**
   * Zero the portion of the output flux moments vector corresponding to the groupset for this
   * sweep chunk.
   */
  virtual void ZeroDestinationPhi();

  /**
   * Sets the groupset's output angular flux to zero before a sweep. A time-dependent chunk keeps
   * psi^n there, which every sweep of a time step reads, so it is left unchanged. A chunk whose
   * sweeps overwrite every value they store may skip the clear.
   */
  virtual void ZeroDestinationPsi()
  {
    if (not IsTimeDependent())
      destination_psi_.Zero(groupset_.id);
  }

  /// Returns true if the groupset's angular flux storage is allocated.
  bool SaveAngularFluxEnabled() const { return destination_psi_.IsAllocated(groupset_.id); }

  /**
   * Returns the angular-flux storage that the current sweep writes, with the layout of
   * destination_psi_, or nullptr if the sweep writes none. A steady-state sweep writes
   * destination_psi_ when it is allocated.
   */
  virtual PsiLocalStorage* GetAngularFluxStore()
  {
    return SaveAngularFluxEnabled() ? &destination_psi_ : nullptr;
  }

  /**
   * Copies the groupset's angular flux from the device to the host.
   * The sweep scheduler calls this after EndSweep, when every stream of the sweep has completed.
   * Device sweep chunks override it; host chunks write the host values directly.
   */
  virtual void CopyDestinationPsiToHost() {}

  /// Activates or deactivates the surface src flag.
  void SetBoundarySourceActiveFlag(bool flag_value) { surface_source_active_ = flag_value; }

  /// Returns the surface src-active flag.
  bool IsSurfaceSourceActive() const { return surface_source_active_; }

  /// Include contribution from previous psi_n in RHS source term
  void IncludeRHSTimeTerm(bool status) { include_rhs_time_term_ = status; }

  /**
   * Makes the sweeps of a time-dependent chunk overwrite the stored angular flux psi^n with
   * psi^{n+1}. Otherwise they read psi^n and leave it unchanged, so that every sweep of a time step
   * reads the same psi^n. Only the last sweep of a step sets it. Steady-state chunks ignore it.
   */
  void AdvanceAngularFlux(bool status) { advance_angular_flux_ = status; }

  /// Returns whether the chunk sweeps a step of the time-dependent theta scheme.
  virtual bool IsTimeDependent() const { return false; }

  /**
   * Overwrite this groupset's scalar flux moments and outflows with sums over the stored angular
   * flux in a fixed order: angle sets in aggregation order, then their directions.
   *
   * \param angle_agg Angle aggregation of the groupset; its order fixes the summation order.
   */
  virtual void SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg);

  /**
   * Prepares the chunk for a sweep.
   * The sweep scheduler calls this before the first angle set of a sweep, after the destination
   * flux moments of the groupset are zeroed. A chunk with compact groupset moments copies the
   * groupset's source moments here.
   */
  virtual void BeginSweep();

  /**
   * Finishes a sweep of the chunk.
   * The sweep scheduler calls this after the last angle set of a sweep. A chunk with compact
   * groupset moments copies the groupset's flux moments to the destination here.
   */
  virtual void EndSweep();

  /**
   * Where a sweep reads the groupset's source moments and adds its flux moments.
   * Moment m of group g of the groupset at node n is entry n * node_stride + m * moment_stride +
   * group_offset + g of both arrays. Initialize it with braces, which zero any members left out.
   */
  struct GroupsetMoments
  {
    const double* source;
    double* phi;
    std::size_t node_stride;
    std::size_t moment_stride;
    std::size_t group_offset;

    /// Index of moment m of the groupset's first group at node n.
    std::size_t Index(std::size_t n, unsigned int m) const
    {
      return n * node_stride + m * moment_stride + group_offset;
    }
  };

  virtual ~SweepChunk() = default;

  /**
   * Functions of type MomentCallbackFunc can be added to the moment_callbacks
   * vector and these can be called from within functions taking a
   * LBSGroupset instance. The intention is that this function can
   * be used as a general interface to retrieve angular flux values
   */
  std::vector<MomentCallbackFunc> moment_callbacks;

protected:
  /**
   * Makes the sweeps of this chunk use contiguous copies of the groupset's moments.
   * When `layout` does not store the groupset's moments of a node together, that is, when the
   * moment stride of the groupset exceeds its group count, a sweep reads the groupset's source
   * moments from, and adds its flux moments to, contiguous copies of the groupset's part of the
   * moments. The moments of a node then lie together, so a kernel reads them in fewer memory
   * accesses. The copies exist only during a sweep. A chunk enables this only if every kernel it
   * runs reads the moments through GetGroupsetMoments(). `layout` is the layout of the
   * flux-moment vectors whose groupset block the chunk sweeps.
   */
  void EnableCompactGroupsetMoments(const FluxMomentLayout& layout);

  /**
   * Where the current sweep reads the source moments and adds the flux moments, within the
   * groupset blocks fetched by FetchFluxBlocks. Call it during a sweep.
   */
  GroupsetMoments GetGroupsetMoments();

  /**
   * Overwrite the scalar flux moments and outflows with fixed-order sums over destination_psi_.
   *
   * \param angle_agg Angle aggregation of the groupset; its order fixes the summation order.
   */
  void ComputeDestinationsFromAngularFlux(const AngleAggregation& angle_agg);

  /**
   * Overwrite the scalar flux moments and outflows of a time-dependent sweep.
   *
   * The moments are those of psi^{n+theta} = theta psi^{n+1} + (1 - theta) psi^n. The
   * combination is evaluated value by value.
   *
   * \param angle_agg Angle aggregation of the groupset; its order fixes the summation order.
   * \param psi_new Angular flux psi^{n+1} of the sweep, with the layout of destination_psi_.
   * \param psi_old Angular flux psi^n at the start of the time step.
   * \param theta Time-integration parameter of the theta scheme.
   */
  void ComputeTimeDependentDestinationsFromAngularFlux(const AngleAggregation& angle_agg,
                                                       const PsiLocalStorage& psi_new,
                                                       const PsiLocalStorage& psi_old,
                                                       double theta);

  const std::shared_ptr<Mesh> grid_;
  const SpatialDiscretization& discretization_;
  const UnitCellMatrixStore& unit_cell_matrices_;
  const std::vector<CellLBSView>& cell_transport_views_;
  std::vector<CellOutflowView>& cell_outflow_views_;
  const GroupsetBlockedVector& source_moments_owner_;
  /// Groupset block of the source moments, set by FetchFluxBlocks.
  std::span<const double> source_moments_;
  const LBSGroupset& groupset_;
  const BlockID2XSMap& xs_;
  const unsigned int num_moments_;
  const unsigned int max_num_cell_dofs_;
  const unsigned int min_num_cell_dofs_;
  GroupsetBlockedVector& destination_phi_owner_;
  const std::size_t flux_block_;
  /// Groupset block of the scalar flux moments, set by FetchFluxBlocks.
  std::span<double> destination_phi_;
  PsiLocalStorage& destination_psi_;
  bool surface_source_active_ = false;
  bool include_rhs_time_term_ = true;
  /// See AdvanceAngularFlux().
  bool advance_angular_flux_ = false;
  const Cell* cell_;

private:
  /// Number of (node, moment) pairs of the moments; zero until EnableCompactGroupsetMoments.
  std::size_t num_node_moments_ = 0;
  /// Index of node 0, moment 0 of the groupset's first group in the groupset's block.
  std::size_t groupset_base_ = 0;
  /// Distance between consecutive moments of one group, from the flux-moment layout.
  std::size_t moment_stride_ = 0;
  bool compact_groupset_moments_ = false;
  std::vector<double> compact_source_;
  std::vector<double> compact_phi_;
};

/**
 * Evaluate the angular source of one direction at the nodes of a cell for every group of a
 * groupset: nodal_source[i * gs_size + g] = sum over m of m2d_row[m] * q(i, m, gs_gi + g).
 * `source_moments` is the groupset's block of the source moments.
 *
 * The source moments of a node are contiguous in memory, ordered by moment and then by group, so
 * this reads them in memory order. The moments are summed in increasing order. A sweep kernel
 * calls this once per cell and direction and then applies the mass matrix once per group, not
 * once per moment. `nodal_source` must hold num_nodes * gs_size values.
 */
inline void
ComputeAngularSource(const CellLBSView& cell_transport_view,
                     std::size_t num_nodes,
                     unsigned int num_moments,
                     unsigned int gs_gi,
                     std::size_t gs_size,
                     const double* m2d_row,
                     std::span<const double> source_moments,
                     double* nodal_source)
{
  std::fill_n(nodal_source, num_nodes * gs_size, 0.0);
  for (std::size_t i = 0; i < num_nodes; ++i)
  {
    double* __restrict s_i = nodal_source + i * gs_size;
    for (unsigned int m = 0; m < num_moments; ++m)
    {
      const double w = m2d_row[m];
      const double* __restrict q = &source_moments[cell_transport_view.MapBlockDOF(i, m, gs_gi)];
      for (std::size_t g = 0; g < gs_size; ++g)
        s_i[g] += w * q[g];
    }
  }
}

/**
 * Evaluate the angular source of one direction at the nodes of a cell for the groups [g0, g1) of
 * a groupset: nodal_source[i * (g1 - g0) + g - g0] = sum over m of m2d_row[m] * q(i, m, gs_gi + g).
 * This is ComputeAngularSource for one block of groups, with the same order of operations, so it
 * gives the same values for those groups. `nodal_source` must hold num_nodes * (g1 - g0) values.
 */
inline void
ComputeAngularSourceBlock(const CellLBSView& cell_transport_view,
                          std::size_t num_nodes,
                          unsigned int num_moments,
                          unsigned int gs_gi,
                          std::size_t g0,
                          std::size_t g1,
                          const double* m2d_row,
                          std::span<const double> source_moments,
                          double* nodal_source)
{
  const std::size_t block_len = g1 - g0;
  std::fill_n(nodal_source, num_nodes * block_len, 0.0);
  for (std::size_t i = 0; i < num_nodes; ++i)
  {
    double* __restrict s_i = nodal_source + i * block_len;
    for (unsigned int m = 0; m < num_moments; ++m)
    {
      const double w = m2d_row[m];
      const double* __restrict q =
        &source_moments[cell_transport_view.MapBlockDOF(i, m, gs_gi)] + g0;
      for (std::size_t k = 0; k < block_len; ++k)
        s_i[k] += w * q[k];
    }
  }
}

} // namespace opensn
