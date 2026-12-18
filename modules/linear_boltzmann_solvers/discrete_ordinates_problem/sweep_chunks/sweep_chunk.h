// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/simd/simd.h"
#include "framework/simd/simd_allocator.h"

#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/mass_weighted_source.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/outflow/cell_outflow_view.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/flux_moment_layout.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_view.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset_blocked_vector.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/psi_local_storage.h"
#include <algorithm>
#include <cstddef>
#include <functional>
#include <memory>
#include <span>
#include <utility>
#include <vector>

namespace opensn
{

class DiscreteOrdinatesProblem;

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
             const std::vector<UnitCellMatrices>& unit_cell_matrices,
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
    return SaveAngularFluxEnabled() and not omit_angular_store_ ? &destination_psi_ : nullptr;
  }

  /**
   * Marks the host angular-flux copy stale after a device sweep writes the groupset.
   * The sweep scheduler calls this after EndSweep, when every stream of the sweep has completed.
   * Device sweep chunks override it; host chunks write the host values directly.
   */
  virtual void MarkDestinationPsiChanged() {}

  /// Omit the steady angular store for an intermediate sweep followed by reconstruction.
  void OmitAngularStore(bool omit) { omit_angular_store_ = omit; }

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

  /// Prepare chunk-specific device inputs after the problem's device preparation.
  virtual void PrepareDeviceSweep() {}

  /**
   * Overwrite this groupset's scalar flux moments and outflows with sums over the stored angular
   * flux in a fixed order: angle sets in aggregation order, then their directions.
   *
   * \param angle_agg Angle aggregation of the groupset; its order fixes the summation order.
   */
  virtual void SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg);

  /// Reserve host buffers for this groupset before the first sweep of a solve.
  void ReserveSweepBuffers();

  /// Free host scratch after all sweeps of the solve have completed.
  void FreeSweepBuffers();

  /**
   * Prepares the chunk for a sweep.
   * The sweep scheduler calls this before the first angle set of a sweep, after the destination
   * flux moments of the groupset are zeroed. A chunk with the mass-weighted source computes it
   * here from the current source moments. Otherwise a chunk with compact groupset moments copies
   * the groupset's source moments here.
   */
  virtual void BeginSweep();

  /**
   * Finishes a sweep of the chunk.
   * The sweep scheduler calls this after the last angle set of a sweep. A chunk with compact
   * groupset moments copies the groupset's flux moments to the destination here. A chunk with the
   * mass-weighted source releases its storage here.
   */
  virtual void EndSweep();

  /// Release the mass source without publishing incomplete flux.
  void ReleaseMassWeightedSource() noexcept;

  /**
   * Where a sweep reads the groupset's source moments and adds its flux moments.
   * Moment m of group g of the groupset at node n is entry n * node_stride + m * moment_stride +
   * group_offset + g of both arrays. Initialize it with braces, which zero any members left out.
   * A chunk with the mass-weighted source does not read `source`. It can be nullptr then.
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

  virtual ~SweepChunk();

  /**
   * Functions of type MomentCallbackFunc can be added to the moment_callbacks
   * vector and these can be called from within functions taking a
   * LBSGroupset instance. The intention is that this function can
   * be used as a general interface to retrieve angular flux values
   */
  std::vector<MomentCallbackFunc> moment_callbacks;

protected:
  /// Endpoint scratch and publication for a time-dependent device sweep chunk.
  class DeviceTransientAngularFlux
  {
  public:
    /**
     * Allocate scratch for the groupset if the problem uses deterministic sweeps.
     *
     * \param problem Problem that defines the angular-flux layout.
     * \param groupset_id Groupset whose endpoint flux the scratch holds.
     */
    void Initialize(const DiscreteOrdinatesProblem& problem, std::size_t groupset_id);

    /**
     * Select the endpoint destination for the current sweep.
     *
     * \param chunk Chunk that owns this helper and borrows the stored angular flux.
     * \return Scratch for a deterministic sweep, the stored flux for any other final sweep,
     *         or nullptr if the sweep does not store an endpoint.
     */
    PsiLocalStorage* GetStore(SweepChunk& chunk) const
    {
      if (deterministic_psi_)
        return deterministic_psi_.get();
      return chunk.advance_angular_flux_ ? &chunk.destination_psi_ : nullptr;
    }

    /**
     * Rebuild stage moments and outflows, then publish the endpoint on the final sweep.
     *
     * The scheduler must complete the sweep and copy its endpoint to the host first.
     *
     * \param chunk Chunk whose moments, outflows and stored angular flux are updated.
     * \param angle_agg Angle aggregation that specifies the order of summation.
     * \param theta Time-integration parameter of the theta scheme.
     * \throw std::logic_error If the chunk has no deterministic scratch.
     */
    void
    RebuildDestinations(SweepChunk& chunk, const AngleAggregation& angle_agg, double theta) const;

  private:
    /// Endpoint angular flux for the current deterministic sweep.
    std::unique_ptr<PsiLocalStorage> deterministic_psi_;
  };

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
   * Make the sweeps of this chunk apply the cell mass matrices to the source moments one time.
   *
   * Each sweep then computes M q for each cell, moment and group in BeginSweep(), see
   * ComputeMassWeightedSource(). The kernels read the angular source of a direction from M q and
   * do not apply M to it. This is the same equation, with a different order of sums. In
   * curvilinear geometry M includes the coordinate weight r or r^2. The time-dependent term
   * M psi^n / (v theta dt) depends on the direction, so the kernels still apply M to it for each
   * direction. The chunk uses this only if MassWeightedSourceSavesWork() is true for the
   * directions of the groupset, the moments and the smallest cell. Otherwise this function does
   * nothing. A chunk calls this only if every kernel that it runs reads GetMassWeightedSource()
   * when it is not empty.
   *
   * \param storage Storage that the host chunks of the problem share. A sweep holds it.
   * \param num_threads Number of threads that compute M q. The result does not depend on it.
   */
  void EnableMassWeightedSource(std::shared_ptr<MassWeightedSourceStorage> storage,
                                std::size_t num_threads);

  /**
   * Mass-weighted source of the current sweep.
   *
   * Entry Index(n, m) + g holds M q of moment m and group g of the groupset at node n. Here n is
   * the node index of GetGroupsetMoments(), or MassWeightedSourceNode() for a kernel that reads
   * transport views. `phi` is nullptr.
   *
   * \return The view, or a view with a null `source` if this sweep does not use the mass-weighted
   *         source.
   */
  GroupsetMoments GetMassWeightedSource() const;

  /**
   * Locate the start of a cell in the mass-weighted source.
   *
   * Call only when the sweep has a mass-weighted source.
   *
   * \param cell_transport_view Transport view of the local cell.
   * \return Index of the cell's first node in GetMassWeightedSource().
   */
  std::size_t MassWeightedSourceNode(const CellLBSView& cell_transport_view) const;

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
  const std::vector<UnitCellMatrices>& unit_cell_matrices_;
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
  bool omit_angular_store_ = false;
  /// Number of (node, moment) pairs of the moments; zero until EnableCompactGroupsetMoments.
  std::size_t num_node_moments_ = 0;
  /// Index of node 0, moment 0 of the groupset's first group in the groupset's block.
  std::size_t groupset_base_ = 0;
  /// Distance between consecutive moments of one group, from the flux-moment layout.
  std::size_t moment_stride_ = 0;
  bool compact_groupset_moments_ = false;
  SimdVector<double> compact_source_;
  SimdVector<double> compact_phi_;
  /// Shared storage of the mass-weighted source, or nullptr if the chunk does not use it.
  std::shared_ptr<MassWeightedSourceStorage> mass_source_storage_;
  /// Number of values of the mass-weighted source of the groupset.
  std::size_t mass_source_size_ = 0;
  /// Number of threads that compute the mass-weighted source.
  std::size_t mass_source_num_threads_ = 1;
  /// Mass-weighted source of the current sweep, or nullptr outside a sweep.
  const double* mass_source_ = nullptr;
};

namespace detail
{

/**
 * Evaluate the angular source for one direction, one node, and all groups of a groupset.
 * For each group g, s[g] = sum over m of m2d_row[m] * q_m[g], with q_m = moment(m).
 *
 * Each value starts at zero and adds the moments in increasing m. Full Simd::size blocks start
 * at g = 0, keep the sum in a register, and use one full-width store.
 *
 * \param num_moments Number of source moments.
 * \param gs_size Number of groups.
 * \param m2d_row Moment-to-discrete coefficients for this direction, one per moment.
 * \param moment Callable that returns a pointer to the gs_size values of moment m at the node.
 * \param s Output, gs_size values. It must not overlap the source moments.
 */
template <typename MomentFn>
inline void
ComputeNodeAngularSource(unsigned int num_moments,
                         std::size_t gs_size,
                         const double* m2d_row,
                         const MomentFn& moment,
                         double* __restrict s)
{
  std::size_t g = 0;
  for (; g + Simd::size <= gs_size; g += Simd::size)
  {
    Simd sum(0.0);
    for (unsigned int m = 0; m < num_moments; ++m)
      sum = Simd::Fma(Simd(m2d_row[m]), Simd(moment(m) + g), sum);
    sum.StoreUnaligned(s + g);
  }
  for (; g < gs_size; ++g)
  {
    double sum = 0.0;
    for (unsigned int m = 0; m < num_moments; ++m)
      sum = ScalarMultiplyAdd(m2d_row[m], moment(m)[g], sum);
    s[g] = sum;
  }
}

} // namespace detail

/**
 * Evaluate the angular source of one direction at the nodes of a cell for every group of a
 * groupset: nodal_source[i * gs_size + g] = sum over m of m2d_row[m] * q(i, m, gs_gi + g).
 * `source_moments` is the groupset's block of the source moments.
 *
 * Sum moments in increasing order. Store full SIMD widths from the first group of each node
 * (see detail::ComputeNodeAngularSource).
 * A sweep kernel calls this once per cell and direction and then applies the mass matrix once
 * per group.
 *
 * \param cell_transport_view Transport view of the local cell.
 * \param num_nodes Number of cell nodes.
 * \param num_moments Number of source moments per node.
 * \param gs_gi Index of the first group in the groupset.
 * \param gs_size Number of groups in the groupset.
 * \param m2d_row Moment-to-direction coefficients for this direction.
 * \param source_moments Source moment block of the groupset.
 * \param nodal_source Output buffer with space for num_nodes * gs_size values.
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
  for (std::size_t i = 0; i < num_nodes; ++i)
  {
    const auto moment = [&](unsigned int m) -> const double*
    { return &source_moments[cell_transport_view.MapBlockDOF(i, m, gs_gi)]; };
    detail::ComputeNodeAngularSource(
      num_moments, gs_size, m2d_row, moment, nodal_source + i * gs_size);
  }
}

/**
 * Write the angular source for one direction at each cell node.
 * Entry i * gs_size + g receives the source for group g at node i.
 * This overload uses moments to locate the source moments. The other uses the transport view.
 *
 * \param moments Groupset view of the source moments.
 * \param first_node Index of the first cell node in that view.
 * \param num_nodes Number of cell nodes.
 * \param num_moments Number of source moments per node.
 * \param gs_size Number of groups in the groupset.
 * \param m2d_row Moment-to-discrete coefficients for this direction.
 * \param nodal_source Writable output with num_nodes times gs_size entries.
 */
inline void
ComputeAngularSource(const SweepChunk::GroupsetMoments& moments,
                     std::size_t first_node,
                     std::size_t num_nodes,
                     unsigned int num_moments,
                     std::size_t gs_size,
                     const double* m2d_row,
                     double* nodal_source)
{
  for (std::size_t i = 0; i < num_nodes; ++i)
  {
    const auto moment = [&](unsigned int m) -> const double*
    { return moments.source + moments.Index(first_node + i, m); };
    detail::ComputeNodeAngularSource(
      num_moments, gs_size, m2d_row, moment, nodal_source + i * gs_size);
  }
}

} // namespace opensn
