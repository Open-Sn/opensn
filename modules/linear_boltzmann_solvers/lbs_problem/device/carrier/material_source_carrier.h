// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/material_source_plan.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/fixed_source_transfer.h"
#include "caribou/event.hpp"
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace opensn
{

namespace gpu_kernel
{
struct FluxMoments;
struct ProductionTables;
struct PreviousPrecursorSource;
} // namespace gpu_kernel

/**
 * Device assembler and buffers for the material source moments of one problem layout.
 * Uploads finish before a call returns. Kernels run on the null stream. The sweep streams wait for
 * them (see OrderSourceBeforeSweep).
 */
class MaterialSourceCarrier
{
public:
  /**
   * Device source assembler for a discrete ordinates problem.
   * \param problem Problem that supplies the local mesh, moments, and group layout.
   * \throw std::logic_error If the node, moment, or group layout is inconsistent.
   */
  explicit MaterialSourceCarrier(LBSProblem& problem);
  /**
   * Set the scalar flux base for device power-iteration fission.
   * \param problem Problem that owns the flux and source state.
   * \param input Input flux moments in host layout.
   * \param scale Fission source multiplier.
   * \throw std::logic_error If the input or the source moments do not match the problem layout.
   */
  void
  SetPIFissionBase(DiscreteOrdinatesProblem& problem, std::span<const double> input, double scale);
  /// Clear the active power-iteration fission base.
  void ClearPIFissionBase() { pi_base_active_ = false; }

  /**
   * Get the active power-iteration fission base.
   * \return Device address of the base, or null if it is inactive.
   */
  const double* ActivePIFissionBase() const { return pi_base_active_ ? pi_base_.get() : nullptr; }

  /**
   * Clear the active fission base if the problem's source moments differ from it.
   * \param problem Problem that owns the source moments.
   */
  void CheckPIFissionBase(const LBSProblem& problem);

  /**
   * Check whether the assembler can build the source terms.
   * \param problem Problem that owns the time-dependent mode.
   * \param terms Source terms of the evaluation.
   * \return True for scattering and fission terms, and for previous precursors in a transient.
   * False without such a term or with any other term.
   */
  bool Supports(const LBSProblem& problem, SourceFlags terms) const;

  /**
   * Assemble one block before sweep preparation, optionally adding to an existing source.
   * The result replaces the block in the device copy of the source moments.
   * \param groupset Destination groupset.
   * \param phi Host flux moments of every groupset.
   * \param terms Source terms to assemble.
   * \param own_block_device Device copy of the groupset's own flux block, or null.
   * \param initial_block Host source to add to, or empty.
   * \param initial_block_device Device source to add to, or null.
   * \throw std::invalid_argument If the groupset or a block does not match the problem layout.
   */
  void Apply(const LBSGroupset& groupset,
             const GroupsetBlockedSpan<const double>& phi,
             SourceFlags terms,
             const double* own_block_device,
             std::span<const double> initial_block,
             const double* initial_block_device);

  /// Inputs for one device source assembly.
  struct AssemblyRequest
  {
    /// Destination groupset for the source moments.
    const LBSGroupset& groupset;
    /// Source terms to include in the evaluation.
    SourceFlags flags;
    /// Time step times the transient stage weight, if applicable.
    std::optional<double> effective_dt;
    /// Host fixed-source values to upload when the request includes a fixed source.
    const FixedSource* fixed = nullptr;
    /// Device scalar flux base for power-iteration fission.
    const double* pi_base = nullptr;
    /// Whether to preserve the host source base in the assembly.
    bool host_base = false;
    /// Multiplier for the fission source.
    double fission_scale = 1.0;
    /// Host flux moments to use instead of phi_old, or null.
    const GroupsetBlockedSpan<const double>* flux = nullptr;
    /// Device copy of the groupset's own block of `flux`, or null.
    const double* own_device = nullptr;
    /// Host source base of the destination block, or empty.
    std::span<const double> initial{};
    /// Device source base of the destination block, or null.
    const double* initial_device = nullptr;
  };

  /**
   * Assemble source moments for one groupset on the device.
   * \param request Source scopes and inputs.
   * \throw std::invalid_argument If the request does not match the problem.
   * \throw std::logic_error If the flux or source storage does not match the problem layout.
   */
  void Assemble(const AssemblyRequest& request);

  /**
   * Clear and get the host buffer for projected fixed-source moments.
   * \return Mutable buffer owned by the assembler.
   */
  std::vector<double>& ProjectedFixedSource();
  /**
   * Copy the swept flux of block `block` from the device flux of the sweep to the device copy of
   * phi_old, with the content token of the host phi_new block that the sweep result was just
   * downloaded to. A solver that then copies phi_new to phi_old with CopyBlockFrom gives phi_old
   * the same token, and the next source evaluation sends nothing. A redirected phi_new block has no
   * token, and the device copy is kept.
   *
   * \param problem Problem that owns the flux moments.
   * \param block Block index.
   * \throw std::logic_error If the device flux does not match the problem layout.
   */
  void CaptureFlux(DiscreteOrdinatesProblem& problem, std::size_t block);
  /**
   * Order the work on the null stream before the sweep kernels, without a wait of the host.
   *
   * Record an event after the source kernels and the clears of the sweep results. Each sweep
   * stream waits for the event before its first launch of the sweep (WaitBeforeSweep), so one
   * record and one wait per sweep stream replace a host wait. The PI fission base runs on the same
   * stream before the source kernels, so the event also covers it. Host reads of the source moments
   * use copies on the same stream, which run after the source.
   */
  void OrderSourceBeforeSweep();

  /**
   * Make the work submitted to `stream` after this call start after the last
   * OrderSourceBeforeSweep. Do nothing when `waited` is that call or there is none.
   *
   * \param stream Sweep stream.
   * \param waited Number of the last call that the stream waited for. The function updates it.
   */
  void WaitBeforeSweep(caribou::Stream& stream, std::uint64_t& waited);

private:
  struct PreparedSource;
  struct KernelSelection;

  /**
   * Prepare the source tables and launch arguments for one evaluation.
   * \param request Source assembly request.
   * \return Prepared device source data, or an empty value when no kernel is required.
   */
  std::optional<PreparedSource> RefreshTables(const AssemblyRequest& request);
  /**
   * Choose a source kernel for the prepared transfer tables.
   * \param prepared Source arguments and statistics for the current evaluation.
   * \return Kernel choice for this evaluation.
   */
  KernelSelection SelectKernel(const PreparedSource& prepared) const;
  /**
   * Launch the selected source kernel on the given stream.
   * \param prepared Tables and buffers for this evaluation.
   * \param kernel Source kernel selection.
   * \param stream Device stream on which to enqueue the work.
   */
  void
  Launch(const PreparedSource& prepared, const KernelSelection& kernel, caribou::Stream& stream);

  /**
   * Make the fixed-source moments available on the device.
   * \param fixed Host moments and their upload key.
   */
  void AcquireFixed(const FixedSource& fixed);
  /**
   * Make block `block` of the device copy of phi_old equal to the current storage of the block.
   * Send the block only when its content token differs from the token of the device copy or is
   * zero. Builds without NDEBUG compare the device copy with the host block when they skip the
   * send.
   *
   * \param phi Host flux moments.
   * \param block Block index.
   * \throw std::logic_error If the comparison finds a difference.
   */
  void AcquireFlux(const GroupsetBlockedVector& phi, std::size_t block);
  /**
   * Get device views of the fission production tables.
   * \return Views valid while the current production tables remain allocated.
   */
  gpu_kernel::ProductionTables GetProduction() const;

  /**
   * Upload a changed inventory and return the device view of the previous precursor source.
   * \return View of the source, empty without precursor coefficients.
   * \throw std::logic_error If the precursor inventory does not match the local nodes.
   */
  gpu_kernel::PreviousPrecursorSource RefreshPreviousPrecursors();
  /// Tiles of at most `tile_nodes` nodes of one material, built once for each tile size.
  struct Tiles
  {
    /// Number of tiles in this layout.
    std::size_t count = 0;
    /// Device arrays of node offsets, node counts, and material indices by tile.
    caribou::DeviceMemory<unsigned int> start, size, material;
  };

  /**
   * Count the tiles needed to cover local nodes by material.
   * \param tile_nodes Maximum number of nodes per tile.
   * \return Number of tiles.
   */
  std::size_t CountTiles(unsigned int tile_nodes) const;
  /**
   * Get or construct the source tile layout for a tile size.
   * \param tile_nodes Maximum number of nodes per tile.
   * \return Layout owned by the assembler.
   */
  const Tiles& GetTiles(unsigned int tile_nodes);
  /**
   * Compute the mean number of transfer and production entries that one output of the groupset
   * reads: the scattering row entries in the read ranges, weighted by the nodes of each material
   * and the order of each moment, and the production entries of the P0 outputs. A production entry
   * has no column, so it counts as 8/12 of a transfer entry.
   *
   * \param source Source arguments and statistics for the current evaluation.
   * \return Mean number of entries.
   */
  double EntriesPerOutput(const PreparedSource& source) const;
  /**
   * Compute the mean number of global accesses of one output besides the flux and transfer reads.
   * \param source Source arguments and statistics for the current evaluation.
   * \return Mean number of accesses.
   */
  static double AccessesPerOutput(const PreparedSource& source);
  /**
   * Launch the kernel that sums the weighted flux of each node for factored production.
   * The sums go to production_sum_.
   * \param production Device views of the production tables.
   * \param phi Device view of the flux moments.
   * \param nodes Number of local nodes.
   * \param groups Number of groups in the problem.
   * \param first First group of the groupset.
   * \param end End of the groups of the groupset, exclusive.
   * \param across Whether to include source groups outside the groupset.
   * \param within Whether to include source groups in the groupset.
   * \param stream Device stream on which to enqueue the work.
   */
  void LaunchProductionSums(const gpu_kernel::ProductionTables& production,
                            const gpu_kernel::FluxMoments& phi,
                            std::size_t nodes,
                            unsigned int groups,
                            unsigned int first,
                            unsigned int end,
                            bool across,
                            bool within,
                            caribou::Stream& stream);
  /**
   * Rebuild the production and precursor tables if the cross sections or an argument changed.
   * \param groups Number of groups in the problem.
   * \param delayed Whether to include delayed production.
   * \param adjoint Whether to transpose the production matrices.
   * \param effective_dt Time step times the transient stage weight, or empty in steady state.
   * \throw std::invalid_argument If the cross sections have too few groups.
   */
  void RefreshProduction(unsigned int groups,
                         bool delayed,
                         bool adjoint,
                         std::optional<double> effective_dt = {});
  /**
   * Rebuild the transfer tables if the cross sections, the groupsets, or the mode changed.
   * \param problem Problem that supplies the groupsets and cross sections.
   * \param groups Number of groups in the problem.
   * \param adjoint Whether to transpose the transfer matrices.
   * \throw std::runtime_error If the cross sections have too few groups.
   */
  void RefreshScattering(const LBSProblem& problem, unsigned int groups, bool adjoint);
  /**
   * Upload the scattering order of each moment if it changed.
   * \param map Harmonic indices of each moment.
   * \param moments Number of moments in the problem.
   * \throw std::logic_error If the map does not match the moments or the scattering orders.
   */
  void RefreshHarmonics(const std::vector<AngularQuadrature::HarmonicIndices>& map,
                        unsigned int moments);
  /// Local flux-moment unknowns, nodes x moments x groups.
  std::size_t extent_ = 0;
  /// Number of scattering orders represented by the transfer rows.
  std::size_t orders_ = 0;
  /// Materials referenced by the local cells.
  std::vector<const MultiGroupXS*> materials_;
  /// Entries of a whole flux-moment vector, the unknowns and the pad entries between blocks.
  std::size_t num_local_dofs_ = 0;
  /// Scattering revisions used to build the current transfer tables.
  std::vector<std::uint64_t> revisions_;
  /// Host buffer for the projected fixed source.
  std::vector<double> projected_fixed_;
  /// State of the last fixed-source upload.
  FixedSourceTransfer fixed_transfer_;
  /// Scattering order for each flux moment.
  std::vector<unsigned int> moment_orders_;
  /// Device material indices, transfer row offsets, and groupset layout.
  caribou::DeviceMemory<std::size_t> material_, offsets_, group_base_, group_stride_;
  /// Device source group indices and moment scattering orders.
  caribou::DeviceMemory<unsigned int> columns_, ell_;
  /// Device scattering coefficients, input flux moments, and fixed-source moments.
  caribou::DeviceMemory<double> scattering_, phi_, fixed_;
  /// Production revisions used to build the current tables.
  std::vector<std::uint64_t> production_revisions_;
  /// Device offsets into the material production tables.
  caribou::DeviceMemory<std::size_t> production_offsets_;
  /// Device production coefficients and power-iteration fission base.
  caribou::DeviceMemory<double> production_, pi_base_;
  /// Host scalar-moment input for the power-iteration fission base.
  std::vector<double> pi_scalar_;
  /// Host snapshot of the previous precursor concentrations.
  std::vector<double> precursor_snapshot_;
  /// Device previous precursor concentrations and emission coefficients.
  caribou::DeviceMemory<double> precursor_old_, precursor_coefficients_;
  /// Device offsets into the precursor emission coefficients.
  caribou::DeviceMemory<std::size_t> precursor_offsets_;
  /// Effective time step used to construct the current production tables.
  std::optional<double> packed_effective_dt_;
  /// First and last group of each groupset in the current transfer tables.
  std::vector<std::pair<unsigned int, unsigned int>> packed_groupsets_;
  /// Device bounds of the within- and across-groupset transfer rows.
  caribou::DeviceMemory<DeviceSourceRowRanges> ranges_;
  /// Sorted source groupset indices read by each destination groupset.
  std::vector<std::vector<std::size_t>> scatter_inputs_;
  /// Host counts of within- and across-groupset transfer entries.
  std::vector<std::uint64_t> row_within_, row_across_;
  /// Host copy of the production representation of each material.
  std::vector<unsigned char> material_kind_;
  /// Device production representation for each material.
  caribou::DeviceMemory<unsigned char> production_kind_;
  /// Device factors and sums for separable production.
  caribou::DeviceMemory<double> production_factors_, production_sum_;
  /// Start of the nodes of each material in tile_order_, followed by the node count.
  std::vector<std::size_t> material_nodes_;
  /// Device order of the nodes used by tiled source assembly.
  caribou::DeviceMemory<unsigned int> tile_order_;
  /// Cached device tile layouts keyed by nodes per tile.
  std::map<unsigned int, Tiles> tiles_;
  /// Content token of each block of the device copy of phi_old; 0 when unknown.
  std::vector<std::uint64_t> flux_tokens_;
  /// Event of the last OrderSourceBeforeSweep.
  std::optional<caribou::Event> source_event_;
  /// Number of the last OrderSourceBeforeSweep call, or zero before any.
  std::uint64_t evaluation_ = 0;
  /// Shared memory budget for the tiled source kernel in bytes.
  std::size_t tile_bytes_ = 0;
  /// Problem that owns the flux moments and the layout.
  LBSProblem& owner_;
  /**
   * Compute the block count for a grid-stride loop.
   * \param count Number of work items.
   * \return Block count, or zero without work.
   */
  unsigned int Blocks(std::size_t count) const;
  /// Number of lanes per native warp or wavefront.
  unsigned int warp_ = 0;
  /// Largest block count of one launch.
  unsigned int max_grid_blocks_ = 0;
  /// Adjoint and delayed settings used to construct the cached tables.
  std::optional<bool> packed_adjoint_, packed_delayed_, packed_production_adjoint_;
  /// Whether the device moment orders match the quadrature.
  bool harmonics_current_ = false;
  /// Whether source assembly uses the power-iteration fission base.
  bool pi_base_active_ = false;
  /// Whether the production tables contain a factored material.
  bool has_factored_ = false;
  /// Whether the source kernel can use 32-bit indices.
  bool index32_ = false;
};

} // namespace opensn
