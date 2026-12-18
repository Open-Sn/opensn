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
 * Owns buffers for the current problem layout.
 * Uploads finish before a call returns. Kernels run on the null stream. The sweep streams wait for
 * them (see OrderSourceBeforeSweep).
 */
class MaterialSourceCarrier
{
public:
  /**
   * Device source assembler for a discrete ordinates problem.
   * \param problem Problem that supplies the local mesh, moments, and group layout.
   */
  explicit MaterialSourceCarrier(LBSProblem& problem);
  /**
   * Set the scalar flux base for device power-iteration fission.
   * \param problem Problem that owns the flux and source state.
   * \param input Input flux moments in host layout.
   * \param scale Fission source multiplier.
   */
  void
  SetPIFissionBase(DiscreteOrdinatesProblem& problem, std::span<const double> input, double scale);
  /// Clear the active power-iteration fission base.
  void ClearPIFissionBase() { pi_base_active_ = false; }

  const double* ActivePIFissionBase() const { return pi_base_active_ ? pi_base_.get() : nullptr; }

  /**
   * Clear the active fission base if the problem's source moments differ from it.
   * \param problem Problem that owns the source moments.
   */
  void CheckPIFissionBase(const LBSProblem& problem);
  /// Inputs for one device source assembly.
  /// True when the material terms can be assembled with the current solver settings.
  bool Supports(const LBSProblem& problem, SourceFlags terms) const;

  /// Assemble one block before sweep preparation, optionally adding to an existing source.
  void Apply(const LBSGroupset& groupset,
             const GroupsetBlockedSpan<const double>& phi,
             SourceFlags terms,
             const double* own_block_device,
             std::span<const double> initial_block,
             const double* initial_block_device);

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
    /// Callback that prepares the destination for the sweep.
    const DiscreteOrdinatesProblem::SweepPreparation& prepare;
    /// Device scalar flux base for power-iteration fission.
    const double* pi_base = nullptr;
    /// Whether to preserve the host source base in the assembly.
    bool host_base = false;
    /// Multiplier for the fission source.
    double fission_scale = 1.0;
    /// Optional inputs for material assembly outside the sweep.
    const GroupsetBlockedSpan<const double>* flux = nullptr;
    const double* own_device = nullptr;
    std::span<const double> initial{};
    const double* initial_device = nullptr;
  };

  /**
   * Assemble source moments for one groupset on the device.
   * \param request Source scopes, inputs, and sweep preparation data.
   */
  void Assemble(const AssemblyRequest& request);

  /**
   * Get the host buffer for projected fixed-source moments.
   * \return Mutable buffer owned by the assembler.
   */
  std::vector<double>& ProjectedFixedSource();
  /**
   * Copies the swept flux of block `block` from the device flux of the sweep to the device copy of
   * phi_old, with the content token of the host phi_new block that the sweep result was just
   * downloaded to. A solver that then copies phi_new to phi_old with CopyBlockFrom gives phi_old
   * the same token, and the next source evaluation sends nothing. A redirected phi_new block has no
   * token, and the device copy is kept.
   */
  void CaptureFlux(DiscreteOrdinatesProblem& problem, std::size_t block);
  /**
   * Makes the work submitted to `stream` after this call start after the last source evaluation.
   * Does nothing when `waited` is that evaluation or there is none. See OrderSourceBeforeSweep.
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
   * Orders the source kernels on `stream` before the sweep kernels, without a wait of the host.
   *
   * The source records an event on its stream after its last kernel. Each sweep stream waits for
   * the event before its first launch after the source (WaitBeforeSweep), so one record and one
   * wait per sweep stream replace a host wait. The PI fission base runs on the same stream before
   * the source kernels, so the event also covers it. Host reads of the source moments use copies on
   * the same stream, which run after the source.
   */
  void OrderSourceBeforeSweep(caribou::Stream& stream);
  /**
   * Make the fixed-source moments available on the device.
   * \param fixed Host moments and their upload key.
   */
  void AcquireFixed(const FixedSource& fixed);
  /**
   * Makes block `block` of the device copy of phi_old equal to the current storage of the block.
   * Sends the block only when its content token differs from the token of the device copy or is
   * zero. Builds without NDEBUG compare the device copy with the host block when they skip the
   * send.
   */
  void AcquireFlux(const GroupsetBlockedVector& phi, std::size_t block);
  /**
   * Get device views of the fission production tables.
   * \return Views valid while the current production tables remain allocated.
   */
  gpu_kernel::ProductionTables GetProduction() const;

  /// Upload a changed inventory and return the device view of the previous precursor source.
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
   * Mean transfer and production entries that one output of the groupset reads: the scattering
   * row entries in the read ranges, weighted by the nodes of each material and the order of each
   * moment, and the production entries of the P0 outputs. A production entry has no column, so it
   * counts as 8/12 of a transfer entry.
   */
  double EntriesPerOutput(const PreparedSource& source) const;
  /// Mean global accesses of one output other than the flux and transfer reads.
  static double AccessesPerOutput(const PreparedSource& source);
  void LaunchProductionSums(const gpu_kernel::ProductionTables& production,
                            const gpu_kernel::FluxMoments& phi,
                            std::size_t nodes,
                            unsigned int groups,
                            unsigned int first,
                            unsigned int end,
                            bool across,
                            bool within,
                            caribou::Stream& stream);
  void RefreshProduction(unsigned int groups,
                         bool delayed,
                         bool adjoint,
                         std::optional<double> effective_dt = {});
  void RefreshScattering(const LBSProblem& problem, unsigned int groups, bool adjoint);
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

  std::vector<std::pair<unsigned int, unsigned int>> packed_groupsets_;
  /// Device bounds of the within- and across-groupset transfer rows.
  caribou::DeviceMemory<DeviceSourceRowRanges> ranges_;
  std::vector<std::vector<std::size_t>> scatter_inputs_;
  /// Host counts of within- and across-groupset transfer entries.
  std::vector<std::uint64_t> row_within_, row_across_;
  std::vector<unsigned char> material_kind_;
  /// Device production representation for each material.
  caribou::DeviceMemory<unsigned char> production_kind_;
  /// Device factors and sums for separable production.
  caribou::DeviceMemory<double> production_factors_, production_sum_;
  std::vector<std::size_t> material_nodes_;
  /// Device order of the nodes used by tiled source assembly.
  caribou::DeviceMemory<unsigned int> tile_order_;
  /// Cached device tile layouts keyed by nodes per tile.
  std::map<unsigned int, Tiles> tiles_;
  /// Content token of each block of the device copy of phi_old; 0 when unknown.
  std::vector<std::uint64_t> flux_tokens_;
  /// Event after the last source evaluation, and the number of that evaluation (0 before any).
  std::optional<caribou::Event> source_event_;
  /// Sequence number of the last recorded source evaluation.
  std::uint64_t evaluation_ = 0;
  /// Shared memory budget for the tiled source kernel in bytes.
  std::size_t tile_bytes_ = 0;
  /// Number of lanes per native warp or wavefront.
  LBSProblem& owner_;
  unsigned int Blocks(std::size_t count) const;
  unsigned int warp_ = 0;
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
