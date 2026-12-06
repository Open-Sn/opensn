// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/sparse_matrix/sparse_matrix.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include <array>
#include <cstddef>
#include <map>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{

/**
 * The data from which a PointwiseXS is built. The readers fill it; unit tests can fill it
 * directly.
 *
 * Of the properties, num_groups, scattering_order, num_precursors, is_fissionable, temperature,
 * e_bounds, e_upper_bounds and particle_types are used; PointwiseXS sets the others. Every
 * one-dimensional cross section is either empty (not available) or has one value per group.
 */
struct XSData
{
  XSProperties properties;

  std::vector<double> sigma_t;
  /// Computed from sigma_t and the transfer matrices when empty.
  std::vector<double> sigma_a;
  std::vector<double> inv_velocity;
  std::vector<double> energy_deposition;
  std::vector<double> stopping_power;
  std::vector<double> sigma_f;
  std::vector<double> nu_sigma_f;
  std::vector<double> chi;
  std::vector<double> nu_prompt_sigma_f;
  std::vector<double> nu_delayed_sigma_f;

  /// One num_groups x num_groups matrix per Legendre moment (row: to-group, column: from-group).
  std::vector<SparseMatrix> transfer_matrices;
  /// num_groups x num_groups (row: to-group, column: from-group), or empty.
  std::vector<std::vector<double>> production_matrix;
  /// Custom one-dimensional cross sections, by name.
  std::map<std::string, std::vector<double>> custom_xs;
  std::vector<MultiGroupXS::Precursor> precursors;
};

/**
 * Where the values of a PointwiseXS are in its buffer. With G the number of groups, the buffer
 * holds, in order:
 *
 *  1. one G-wide slot per XSSlot, slot k starting at k G, whether or not the data are present;
 *  2. one G-wide slot per custom cross section, in the order of their sorted names;
 *  3. the production matrix, G x G row-major, when it is present;
 *  4. the transfer-matrix values, moment 0 to L, each moment in the storage order of its pattern;
 *  5. once built, the transposed production matrix and the transposed transfer values.
 *
 * The offsets of items 1-3 and of transfer moment 0 depend only on the properties, and the other
 * offsets also on the sparsity patterns, so coherent cross sections with equal patterns have
 * equal layouts.
 */
struct XSLayout
{
  std::size_t num_groups = 0;
  /// Whether each slot holds data.
  std::array<bool, NUM_XS_SLOTS> present{};
  std::size_t num_custom_xs = 0;
  std::size_t production_offset = 0;
  /// G * G, or 0 without a production matrix.
  std::size_t production_size = 0;
  std::size_t transfer_offset = 0;
  /// Offset of each moment's values from transfer_offset, plus the total (num_moments + 1 values).
  std::vector<std::size_t> moment_offsets{0};
  /// The size of items 1-4.
  std::size_t forward_size = 0;
  bool has_transposes = false;
  std::size_t transposed_production_offset = 0;
  /// The transposed moments have the same offsets from here as the forward moments.
  std::size_t transposed_transfer_offset = 0;
  /// The size of the buffer.
  std::size_t size = 0;

  std::size_t GetNumMoments() const { return moment_offsets.size() - 1; }
  std::size_t GetTransferSize() const { return moment_offsets.back(); }
  std::size_t SlotOffset(XSSlot slot) const { return static_cast<std::size_t>(slot) * num_groups; }
  std::size_t SlotSize(XSSlot slot) const
  {
    return present[static_cast<std::size_t>(slot)] ? num_groups : 0;
  }
  std::size_t CustomOffset(std::size_t k) const { return (NUM_XS_SLOTS + k) * num_groups; }

  bool operator==(const XSLayout& other) const = default;
};

/**
 * Cross sections stored at one state: every value in one contiguous buffer at the offsets given
 * by its XSLayout, and the precursors.
 *
 * The getters return non-owning views into the buffer. Scale, ReplaceContents,
 * ExtendTransferSparsity and the first SetAdjointMode(true) rewrite or grow the buffer and
 * invalidate the views taken before. Copies are deep and independent.
 */
class PointwiseXS : public MultiGroupXS
{
public:
  /// An empty cross section, with no groups.
  PointwiseXS() = default;

  /**
   * Builds a cross section from `data`: validates the sizes, computes the absorption cross section
   * when it is empty, packs the values, and computes the derived values (transport, diffusion,
   * removal and within-group scattering).
   * \throws std::invalid_argument If a size does not match the number of groups.
   */
  explicit PointwiseXS(XSData data);

  PointwiseXS(const PointwiseXS&) = default;
  PointwiseXS(PointwiseXS&&) noexcept = default;
  PointwiseXS& operator=(const PointwiseXS&) = default;
  PointwiseXS& operator=(PointwiseXS&&) noexcept = default;
  ~PointwiseXS() override = default;

  /**
   * Scale the cross sections by the specified factor.
   *
   * Scales sigma_t, sigma_a, energy deposition, stopping power, sigma_f, nu_sigma_f,
   * nu_prompt_sigma_f, nu_delayed_sigma_f, the production and transfer matrices and the custom
   * cross sections, then rebuilds the transposes (if built) and the derived values. chi, inverse
   * velocity and precursors are not scaled.
   *
   * @note Scaling factors do not compound. Each time this routine is called, the cross sections
   *       are scaled from the original, unscaled data.
   */
  void Scale(double factor);

  /**
   * Replaces the cross sections of this object with those of other. This object keeps its adjoint
   * mode, and transposes built for the old data are rebuilt from the new data, so that a problem
   * in adjoint mode that uses this object sees the new data.
   */
  void ReplaceContents(PointwiseXS&& other);

  /**
   * Stores the transfer matrices with the sparsity patterns `target`, one per moment. Each target
   * must contain the current pattern of its moment. The values are kept and the new entries are 0,
   * so the derived values do not change. The unscaled data and the transposes, if they exist, are
   * extended the same way. A moment whose target equals its pattern keeps its values in place.
   * \throws std::invalid_argument If the number of targets differs from the number of moments, or a
   *         target is null or does not contain the current pattern.
   */
  void ExtendTransferSparsity(const std::vector<std::shared_ptr<const SparsityPattern>>& target);

  /// Where the values are in the buffer.
  const XSLayout& GetLayout() const { return layout_; }

  /// The buffer described by GetLayout.
  std::span<const double> GetData() const { return data_; }

  /// The sparsity patterns of the transfer matrices, or of their transposes.
  const std::vector<std::shared_ptr<const SparsityPattern>>& GetTransferPatterns(bool adjoint) const
  {
    return adjoint ? transposed_patterns_ : patterns_;
  }

  /// Makes a simple material with a 1-group cross-section set.
  static PointwiseXS CreateSimpleOneGroup(double sigma_t, double c, double velocity = 0.0);
  static PointwiseXS LoadFromOpenSn(const std::string& filename);
  /**
   * Loads multi-group cross sections from a CEPXS-BFP binary file.
   *
   * \param filename Path to the CEPXS-BFP binary file.
   * \param material_id Zero-based index of the material to read from the file.
   * \param csda_format When true, reads the CSDA row layout produced by the modified CEPXS, which
   *        adds stopping power and requires physical energy group bounds. When false, reads the
   *        standard CEPXS row layout and imports no stopping power.
   * \param particle_order Optional particle species for each energy block, in BXSLIB order.
   *        Accepted values are ``photon``, ``electron``, and ``positron``, with at most one block
   *        of each type. When omitted for CSDA data, a single block with nonzero stopping power is
   *        inferred as electrons. A single zero-stopping-power block remains unknown so that void
   *        materials can inherit the species from other materials. Multi-block CSDA libraries
   *        require this argument.
   */
  static PointwiseXS LoadFromCEPXS(const std::string& filename,
                                   int material_id = 0,
                                   bool csda_format = false,
                                   const std::vector<std::string>& particle_order = {});
  /// This method populates transport cross sections from an OpenMC cross-section file.
  static PointwiseXS LoadFromOpenMC(const std::string& file_name,
                                    const std::string& dataset_name,
                                    double temperature,
                                    const std::vector<std::string>& extra_xs_names = {});
  /**
   * Populates the cross section from a combination of others, which may be of any type. The
   * forward data are combined, whatever mode the inputs are in.
   */
  static PointwiseXS
  Combine(const std::vector<std::pair<std::shared_ptr<MultiGroupXS>, double>>& combinations);

protected:
  XSSpan<double> Get1D(XSSlot slot) const override;
  XSSpan<double> CustomXS(std::size_t k) const override;
  TransferMatricesView TransferMatrices(bool adjoint) const override;
  DenseMatrixView ProductionMatrix(bool adjoint) const override;
  XSSpan<Precursor> Precursors() const override { return precursors_; }
  void EnsureTransposes() override;

private:
  /// Computes the transport, diffusion, removal and within-group values from the buffer.
  void ComputeDiffusionParameters();

  /// Builds, or rebuilds, the transposed production and transfer data at the end of the buffer.
  void BuildTransposes();

  /// Computes sigma_a from sigma_t and the P0 transfer matrix.
  static void ComputeAbsorption(XSData& data, std::size_t num_groups);

  std::vector<double> data_;
  /// The unscaled items 1-4 of the buffer, kept from the first Scale on.
  std::vector<double> base_data_;
  XSLayout layout_;
  std::vector<std::shared_ptr<const SparsityPattern>> patterns_;
  std::vector<std::shared_ptr<const SparsityPattern>> transposed_patterns_;
  std::vector<Precursor> precursors_;
};

} // namespace opensn
