// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/ndarray.h"
#include "framework/mesh/logical_volume/logical_volume.h"
#include "framework/parameters/input_parameters.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace opensn
{

class CrossSectionSensitivityPostprocessor
{
public:
  enum class SensitivityType
  {
    SIGMA_T,
    SCATTER,
    PRODUCTION
  };

  explicit CrossSectionSensitivityPostprocessor(const InputParameters& params);

  /**
   * Computes the sensitivities. If it throws, the values and the scaling state of the previous
   * call are kept.
   */
  void Execute();
  void ApplyKEigenvalueScaling(double k_eff);

  /**
   * The sensitivities, one row per spatial restriction and one column per selected group,
   * scattering moment, or production coefficient. The array is owned by the postprocessor and
   * keeps the same storage for its lifetime: Execute and ApplyKEigenvalueScaling update it in
   * place.
   */
  const NDArray<double, 2>& GetValue() const;

private:
  void CreateSpatialRestriction();
  void CreateEnergyRestriction();
  std::vector<std::uint32_t> GetLogicalVolumeCellIDs(std::shared_ptr<LogicalVolume> log_vol) const;
  void CreateScatteringMomentRestriction();

  /**
   * One angular-flux term of a sigma_t sensitivity: the problem's angular flux, borrowed, or
   * angular fluxes read from a file, owned.
   *
   * A borrowed term reads the problem's storage in place. It is valid only while that storage is
   * neither reconfigured nor released, that is within the Execute call that loaded it. Reading a
   * file into the other term does not change the problem's storage.
   */
  struct AngularFluxTerm
  {
    /// The problem's angular flux, for a term taken from the current state. Not owned.
    const PsiLocalStorage* resident = nullptr;
    /// The angular flux of each groupset in nodal order, for a term read from a file.
    std::vector<std::vector<double>> file_values;

    /// Number of groupsets of the term.
    std::size_t GetNumGroupsets() const;

    /// Number of local values of a groupset: nodes times directions times groups.
    std::size_t GetGroupsetSize(std::size_t groupset_id) const;

    /**
     * Copies the values of a groupset at the nodes of one local cell into `values`, ordered
     * node > direction > group (groupset-local index), and resizes `values` to fit them.
     */
    void GatherCell(const Cell& cell,
                    const SpatialDiscretization& discretization,
                    const LBSGroupset& groupset,
                    std::vector<double>& values) const;
  };

  /**
   * Loads the forward and adjoint angular fluxes. A term with no file prefix borrows the
   * problem's angular flux, which must be stored for every groupset; a term with a prefix reads
   * the file. Throws std::invalid_argument if a term may not come from the current state or the
   * terms do not match.
   */
  void LoadAngularFluxes(AngularFluxTerm& forward, AngularFluxTerm& adjoint);

  /**
   * Loads the forward and adjoint flux moments and returns read-only views of them, forward
   * first. A term with a file prefix is read into `forward_storage` or `adjoint_storage`. A term
   * with no prefix is a view of the problem's flux moments, read in place, and its storage stays
   * empty. A view is valid while its storage vector lives and the problem's flux moments are
   * neither resized nor replaced, that is within the calling Execute or ApplyKEigenvalueScaling.
   * Reading a file into the other storage does not change the problem's flux moments.
   */
  std::pair<std::span<const double>, std::span<const double>>
  LoadFluxMoments(std::vector<double>& forward_storage, std::vector<double>& adjoint_storage);

  std::vector<double> ComputeTotalSensitivity(const std::vector<std::uint32_t>& cell_local_ids,
                                              const AngularFluxTerm& forward_psi,
                                              const AngularFluxTerm& adjoint_psi) const;

  std::vector<double> ComputeScatterSensitivity(const std::vector<std::uint32_t>& cell_local_ids,
                                                std::span<const double> forward_phi,
                                                std::span<const double> adjoint_phi) const;

  std::vector<double> ComputeProductionSensitivity(const std::vector<std::uint32_t>& cell_local_ids,
                                                   std::span<const double> forward_phi,
                                                   std::span<const double> adjoint_phi) const;

  double ComputeFissionDenominator(std::span<const double> forward_phi,
                                   std::span<const double> adjoint_phi) const;

  /**
   * The forward fission production matrix that the problem's solvers apply, dense and row-major
   * (destination group g, source group g'): the production matrix, plus the delayed production
   * when the problem includes delayed neutrons.
   */
  std::vector<double> GetFissionProductionMatrix(const MultiGroupXS& xs) const;
  void ScaleForKEigenvalueSensitivity(double k_eff, double denominator);

  void ValidateSelectedCoefficient() const;

  std::shared_ptr<DiscreteOrdinatesProblem> do_problem_;
  std::vector<int> block_ids_;
  std::vector<std::shared_ptr<LogicalVolume>> logical_volumes_;
  std::vector<std::vector<std::uint32_t>> cell_local_ids_;
  std::vector<unsigned int> groups_;

  SensitivityType sensitivity_type_ = SensitivityType::SIGMA_T;
  NDArray<double, 2> values_;
  /// Whether values_ holds the result of Execute, and whether it has been scaled to k.
  bool executed_ = false;
  bool k_eigenvalue_scaled_ = false;

  std::optional<unsigned int> selected_group_;
  std::optional<unsigned int> ell_;
  std::optional<unsigned int> from_group_;
  std::optional<unsigned int> to_group_;
  std::vector<unsigned int> scattering_moments_;

  std::string forward_flux_moments_prefix_;
  std::string adjoint_flux_moments_prefix_;
  std::string forward_angular_fluxes_prefix_;
  std::string adjoint_angular_fluxes_prefix_;
  bool flux_moments_single_file_ = false;
  bool relative_ = false;

public:
  static InputParameters GetInputParameters();
  static std::shared_ptr<CrossSectionSensitivityPostprocessor> Create(const ParameterBlock& params);
};

} // namespace opensn
