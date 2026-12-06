// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/sparse_matrix/sparse_matrix.h"
#include "framework/materials/multi_group_xs/xs_view.h"
#include <cstddef>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{

/// Shared energy group centers and widths, in the units of the supplied cross sections.
struct EnergyGroupStructure
{
  std::vector<double> centers;
  std::vector<double> widths;
};

/// Particle species associated with an imported energy group.
enum class ParticleType
{
  UNKNOWN = 0,
  PHOTON,
  ELECTRON,
  POSITRON
};

/**
 * Returns true when two (upper, lower) group energy bounds agree to a relative tolerance of 1e-5.
 * Import formats store energies with different precision, so bitwise equality could reject
 * identical group structures.
 */
bool EnergyGroupBoundsMatch(const std::pair<double, double>& a, const std::pair<double, double>& b);

/**
 * The one-dimensional, one-value-per-group cross sections. The order is the order of the slots in
 * the buffer of a PointwiseXS.
 */
enum class XSSlot : unsigned int
{
  SIGMA_T = 0,
  SIGMA_A,
  INV_VELOCITY,
  ENERGY_DEPOSITION,
  STOPPING_POWER,
  SIGMA_F,
  NU_SIGMA_F,
  CHI,
  NU_PROMPT_SIGMA_F,
  NU_DELAYED_SIGMA_F,
  // Derived values, computed from the data above
  SIGMA_TR,
  DIFFUSION_COEFF,
  ADJOINT_SIGMA_TR,
  ADJOINT_DIFFUSION_COEFF,
  SIGMA_R,
  SIGMA_S_GTOG,
};

/// The number of XSSlot values.
inline constexpr std::size_t NUM_XS_SLOTS = 16;

/**
 * Properties of a cross section that do not depend on its values: the dimensions of its data and
 * its metadata.
 */
struct XSProperties
{
  /// Total number of groups
  unsigned int num_groups = 0;
  /// Legendre scattering order
  unsigned int scattering_order = 0;
  /// Number of precursors
  unsigned int num_precursors = 0;
  /// Is fissionable?
  bool is_fissionable = false;
  /// Mode of the getters that take no mode argument
  bool adjoint = false;
  /// Whether the derived values (transport, diffusion, removal and within-group data) exist
  bool diffusion_initialized = false;
  /// Evaluation temperature. Not compared by IsCoherentWith: it may be the interpolation variable.
  double temperature = 294.0;
  /// Energy bin boundaries in MeV
  std::vector<double> e_bounds;
  /// Per-group upper bounds for CEPXS libraries; empty for an ordinary group structure.
  std::vector<double> e_upper_bounds;
  /// Per-group CEPXS particle species. Unknown entries represent blocks that could not be inferred.
  std::vector<ParticleType> particle_types;
  /// Names of the custom one-dimensional cross sections, sorted.
  std::vector<std::string> custom_xs_names;

  /**
   * True when the two sets of properties describe data of the same shape and meaning: everything
   * except the temperature and the adjoint mode is equal, with energy bounds compared to a relative
   * tolerance of 1e-5.
   */
  bool IsCoherentWith(const XSProperties& other) const;
};

/**
 * Multigroup cross sections.
 *
 * This abstract class holds the properties of a cross section and gives read-only access to its
 * data through views (see xs_view.h). PointwiseXS stores data; InterpXS computes them from an
 * interpolator at each access. The getters return their views by value. A view returned by a
 * PointwiseXS refers to the cross section's storage; a view returned by an InterpXS owns its
 * values.
 *
 * Getters with an `adjoint` argument return the forward data or their transposes. The getters
 * without it use the mode set by SetAdjointMode. Transposes exist once adjoint mode has been set;
 * before, the adjoint getters return empty views.
 *
 * Nothing here is collective: the cross sections of a rank are independent of other ranks.
 */
class MultiGroupXS
{
public:
  static constexpr double STOPPING_POWER_TOLERANCE = 1.0e-12;
  /// Transport cross-section magnitude below which the diffusion coefficient is bounded.
  static constexpr double TRANSPORT_XS_TOLERANCE = 1.0e-12;
  /// Upper bound on diffusion coefficients in void and near-void groups.
  static constexpr double MAX_DIFFUSION_COEFFICIENT = 1.0 / (3.0 * TRANSPORT_XS_TOLERANCE);

  /// A struct containing data for a delayed neutron precursor.
  struct Precursor
  {
    double decay_constant = 0.0;
    double fractional_yield = 0.0;
    std::vector<double> emission_spectrum;
  };

  virtual ~MultiGroupXS() = default;

  /// The properties of this cross section.
  const XSProperties& GetProperties() const { return properties_; }

  /**
   * Exports the cross-section information to OpenSn format.
   *
   * \param file_name The name of the file to save the cross sections to.
   * \param fission_scaling A factor to scale fission data to. This is generally equal to \f$
   *        1/k_{eff} \f$. Generally, this is done to create exactly critical cross sections for a
   *        transient initial condition.
   */
  void ExportToOpenSnXSFile(const std::string& file_name, double fission_scaling = 1.0) const;

  unsigned int GetNumGroups() const { return properties_.num_groups; }

  unsigned int GetScatteringOrder() const { return properties_.scattering_order; }

  unsigned int GetNumPrecursors() const { return properties_.num_precursors; }

  bool IsFissionable() const { return properties_.is_fissionable; }

  /**
   * Sets the mode of the getters that take no mode argument. Entering adjoint mode builds the
   * transposed transfer and production matrices if they do not exist yet. Once built, they are
   * kept current when the data change.
   *
   * @note LBS problems pass their own mode to the getters, so problems that share this object can
   *       run in different modes. A problem in adjoint mode sets adjoint mode here so that the
   *       transposes exist.
   * @note For a PointwiseXS, building the transposes grows its storage, which invalidates the views
   *       taken before.
   */
  void SetAdjointMode(bool val)
  {
    if (val)
      EnsureTransposes();
    properties_.adjoint = val;
  }

  bool GetAdjointMode() const { return properties_.adjoint; }

  XSSpan<double> GetSigmaTotal() const { return Get1D(XSSlot::SIGMA_T); }

  XSSpan<double> GetSigmaAbsorption() const { return Get1D(XSSlot::SIGMA_A); }

  XSSpan<double> GetEnergyDeposition() const { return Get1D(XSSlot::ENERGY_DEPOSITION); }

  XSSpan<double> GetStoppingPower() const { return Get1D(XSSlot::STOPPING_POWER); }

  const std::vector<ParticleType>& GetParticleTypes() const { return properties_.particle_types; }

  /// Returns contiguous half-open ranges of groups with nonzero stopping power.
  std::vector<std::pair<unsigned int, unsigned int>> GetStoppingPowerGroupRanges() const;

  /// Returns the transfer matrices in the mode set by SetAdjointMode.
  TransferMatricesView GetTransferMatrices() const
  {
    return GetTransferMatrices(properties_.adjoint);
  }

  /**
   * Returns the transfer matrices, or their transposes when adjoint is true. The transposes exist
   * once adjoint mode has been set.
   */
  TransferMatricesView GetTransferMatrices(bool adjoint) const { return TransferMatrices(adjoint); }

  /// Returns the moment-ell transfer matrix in the mode set by SetAdjointMode.
  SparseMatrixView GetTransferMatrix(unsigned int ell) const
  {
    return GetTransferMatrix(ell, properties_.adjoint);
  }

  /**
   * Returns the moment-ell transfer matrix, or its transpose when adjoint is true.
   * \throws std::out_of_range If the matrix does not exist.
   */
  SparseMatrixView GetTransferMatrix(unsigned int ell, bool adjoint) const
  {
    return TransferMatrix(ell, adjoint);
  }

  XSSpan<double> GetChi() const { return Get1D(XSSlot::CHI); }

  XSSpan<double> GetSigmaFission() const { return Get1D(XSSlot::SIGMA_F); }

  XSSpan<double> GetNuSigmaF() const { return Get1D(XSSlot::NU_SIGMA_F); }

  XSSpan<double> GetNuPromptSigmaF() const { return Get1D(XSSlot::NU_PROMPT_SIGMA_F); }

  XSSpan<double> GetNuDelayedSigmaF() const { return Get1D(XSSlot::NU_DELAYED_SIGMA_F); }

  /**
   * @note The LBS source and fission-production routines assume this matrix represents
   * prompt production when delayed-neutrons are enabled, and add delayed production
   * from nu_delayed_sigma_f separately. If the production matrix ever includes delayed
   * contributions, those routines must be updated to avoid double counting.
   *
   * Returns the matrix in the mode set by SetAdjointMode.
   */
  DenseMatrixView GetProductionMatrix() const { return GetProductionMatrix(properties_.adjoint); }

  /// Returns the production matrix, or its transpose when adjoint is true.
  DenseMatrixView GetProductionMatrix(bool adjoint) const { return ProductionMatrix(adjoint); }

  XSSpan<Precursor> GetPrecursors() const { return Precursors(); }

  XSSpan<double> GetInverseVelocity() const { return Get1D(XSSlot::INV_VELOCITY); }

  bool DiffusionInitialized() const { return properties_.diffusion_initialized; }

  /**
   * Returns the transport cross section sigma_t - sum of P1 out-scatter, of the transposed P1
   * matrix when adjoint is true.
   */
  XSSpan<double> GetSigmaTransport(bool adjoint) const
  {
    return Get1D(adjoint ? XSSlot::ADJOINT_SIGMA_TR : XSSlot::SIGMA_TR);
  }

  /// Returns the diffusion coefficient 1/(3 sigma_tr) for the forward or the adjoint mode.
  XSSpan<double> GetDiffusionCoefficient(bool adjoint) const
  {
    return Get1D(adjoint ? XSSlot::ADJOINT_DIFFUSION_COEFF : XSSlot::DIFFUSION_COEFF);
  }

  XSSpan<double> GetSigmaRemoval() const { return Get1D(XSSlot::SIGMA_R); }

  XSSpan<double> GetSigmaSGtoG() const { return Get1D(XSSlot::SIGMA_S_GTOG); }

  /// Returns a one-dimensional cross section by its slot. An empty view means it is not available.
  XSSpan<double> GetXS(XSSlot slot) const { return Get1D(slot); }

  std::vector<double> GetDeltaE() const;

  /// Returns true when a complete energy group structure is available.
  bool HasEnergyGroupBounds() const
  {
    return properties_.e_bounds.size() == static_cast<size_t>(properties_.num_groups) + 1 and
           (properties_.e_upper_bounds.empty() or
            properties_.e_upper_bounds.size() == properties_.num_groups);
  }

  /**
   * Returns the upper and lower energy bounds of group g in the imported energy units.
   * This accounts for the shared maximum energy at CEPXS particle-species transitions.
   * Throws std::out_of_range if group bounds are unavailable or g is out of range.
   */
  std::pair<double, double> GetEnergyGroupBounds(unsigned int g) const;

  /**
   * Resolves one energy group structure from a collection of material cross sections.
   * Materials may omit their group structure, but all supplied structures must have
   * identical per-group bounds. At least one complete structure is required.
   */
  static EnergyGroupStructure
  ResolveEnergyGroupStructure(const std::map<unsigned int, std::shared_ptr<MultiGroupXS>>& xs_map,
                              unsigned int num_groups);

  /// Computes the per-group collision energy-loss coefficients for this material.
  std::vector<double>
  ComputeCollisionEnergyLossCoefficients(const EnergyGroupStructure& energy) const;

  bool HasCustomXS(const std::string& name) const;

  /**
   * Returns the custom one-dimensional cross section `name`.
   * \throws std::runtime_error If there is no such cross section.
   */
  XSSpan<double> GetCustomXS(const std::string& name) const;

  std::vector<std::string> GetCustomXSNames() const { return properties_.custom_xs_names; }

  /**
   * Returns a one-dimensional cross section by its name: "sigma_t", "sigma_a",
   * "energy_deposition", "stopping_power", "sigma_f", "nu_sigma_f", "chi", "inv_velocity" or the
   * name of a custom cross section. An empty view means that the cross section is not available.
   * \throws std::logic_error If the name is unknown.
   */
  XSSpan<double> GetByName(const std::string& xs_name) const;

protected:
  MultiGroupXS() = default;
  explicit MultiGroupXS(XSProperties properties) : properties_(std::move(properties)) {}
  MultiGroupXS(const MultiGroupXS&) = default;
  MultiGroupXS(MultiGroupXS&&) noexcept = default;
  MultiGroupXS& operator=(const MultiGroupXS&) = default;
  MultiGroupXS& operator=(MultiGroupXS&&) noexcept = default;

  /// Mutable properties, for the derived classes.
  XSProperties& MutableProperties() { return properties_; }

  /// A one-dimensional cross section. An empty view means it is not available.
  virtual XSSpan<double> Get1D(XSSlot slot) const = 0;
  /// The custom cross section with index `k` in GetCustomXSNames.
  virtual XSSpan<double> CustomXS(std::size_t k) const = 0;
  virtual TransferMatricesView TransferMatrices(bool adjoint) const = 0;
  /// The moment-ell transfer matrix. The default takes it from TransferMatrices.
  virtual SparseMatrixView TransferMatrix(unsigned int ell, bool adjoint) const
  {
    return TransferMatrices(adjoint).at(ell);
  }
  virtual DenseMatrixView ProductionMatrix(bool adjoint) const = 0;
  virtual XSSpan<Precursor> Precursors() const = 0;
  /// Builds the transposed data if they do not exist yet.
  virtual void EnsureTransposes() = 0;

private:
  XSProperties properties_;
};

} // namespace opensn
