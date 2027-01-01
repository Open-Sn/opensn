// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/sparse_matrix/sparse_matrix.h"
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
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
  POSITRON,
  NEUTRON
};

/// Returns the lower-case name of a particle species: "unknown" for ParticleType::UNKNOWN.
std::string ParticleTypeName(ParticleType type);

/**
 * Returns the particle species with the given lower-case name, one of "neutron", "photon",
 * "electron", and "positron", or no value for any other name.
 */
std::optional<ParticleType> ParticleTypeFromName(const std::string& name);

class MultiGroupXS
{
public:
  static constexpr double STOPPING_POWER_TOLERANCE = 1.0e-12;
  /**
   * Transport cross-section magnitude below which a group is void in the diffusion acceleration
   * methods. Such groups get D = MAX_DIFFUSION_COEFFICIENT here. It is also the default of the
   * problem option dsa_void_sigma_tr, below which a DiscreteOrdinatesProblem replaces the
   * coefficient with a length of its geometry
   * (DiscreteOrdinatesProblem::GetDSADiffusionCoefficient).
   */
  static constexpr double TRANSPORT_XS_TOLERANCE = 1.0e-12;
  /// Upper bound on diffusion coefficients in void and near-void groups.
  static constexpr double MAX_DIFFUSION_COEFFICIENT = 1.0 / (3.0 * TRANSPORT_XS_TOLERANCE);

  MultiGroupXS()
    : num_groups_(0),
      scattering_order_(0),
      num_precursors_(0),
      is_fissionable_(false),
      adjoint_(false),
      scaling_factor_(1.0),
      diffusion_initialized_(false)
  {
  }

  /// A struct containing data for a delayed neutron precursor.
  struct Precursor
  {
    double decay_constant = 0.0;
    double fractional_yield = 0.0;
    std::vector<double> emission_spectrum;
  };

  /**
   * Scale the cross sections by the specified factor.
   *
   * @note Scaling factors do not compound. Each time this routine is called, the cross sections
   *       are scaled from the original, unscaled data.
   * @note After problem setup, call SetBlockID2XSMap collectively with the updated map before
   *       the next accelerated solve. Scaling does not rebuild diffusion operators.
   */
  void Scale(double factor);

  /**
   * Replaces the cross sections of this object with those of other. This object keeps its adjoint
   * mode, and transposes built for the old data are rebuilt from the new data, so that a problem
   * in adjoint mode that uses this object sees the new data.
   * @note After problem setup, call SetBlockID2XSMap collectively with the updated map before
   *       the next accelerated solve. Replacement does not rebuild diffusion operators.
   */
  void ReplaceContents(MultiGroupXS&& other);

  double GetScaleFactor() const { return scaling_factor_; }

  /**
   * Scale, ReplaceContents and assignment advance this object's revision. Moving from an
   * object also advances its revision. A change invalidates cached copies of the data.
   */
  std::uint64_t GetRevision() const { return revision_.value; }

  /**
   * Exports the cross-section information to OpenSn format.
   *
   * \param file_name The name of the file to save the cross sections to.
   * \param fission_scaling A factor to scale fission data to. This is generally equal to \f$
   *        1/k_{eff} \f$. Generally, this is done to create exactly critical cross sections for a
   *        transient initial condition.
   *
   * A PARTICLE_TYPES section is written when every group has a known particle species. The
   * native format accepts only a nonnegative SIGMA_A, so an absorption with a negative entry is
   * omitted and inferred again by the reader; the export then throws std::logic_error unless that
   * inference, with the particle types written, gives the absorption back within 1e-12 of the
   * largest magnitude of the total, the absorption and the inferred value of each group.
   */
  void ExportToOpenSnXSFile(const std::string& file_name, double fission_scaling = 1.0) const;

  unsigned int GetNumGroups() const { return num_groups_; }

  unsigned int GetScatteringOrder() const { return scattering_order_; }

  unsigned int GetNumPrecursors() const { return num_precursors_; }

  bool IsFissionable() const { return is_fissionable_; }

  /**
   * Sets the mode of the getters that take no mode argument. Entering adjoint mode builds the
   * transposed transfer and production matrices if they do not exist yet. Once built, Scale and
   * ReplaceContents keep them current in either mode.
   *
   * @note LBS problems pass their own mode to the getters, so problems that share this object can
   *       run in different modes. A problem in adjoint mode sets adjoint mode here so that the
   *       transposes exist.
   */
  void SetAdjointMode(bool val)
  {
    if (val and not transposes_initialized_)
      TransposeTransferAndProduction();
    adjoint_ = val;
  }

  bool GetAdjointMode() const { return adjoint_; }

  const std::vector<double>& GetSigmaTotal() const { return sigma_t_; }

  const std::vector<double>& GetSigmaAbsorption() const { return sigma_a_; }

  const std::vector<double>& GetEnergyDeposition() const { return energy_deposition_; }
  const std::vector<double>& GetStoppingPower() const { return stopping_power_; }
  const std::vector<ParticleType>& GetParticleTypes() const { return particle_types_; }

  /**
   * Checks that fission data vanish in every group whose species in particle_types is known and
   * not neutron; groups of unknown species and groups beyond particle_types are not checked. Each
   * entry of data names a per-group fission quantity, and matrix, named matrix_name, is a
   * production matrix [to group][from group]. Throws std::invalid_argument for the first nonzero
   * value in such a group. Photofission and photons born in fission are not supported.
   */
  static void CheckFissionParticleTypes(
    const std::vector<ParticleType>& particle_types,
    const std::vector<std::pair<std::string, const std::vector<double>*>>& data,
    const std::string& matrix_name,
    const std::vector<std::vector<double>>& matrix);

  /**
   * Applies CheckFissionParticleTypes with the given particle_types, which need not be this
   * object's, to this object's fission data: sigma_f, nu_sigma_f and its prompt and delayed parts,
   * chi, the precursors' emission spectra, and the production matrix.
   */
  void CheckFissionData(const std::vector<ParticleType>& particle_types) const;

  /// Returns half-open ranges of consecutive nonzero stopping powers within each species.
  std::vector<std::pair<unsigned int, unsigned int>> GetStoppingPowerGroupRanges() const;

  /// Returns the transfer matrices in the mode set by SetAdjointMode.
  const std::vector<SparseMatrix>& GetTransferMatrices() const
  {
    return GetTransferMatrices(adjoint_);
  }

  /**
   * Returns the transfer matrices, or their transposes when adjoint is true. The transposes exist
   * once adjoint mode has been set.
   */
  const std::vector<SparseMatrix>& GetTransferMatrices(bool adjoint) const
  {
    return adjoint ? transposed_transfer_matrices_ : transfer_matrices_;
  }

  /// Returns the moment-ell transfer matrix in the mode set by SetAdjointMode.
  const SparseMatrix& GetTransferMatrix(unsigned int ell) const
  {
    return GetTransferMatrix(ell, adjoint_);
  }

  /// Returns the moment-ell transfer matrix, or its transpose when adjoint is true.
  const SparseMatrix& GetTransferMatrix(unsigned int ell, bool adjoint) const
  {
    return adjoint ? transposed_transfer_matrices_.at(ell) : transfer_matrices_.at(ell);
  }

  const std::vector<double>& GetChi() const { return chi_; }

  const std::vector<double>& GetSigmaFission() const { return sigma_f_; }

  const std::vector<double>& GetNuSigmaF() const { return nu_sigma_f_; }

  const std::vector<double>& GetNuPromptSigmaF() const { return nu_prompt_sigma_f_; }

  const std::vector<double>& GetNuDelayedSigmaF() const { return nu_delayed_sigma_f_; }

  /**
   * @note The LBS source and fission-production routines assume this matrix represents
   * prompt production when delayed-neutrons are enabled, and add delayed production
   * from nu_delayed_sigma_f separately. If production_matrix_ ever includes delayed
   * contributions, those routines must be updated to avoid double counting.
   *
   * Returns the matrix in the mode set by SetAdjointMode.
   */
  const std::vector<std::vector<double>>& GetProductionMatrix() const
  {
    return GetProductionMatrix(adjoint_);
  }

  /// Returns the production matrix, or its transpose when adjoint is true.
  const std::vector<std::vector<double>>& GetProductionMatrix(bool adjoint) const
  {
    return adjoint ? transposed_production_matrix_ : production_matrix_;
  }

  const std::vector<Precursor>& GetPrecursors() const { return precursors_; }

  const std::vector<double>& GetInverseVelocity() const { return inv_velocity_; }

  bool DiffusionInitialized() const { return diffusion_initialized_; }

  /**
   * Returns the transport cross section sigma_t - sum of P1 out-scatter, of the transposed P1
   * matrix when adjoint is true.
   */
  const std::vector<double>& GetSigmaTransport(bool adjoint) const
  {
    return adjoint ? adjoint_sigma_tr_ : sigma_tr_;
  }

  /**
   * Returns the diffusion coefficient 1/(3 sigma_tr) for the forward or the adjoint mode, limited
   * to MAX_DIFFUSION_COEFFICIENT.
   */
  const std::vector<double>& GetDiffusionCoefficient(bool adjoint) const
  {
    return adjoint ? adjoint_diffusion_coeff_ : diffusion_coeff_;
  }

  const std::vector<double>& GetSigmaRemoval() const { return sigma_r_; }

  const std::vector<double>& GetSigmaSGtoG() const { return sigma_s_gtog_; }
  std::vector<double> GetDeltaE() const;

  /// Returns true when a complete energy group structure is available.
  bool HasEnergyGroupBounds() const
  {
    return e_bounds_.size() == static_cast<size_t>(num_groups_) + 1 and
           (e_upper_bounds_.empty() or e_upper_bounds_.size() == num_groups_);
  }

  /**
   * Returns the upper and lower energy bounds of group g in the imported energy units.
   * This accounts for the shared maximum energy at CEPXS particle-species transitions.
   * Throws std::out_of_range if group bounds are unavailable or g is out of range.
   */
  std::pair<double, double> GetEnergyGroupBounds(unsigned int g) const;

  /**
   * Returns true when two (upper, lower) group energy bounds agree to a relative tolerance of
   * 1e-5. Import formats store energies with different precision, so bitwise equality could
   * reject identical group structures.
   */
  static bool EnergyGroupBoundsMatch(const std::pair<double, double>& a,
                                     const std::pair<double, double>& b);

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
  const std::vector<double>& GetCustomXS(const std::string& name) const;
  std::vector<std::string> GetCustomXSNames() const;

  const std::vector<double>* GetByName(const std::string& xs_name) const;

private:
  /// Total number of groups
  unsigned int num_groups_;
  /// Legendre scattering order
  unsigned int scattering_order_;
  /// Number of precursors
  unsigned int num_precursors_;
  /// Is fissionable?
  bool is_fissionable_;
  /// Can be used for adjoint calculations
  bool adjoint_;
  /// An arbitrary scaling factor
  double scaling_factor_ = 1.0;
  /// Assignment invalidates caches of the destination even when both revisions were equal.
  struct Revision
  {
    std::uint64_t value = 0;

    Revision() = default;
    Revision(const Revision&) = default;
    Revision(Revision&& other) noexcept : value(other.value) { ++other.value; }
    Revision& operator=(const Revision& /*other*/) noexcept
    {
      ++value;
      return *this;
    }
    Revision& operator=(Revision&& other) noexcept
    {
      ++value;
      if (this != &other)
        ++other.value;
      return *this;
    }
  };
  /// Advanced by every change to the cross sections. See GetRevision.
  Revision revision_;
  /// Evaluation temperature
  double temperature_ = 294.0;
  /// Energy bin boundaries in MeV
  std::vector<double> e_bounds_;
  /// Per-group upper bounds for CEPXS libraries; empty for an ordinary group structure.
  std::vector<double> e_upper_bounds_;
  /// Per-group particle species, from a CEPXS library, the PARTICLE_TYPES section of a native
  /// file, or the particle_types argument of LoadFromOpenMC. Unknown entries represent CEPXS
  /// blocks that could not be inferred.
  std::vector<ParticleType> particle_types_;
  /// Total cross section
  std::vector<double> sigma_t_;
  /// Absorption cross section
  std::vector<double> sigma_a_;
  /// Energy deposition cross section
  std::vector<double> energy_deposition_;
  /// Stopping power used by CSDA charged-particle transport
  std::vector<double> stopping_power_;
  /// Fission cross section
  std::vector<double> sigma_f_;
  /// Neutron production due to fission
  std::vector<double> nu_sigma_f_;
  /// Neutron fission spectrum
  std::vector<double> chi_;
  /// Prompt neutron production due to fission
  std::vector<double> nu_prompt_sigma_f_;
  /// Delayed neutron production due to fission
  std::vector<double> nu_delayed_sigma_f_;
  /// Inverse velocity
  std::vector<double> inv_velocity_;
  std::vector<Precursor> precursors_;
  /// Sparse scattering matrix
  std::vector<SparseMatrix> transfer_matrices_;
  std::vector<SparseMatrix> transposed_transfer_matrices_;
  /**
   * Neutron production matrix used by transport source assembly.
   * See GetProductionMatrix note regarding prompt-vs-delayed semantics.
   */
  std::vector<std::vector<double>> production_matrix_;
  std::vector<std::vector<double>> transposed_production_matrix_;
  /// Whether the transposes have been built. They are then rebuilt whenever the data change.
  bool transposes_initialized_ = false;

  // Diffusion quantities
  bool diffusion_initialized_;
  /// Transport cross section
  std::vector<double> sigma_tr_;
  /// Transport corrected diffusion coefficient
  std::vector<double> diffusion_coeff_;
  /// Transport cross section and diffusion coefficient of the transposed (adjoint) scattering
  std::vector<double> adjoint_sigma_tr_;
  std::vector<double> adjoint_diffusion_coeff_;
  /// Removal cross section
  std::vector<double> sigma_r_;
  /// Within-group scattering cross section
  std::vector<double> sigma_s_gtog_;

  std::map<std::string, std::vector<double>> custom_xs_;

  bool base_xs_initialized_ = false;
  std::vector<double> base_sigma_t_;
  std::vector<double> base_sigma_a_;
  std::vector<double> base_energy_deposition_;
  std::vector<double> base_stopping_power_;
  std::vector<double> base_sigma_f_;
  std::vector<double> base_nu_sigma_f_;
  std::vector<double> base_nu_prompt_sigma_f_;
  std::vector<double> base_nu_delayed_sigma_f_;
  std::vector<std::vector<double>> base_production_matrix_;
  std::vector<SparseMatrix> base_transfer_matrices_;
  std::map<std::string, std::vector<double>> base_custom_xs_;

  void Reset();

  /**
   * Infers the absorption cross section: sigma_t for a pure absorber, else sigma_t minus the
   * zeroth-moment transfers out of each group. With particle types, only the transfers to groups
   * of the same species are subtracted; an unknown entry matches only unknown entries.
   */
  void ComputeAbsorption();

  /// The absorption that ComputeAbsorption infers with the given particle types (empty for none).
  std::vector<double> InferAbsorption(const std::vector<ParticleType>& particle_types) const;

  /**
   * Logs one warning if the absorption read from file_name, whose groups have particle types,
   * differs from the inferred one by more than 1e-4 of the total cross section in any group. It
   * gives the largest difference. The file's values are kept.
   */
  void WarnAbsorptionMismatch(const std::string& file_name) const;

  void ComputeDiffusionParameters();

  void TransposeTransferAndProduction();

  void InitializeBaseXS();

public:
  /// Makes a simple material with a 1-group cross-section set.
  static MultiGroupXS CreateSimpleOneGroup(double sigma_t, double c, double velocity = 0.0);
  static MultiGroupXS LoadFromOpenSn(const std::string& filename);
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
  static MultiGroupXS LoadFromCEPXS(const std::string& filename,
                                    int material_id = 0,
                                    bool csda_format = false,
                                    const std::vector<std::string>& particle_order = {});
  /**
   * Loads multi-group cross sections from an FMAC-M file written by Radiant.jl.
   *
   * Charged-particle libraries must be produced with Radiant's OpenSn CSDA mode
   * (``Cross_Sections.set_opensn_csda(true)``). That mode writes group-averaged restricted stopping
   * powers in an additional record, omits momentum transfer, and excludes the continuous
   * slowing-down contributions from energy and charge deposition because OpenSn computes them.
   * Libraries with momentum transfer, or with stopping powers but no group-averaged stopping
   * powers, are rejected. Values are macroscopic at the material density used by Radiant. Both the
   * standard 12-character real fields and the 25-character full-precision fields of the OpenSn CSDA
   * mode are read.
   *
   * \param filename Path to the FMAC-M file.
   * \param material_id Zero-based index of the material to read from the file.
   * \throws std::runtime_error if the file cannot be read or its content is malformed or
   *         unsupported.
   * \throws std::invalid_argument if material_id is out of range.
   */
  static MultiGroupXS LoadFromRadiant(const std::string& filename, int material_id = 0);
  /**
   * This method populates transport cross sections from an OpenMC cross-section file.
   *
   * \param particle_types Optional particle species of each group: "neutron", "photon",
   *        "electron", or "positron", one entry per group. They are set before the absorption is
   *        inferred, so that only the transfers to groups of the same species are subtracted, and
   *        fission data must then vanish outside the neutron groups. When empty, the groups have
   *        no particle types. Throws std::invalid_argument for a wrong number of entries, an
   *        unknown name, or fission data outside the neutron groups.
   */
  static MultiGroupXS LoadFromOpenMC(const std::string& file_name,
                                     const std::string& dataset_name,
                                     double temperature,
                                     const std::vector<std::string>& extra_xs_names = {},
                                     const std::vector<std::string>& particle_types = {});
  /**
   * Populates the cross section from a combination of others. Particle types merge per group,
   * with unknown entries and inputs without particle types taking the species of the others.
   * When the result has particle types, an input without them that transfers between groups of
   * different species is rejected, since its absorption counts that transfer as a loss, and the
   * combined fission data must vanish outside the neutron groups (std::invalid_argument
   * otherwise), as for a typed input.
   */
  static MultiGroupXS
  Combine(const std::vector<std::pair<std::shared_ptr<MultiGroupXS>, double>>& combinations);
};

} // namespace opensn
