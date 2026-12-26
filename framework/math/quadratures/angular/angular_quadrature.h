// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/vector3.h"
#include "framework/data_types/ndarray.h"
#include "framework/utils/error.h"
#include <memory>
#include <string>
#include <vector>

namespace opensn
{
struct QuadraturePointPhiTheta;

/// Angular quadrature type identifier.
enum class AngularQuadratureType
{
  INVALID = 0,
  PRODUCT_QUADRATURE = 1,
  SLDFE_SQ = 2,
  LEBEDEV_QUADRATURE = 3,
  TRIANGULAR_QUADRATURE = 4,
};

/// Method used to construct the discrete-to-moment and moment-to-discrete operators.
enum class OperatorConstructionMethod
{
  STANDARD = 0,      ///< Standard weighted quadrature projection.
  GALERKIN_ONE = 1,  ///< Galerkin method 1: D2M = (M2D)^{-1}.
  GALERKIN_THREE = 3 ///< Galerkin method 3: orthogonalized approximate harmonics.
};

/// Quadrature point in spherical coordinates.
struct QuadraturePointPhiTheta
{
  /// Azimuthal angle.
  double phi = 0.0;
  /// Polar angle.
  double theta = 0.0;

  QuadraturePointPhiTheta(const double phi, const double theta) : phi(phi), theta(theta) {}
};

/// Base class for angular quadratures used in discrete ordinates transport calculations.
class AngularQuadrature
{
public:
  /// Spherical harmonic indices for moment-to-direction mappings.
  struct HarmonicIndices
  {
    /// Degree of the spherical harmonic.
    unsigned int ell = 0;
    /// Order of the spherical harmonic.
    int m = 0;

    HarmonicIndices() = default;
    HarmonicIndices(unsigned int ell, int m) : ell(ell), m(m) {}

    bool operator==(const HarmonicIndices& other) const
    {
      return (ell == other.ell and m == other.m);
    }
  };

  /// Quadrature-specific order parameter used by harmonic-selection rules.
  virtual unsigned int GetQuadratureOrder() const { return 0; }
  /// Number of polar angles used by harmonic-selection rules.
  virtual unsigned int GetNumPolarAngles() const { return 0; }
  /// Number of azimuthal angles used by harmonic-selection rules.
  virtual unsigned int GetNumAzimuthalAngles() const { return 0; }

protected:
  explicit AngularQuadrature(
    AngularQuadratureType type,
    unsigned int dimension,
    unsigned int scattering_order,
    OperatorConstructionMethod method = OperatorConstructionMethod::STANDARD)
    : type_(type),
      dimension_(dimension),
      scattering_order_(scattering_order),
      construction_method_(method)
  {
    // Harmonic evaluation cost grows with the number of moments, not scattering_order itself:
    // the moment count is (order+1) in 1D, ~(order+1)(order+2)/2 in 2D, and (order+1)^2 in 3D.
    // Cap scattering_order per dimension so the resulting moment count stays consistent with
    // the NUM_MOMENTS limit enforced on cross-section files (XSFile::Read), rather than
    // applying a single dimension-independent bound.
    unsigned int max_scattering_order = 30; // 3D: (30+1)^2 = 961 moments
    if (dimension == 1)
      max_scattering_order = 1000; // 1D: 1000+1 = 1001 moments
    else if (dimension == 2)
      max_scattering_order = 43; // 2D: (43+1)(43+2)/2 = 990 moments
    OpenSnInvalidArgumentIf(scattering_order > max_scattering_order,
                            "AngularQuadrature: scattering_order (" +
                              std::to_string(scattering_order) + ") is implausibly large for a " +
                              std::to_string(dimension) + "D quadrature. Values greater than " +
                              std::to_string(max_scattering_order) + " are rejected.");
  }

  /// Sets the operator construction method.
  void SetOperatorConstructionMethod(OperatorConstructionMethod method)
  {
    construction_method_ = method;
  }

  /// Populate the map of moment index to spherical harmonic indices.
  void MakeHarmonicIndices();

  /// Harmonics that the selection rules give a Galerkin method for `num_angles` directions of this
  /// quadrature. MakeHarmonicIndices uses it for the current directions.
  std::vector<HarmonicIndices> SelectGalerkinHarmonics(size_t num_angles) const;

  /// Discrete-to-moment operator matrix.
  /// OpenSn storage is indexed [angle][moment].
  NDArray<double, 2> d2m_op_ = {};
  /// Moment-to-discrete operator matrix.
  /// OpenSn storage is indexed [angle][moment].
  NDArray<double, 2> m2d_op_ = {};
  /// Mapping from moment index to spherical harmonic indices.
  std::vector<HarmonicIndices> m_to_ell_em_map_ = {};
  /// Quadrature type identifier.
  AngularQuadratureType type_;
  /// Spatial dimension of the quadrature.
  unsigned int dimension_;
  /// Maximum scattering order for moment calculations.
  unsigned int scattering_order_;
  OperatorConstructionMethod construction_method_;
  /// Quadrature point abscissae in spherical coordinates.
  std::vector<QuadraturePointPhiTheta> abscissae_ = {};
  /// Quadrature weights.
  std::vector<double> weights_ = {};
  /// Quadrature point direction vectors in Cartesian coordinates.
  std::vector<Vector3> omegas_ = {};

  /// Values of MomentAliasing() by degree.
  std::vector<double> moment_aliasing_ = {};

  /**
   * Computes MomentAliasing() of every degree, and warns if the standard D2M and M2D operators are
   * not inverse on the moment space. The aliasing is zero for Galerkin construction and until both
   * operators are built for the current moments.
   */
  void CheckMomentOperatorConsistency();

public:
  virtual ~AngularQuadrature() = default;

  /// Compute the discrete-to-moment operator.
  void BuildDiscreteToMomentOperator();

  /// Compute the moment-to-discrete operator.
  void BuildMomentToDiscreteOperator();

  /// Gets the current operator construction method
  OperatorConstructionMethod GetOperatorConstructionMethod() const { return construction_method_; }

  /// Return a reference to the precomputed discrete-to-moment operator.
  /// The operator is accessed as (d,m), where d is the direction index and m is the moment index.
  NDArray<double, 2> const& GetDiscreteToMomentOperator() const;

  /// Return a reference to the precomputed moment-to-discrete operator.
  /// The operator is accessed as (d,m), where d is the direction index and m is the moment index.
  NDArray<double, 2> const& GetMomentToDiscreteOperator() const;

  /// Return a reference to the precomputed harmonic index map.
  const std::vector<HarmonicIndices>& GetMomentToHarmonicsIndexMap() const;

  /**
   * Largest deviation of D^T M from the identity that counts as aliasing. It is a classification
   * threshold, not a rounding bound. Exact quadratures give deviations of at most about 1e-12, from
   * the rounding of their directions and weights, and aliasing quadratures 1e-4 or more (GLC
   * product and triangular, RZ, 1D Gauss-Legendre, SLDFE and Lebedev quadratures through
   * scattering order 7). Any value between 1e-11 and 1e-5 classifies them identically. Galerkin
   * quadratures build one operator as the inverse of the other, so D^T M is the identity to
   * rounding and they never alias.
   */
  static constexpr double moment_operator_tolerance = 1.0e-6;

  /**
   * Largest |(D^T M)_{0j}| over the moments j > 0 of degree at most `max_ell`. Row 0 of D^T M
   * holds the integrals over the sphere of the harmonics that M maps the moments to, which vanish
   * for every harmonic of positive degree. A positive value means that the angular integral of a
   * discrete source picks up its moment j: the scalar-flux balance of a sweep then contains the
   * moment-j scattering source. It is zero to rounding for Galerkin quadratures. Returns 0 until
   * both operators are built for the current moments.
   */
  double ZerothMomentAliasing(unsigned int max_ell) const;

  /**
   * Largest |(D^T M - I)_{ij}| over the moments j of degree `ell` and the moments i of at most that
   * degree. The discrete source built from a source moment j has the moments (D^T M)_{ij} instead
   * of only moment j, so this is the largest error that a unit source moment of degree `ell` makes
   * in a moment of its own or a lower degree. Moments i of higher degree are left out because they
   * matter only if the source has that degree, and its column then shows the same error: the
   * standard operators satisfy (2 ell_i + 1) (D^T M)_{ij} = (2 ell_j + 1) (D^T M)_{ji}. The value
   * for a degree therefore does not depend on the scattering order of the quadrature. It is zero
   * to rounding when the quadrature is exact, zero for Galerkin quadratures, and zero for a degree
   * the quadrature does not have.
   */
  double MomentAliasing(unsigned int ell) const
  {
    return ell < moment_aliasing_.size() ? moment_aliasing_[ell] : 0.0;
  }

  unsigned int GetDimension() const { return dimension_; }

  unsigned int GetScatteringOrder() const { return scattering_order_; }

  unsigned int GetNumMoments() const { return m_to_ell_em_map_.size(); }

  size_t GetNumAngles() const { return omegas_.size(); }

  bool Empty() const { return GetNumAngles() == 0; }

  AngularQuadratureType GetType() const { return type_; }

  /// Return a user-facing quadrature name.
  virtual std::string GetName() const = 0;

  /// Return the sum of all quadrature weights.
  virtual double GetWeightSum() const;

  const std::vector<QuadraturePointPhiTheta>& GetAbscissae() const { return abscissae_; }

  const QuadraturePointPhiTheta& GetAbscissa(size_t angle_index) const
  {
    return abscissae_.at(angle_index);
  }

  const std::vector<double>& GetWeights() const { return weights_; }

  double GetWeight(size_t angle_index) const { return weights_.at(angle_index); }

  const std::vector<Vector3>& GetOmegas() const { return omegas_; }

  const Vector3& GetOmega(size_t angle_index) const { return omegas_.at(angle_index); }

  /**
   * Map each direction index to the index of its opposite direction.
   *
   * For 3D quadratures, the opposite of direction \f$\Omega_n\f$ is \f$-\Omega_n\f$. Lower
   * dimensional quadratures store only a representative of each direction class, so the opposite
   * direction is the one that is equivalent to \f$-\Omega_n\f$:
   * \f$(\Omega_x, \Omega_y, -\Omega_z)\f$ in 1D (the polar cosine changes sign) and
   * \f$(-\Omega_x, -\Omega_y, \Omega_z)\f$ in 2D (quadratures hold only
   * \f$\Omega_z > 0\f$).
   *
   * Complexity is \f$O(N^2)\f$ in the number of directions.
   *
   * \throws std::logic_error if an opposite direction is not in the quadrature set.
   */
  std::vector<size_t> MapOppositeDirections() const;
};

} // namespace opensn
