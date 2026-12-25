#include "framework/math/quadratures/angular/legendre_poly/legendrepoly.h"
#include "framework/math/quadratures/gausslegendre_quadrature.h"
#include "framework/math/quadratures/gausschebyshev_quadrature.h"
#include "framework/math/quadratures/spatial/line_quadrature.h"
#include "framework/math/quadratures/spatial/triangle_quadrature.h"
#include "framework/math/quadratures/angular/lebedev_quadrature.h"
#include "framework/math/quadratures/angular/sldfe_sq_quadrature.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/math/quadratures/angular/triangular_quadrature.h"
#include "framework/math/quadratures/angular/curvilinear_product_quadrature.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <numeric>
#include <string>

using namespace opensn;

TEST(QuadratureTest, CartesianAngularRulesRejectZeroDirections)
{
  EXPECT_THROW(GLProductQuadrature1DSlab(0, 0), std::invalid_argument);
  EXPECT_THROW(GLCProductQuadrature2DXY(0, 8, 0), std::invalid_argument);
  EXPECT_THROW(GLCProductQuadrature2DXY(4, 0, 0), std::invalid_argument);
  EXPECT_THROW(GLCProductQuadrature3DXYZ(0, 8, 0), std::invalid_argument);
  EXPECT_THROW(GLCProductQuadrature3DXYZ(4, 0, 0), std::invalid_argument);
  EXPECT_THROW(GLCTriangularQuadrature2DXY(0, 0), std::invalid_argument);
  EXPECT_THROW(GLCTriangularQuadrature3DXYZ(0, 0), std::invalid_argument);
}

TEST(QuadratureTest, GaussLegendre)
{
  GaussLegendreQuadrature quad(4);

  ASSERT_EQ(quad.qpoints.size(), 4);
  EXPECT_NEAR(quad.qpoints[0].x, -0.86113631159405, 1e-12);
  EXPECT_NEAR(quad.qpoints[0].y, 0., 1e-12);
  EXPECT_NEAR(quad.qpoints[0].z, 0., 1e-12);

  EXPECT_NEAR(quad.qpoints[1].x, -0.33998104358486, 1e-12);
  EXPECT_NEAR(quad.qpoints[1].y, 0., 1e-12);
  EXPECT_NEAR(quad.qpoints[1].z, 0., 1e-12);

  EXPECT_NEAR(quad.qpoints[2].x, 0.33998104358486, 1e-12);
  EXPECT_NEAR(quad.qpoints[2].y, 0., 1e-12);
  EXPECT_NEAR(quad.qpoints[2].z, 0., 1e-12);

  EXPECT_NEAR(quad.qpoints[3].x, 0.86113631159405, 1e-12);
  EXPECT_NEAR(quad.qpoints[3].y, 0., 1e-12);
  EXPECT_NEAR(quad.qpoints[3].z, 0., 1e-12);

  ASSERT_EQ(quad.weights.size(), 4);
  EXPECT_NEAR(quad.weights[0], 0.34785484513745, 1e-12);
  EXPECT_NEAR(quad.weights[1], 0.65214515486255, 1e-12);
  EXPECT_NEAR(quad.weights[2], 0.65214515486255, 1e-12);
  EXPECT_NEAR(quad.weights[3], 0.34785484513745, 1e-12);
}

TEST(QuadratureTest, GaussChebyshev)
{
  GaussChebyshevQuadrature quad(4);

  ASSERT_EQ(quad.qpoints.size(), 4);
  EXPECT_NEAR(quad.qpoints[0].x, -0.92387953251129, 1e-12);
  EXPECT_NEAR(quad.qpoints[0].y, 0., 1e-12);
  EXPECT_NEAR(quad.qpoints[0].z, 0., 1e-12);

  EXPECT_NEAR(quad.qpoints[1].x, -0.38268343236509, 1e-12);
  EXPECT_NEAR(quad.qpoints[1].y, 0., 1e-12);
  EXPECT_NEAR(quad.qpoints[1].z, 0., 1e-12);

  EXPECT_NEAR(quad.qpoints[2].x, 0.38268343236509, 1e-12);
  EXPECT_NEAR(quad.qpoints[2].y, 0., 1e-12);
  EXPECT_NEAR(quad.qpoints[2].z, 0., 1e-12);

  EXPECT_NEAR(quad.qpoints[3].x, 0.92387953251129, 1e-12);
  EXPECT_NEAR(quad.qpoints[3].y, 0., 1e-12);
  EXPECT_NEAR(quad.qpoints[3].z, 0., 1e-12);

  ASSERT_EQ(quad.weights.size(), 4);
  EXPECT_NEAR(quad.weights[0], 0.78539816339745, 1e-12);
  EXPECT_NEAR(quad.weights[1], 0.78539816339745, 1e-12);
  EXPECT_NEAR(quad.weights[2], 0.78539816339745, 1e-12);
  EXPECT_NEAR(quad.weights[3], 0.78539816339745, 1e-12);
}

TEST(QuadratureTest, Legendre)
{
  EXPECT_NEAR(Legendre(0, 0.25), 1., 1e-12);
  EXPECT_NEAR(Legendre(1, 0.25), 0.25, 1e-12);
}

TEST(QuadratureTest, dLegendredx)
{
  EXPECT_NEAR(dLegendredx(0, 0.25), 0., 1e-12);
  EXPECT_NEAR(dLegendredx(1, 0.25), 1., 1e-12);
}

TEST(QuadratureTest, Ylm)
{
  EXPECT_NEAR(Ylm(0, 0, 45 * M_PI / 180.0, 45 * M_PI / 180.0), 1.0, 1e-12);
  EXPECT_NEAR(Ylm(1, 0, 45 * M_PI / 180.0, 45 * M_PI / 180.0), 0.70710678118655, 1e-12);
}

TEST(QuadratureTest, GaussQuadratureSetRange)
{
  GaussLegendreQuadrature quad(QuadratureOrder::FIRST);
  quad.SetRange({2.0, 4.0});

  ASSERT_EQ(quad.qpoints.size(), 1);
  ASSERT_EQ(quad.weights.size(), 1);
  EXPECT_NEAR(quad.qpoints[0].x, 3.0, 1e-12);
  EXPECT_NEAR(quad.weights[0], 2.0, 1e-12);
}

TEST(QuadratureTest, LineQuadratureSetRange)
{
  LineQuadrature quad(QuadratureOrder::FIRST);

  ASSERT_EQ(quad.qpoints.size(), 1);
  ASSERT_EQ(quad.weights.size(), 1);
  EXPECT_NEAR(quad.qpoints[0].x, 0.5, 1e-12);
  EXPECT_NEAR(quad.weights[0], 1.0, 1e-12);

  quad.SetRange({-1.0, 1.0});
  EXPECT_NEAR(quad.qpoints[0].x, 0.0, 1e-12);
  EXPECT_NEAR(quad.weights[0], 2.0, 1e-12);

  EXPECT_THROW(quad.SetRange({1.0, 1.0}), std::invalid_argument);
}

TEST(QuadratureTest, TriangleQuadrature)
{
  TriangleQuadrature q1(QuadratureOrder::FIRST);
  ASSERT_EQ(q1.qpoints.size(), 1);
  ASSERT_EQ(q1.weights.size(), 1);
  EXPECT_NEAR(q1.weights[0], 0.5, 1e-12);

  TriangleQuadrature q2(QuadratureOrder::SECOND);
  ASSERT_EQ(q2.qpoints.size(), 3);
  ASSERT_EQ(q2.weights.size(), 3);
  EXPECT_NEAR(q2.weights[0] + q2.weights[1] + q2.weights[2], 0.5, 1e-12);

  EXPECT_THROW(
    {
      TriangleQuadrature bad_quad(QuadratureOrder::FIFTH);
      (void)bad_quad;
    },
    std::invalid_argument);
}

// Angular quadrature unit tests

TEST(QuadratureTest, LebedevQuadrature3DXYZ)
{
  // Order 3: 6-point set, scattering_order=1 -> 4 moments
  LebedevQuadrature3DXYZ quad(3, 1);
  ASSERT_EQ(quad.GetOmegas().size(), 6);
  EXPECT_EQ(quad.GetDimension(), 3U);
  EXPECT_EQ(quad.GetNumMoments(), 4U);

  // Check weight sum = 1.0
  const double weight_sum =
    std::accumulate(quad.GetWeights().begin(), quad.GetWeights().end(), 0.0);
  EXPECT_NEAR(weight_sum, 1.0, 1e-10);

  // Check point-wise values
  const double w = 1.0 / 6.0;
  EXPECT_NEAR(quad.GetOmegas()[0].x, 1.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[0].y, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[0].z, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[1].x, -1.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[1].y, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[1].z, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[2].x, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[2].y, 1.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[2].z, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[3].x, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[3].y, -1.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[3].z, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[4].x, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[4].y, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[4].z, 1.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[5].x, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[5].y, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[5].z, -1.0, 1e-12);

  // Check point-wise weights
  for (size_t i = 0; i < 6; ++i)
    EXPECT_NEAR(quad.GetWeights()[i], w, 1e-12);
}

TEST(QuadratureTest, LebedevQuadrature2DXY)
{
  // Order 3 upper hemisphere: 5 points, scattering_order=1 -> 3 moments
  LebedevQuadrature2DXY quad(3, 1);
  ASSERT_EQ(quad.GetOmegas().size(), 5);
  EXPECT_EQ(quad.GetDimension(), 2U);
  EXPECT_EQ(quad.GetNumMoments(), 3U);

  // Check weight sum = 1.0
  const double weight_sum =
    std::accumulate(quad.GetWeights().begin(), quad.GetWeights().end(), 0.0);
  EXPECT_NEAR(weight_sum, 1.0, 1e-10);

  // Check point-wise values
  EXPECT_NEAR(quad.GetOmegas()[0].x, 1.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[0].y, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[0].z, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[1].x, -1.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[1].y, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[1].z, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[2].x, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[2].y, 1.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[2].z, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[3].x, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[3].y, -1.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[3].z, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[4].x, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[4].y, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[4].z, 1.0, 1e-12);

  // Check point-wise weights
  const double w_eq = 1.0 / 6.0;
  const double w_pole = 1.0 / 3.0;
  EXPECT_NEAR(quad.GetWeights()[0], w_eq, 1e-12);
  EXPECT_NEAR(quad.GetWeights()[1], w_eq, 1e-12);
  EXPECT_NEAR(quad.GetWeights()[2], w_eq, 1e-12);
  EXPECT_NEAR(quad.GetWeights()[3], w_eq, 1e-12);
  EXPECT_NEAR(quad.GetWeights()[4], w_pole, 1e-12);
}

TEST(QuadratureTest, SLDFEsqQuadrature3DXYZ)
{
  // Level 0: 24 spherical quadrilaterals × 4 sub-points = 96 directions
  // scattering_order=1 -> 4 moments (3D)
  SLDFEsqQuadrature3DXYZ quad(0, 1);
  ASSERT_EQ(quad.GetOmegas().size(), 96);
  EXPECT_EQ(quad.GetDimension(), 3U);
  EXPECT_EQ(quad.GetNumMoments(), 4U);

  // Check weight sum = 1.0
  const double weight_sum =
    std::accumulate(quad.GetWeights().begin(), quad.GetWeights().end(), 0.0);
  EXPECT_NEAR(weight_sum, 1.0, 1e-10);

  // Reference values for the first face (4 points)
  const double tol = 1e-10;
  const std::array<std::array<double, 4>, 4> ref = {{
    {0.0160210613009911, 0.9581267809141927, 0.2024760130176001, 0.2024760130176001},
    {0.0101028063271445, 0.7745966692417845, 0.6109051323703643, 0.1636915368706672},
    {0.0054399927113861, 0.6675548182224416, 0.5264838861104881, 0.5264838861104881},
    {0.0101028063271445, 0.7745966692417845, 0.1636915368706672, 0.6109051323703643},
  }};

  // Checks point-wise values and weights
  for (size_t i = 0; i < 4; ++i)
  {
    EXPECT_NEAR(quad.GetWeights()[i], ref[i][0], tol);
    EXPECT_NEAR(quad.GetOmegas()[i].x, ref[i][1], tol);
    EXPECT_NEAR(quad.GetOmegas()[i].y, ref[i][2], tol);
    EXPECT_NEAR(quad.GetOmegas()[i].z, ref[i][3], tol);
  }
}

TEST(QuadratureTest, SLDFEPlotMatchesActiveDirections)
{
  if (mpi_comm.size() != 1)
    GTEST_SKIP() << "Check the plot files on a single rank.";

  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto stem =
    (std::filesystem::temp_directory_path() / ("opensn_sldfe_" + std::to_string(now))).string();
  const auto count_rows = [](const std::string& path)
  {
    std::ifstream file(path);
    std::string line;
    EXPECT_TRUE(std::getline(file, line));
    size_t rows = 0;
    while (std::getline(file, line))
      ++rows;
    file.close();
    EXPECT_TRUE(std::filesystem::remove(path));
    return rows;
  };
  const auto check = [&](SLDFEsqQuadrature& rule)
  {
    rule.PrintQuadratureToFile(stem);
    const auto cells = count_rows(stem + "_cells.csv");
    EXPECT_EQ(4 * cells, rule.GetNumAngles());
    EXPECT_EQ(count_rows(stem + "_points.csv"), rule.GetNumAngles());
    EXPECT_EQ(count_rows(stem + "_verts.csv"), 44 * cells);
  };

  SLDFEsqQuadrature2DXY xy(0, 0);
  check(xy);
  // The lower hemisphere contains no active directions in XY.
  xy.LocallyRefine(Vector3(0, 0, -1), M_PI_2);
  EXPECT_EQ(xy.GetNumAngles(), 48U);
  check(xy);
  xy.LocallyRefine(Vector3(0, 0, 1), M_PI_2);
  EXPECT_EQ(xy.GetNumAngles(), 192U);
  check(xy);

  SLDFEsqQuadrature3DXYZ xyz(0, 0);
  xyz.LocallyRefine(Vector3(0, 0, -1), M_PI_2);
  EXPECT_EQ(xyz.GetNumAngles(), 240U);
  check(xyz);
}

// The plot file must reproduce the directions exactly, so that nearby refined directions stay
// distinct.
TEST(QuadratureTest, SLDFEPlotPreservesCoordinates)
{
  if (mpi_comm.size() != 1)
    GTEST_SKIP() << "Check the plot files on a single rank.";

  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto stem =
    (std::filesystem::temp_directory_path() / ("opensn_plot_" + std::to_string(now))).string();
  SLDFEsqQuadrature3DXYZ rule(0, 0);
  rule.PrintQuadratureToFile(stem);

  std::string line;
  char comma = 0;
  Vector3 point;
  double weight = 0.0;
  std::ifstream points(stem + "_points.csv");
  ASSERT_TRUE(std::getline(points, line));
  for (size_t i = 0; i < rule.GetNumAngles(); ++i)
  {
    ASSERT_TRUE(points >> point.x >> comma >> point.y >> comma >> point.z >> comma >> weight);
    EXPECT_EQ(point.x, rule.GetOmega(i).x);
    EXPECT_EQ(point.y, rule.GetOmega(i).y);
    EXPECT_EQ(point.z, rule.GetOmega(i).z);
  }
  points.close();
  for (const auto* suffix : {"_cells.csv", "_points.csv", "_verts.csv"})
    EXPECT_TRUE(std::filesystem::remove(stem + suffix));
}

TEST(QuadratureTest, GLProductQuadrature1DSlab)
{
  // n_polar=4: 4 directions along the slab axis (phi=0), scattering_order=1 -> 2 moments (1D)
  GLProductQuadrature1DSlab quad(4, 1);
  ASSERT_EQ(quad.GetOmegas().size(), 4);
  EXPECT_EQ(quad.GetDimension(), 1U);
  EXPECT_EQ(quad.GetNumMoments(), 2U);

  // Check weight sum = 1.0
  const double weight_sum =
    std::accumulate(quad.GetWeights().begin(), quad.GetWeights().end(), 0.0);
  EXPECT_NEAR(weight_sum, 1.0, 1e-12);

  // Check point-wise values
  const double mu0 = 0.86113631159405;
  const double mu1 = 0.33998104358486;
  const double x0 = std::sqrt(1.0 - mu0 * mu0);
  const double x1 = std::sqrt(1.0 - mu1 * mu1);
  EXPECT_NEAR(quad.GetOmegas()[0].x, x0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[0].y, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[0].z, mu0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[1].x, x1, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[1].y, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[1].z, mu1, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[2].x, x1, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[2].y, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[2].z, -mu1, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[3].x, x0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[3].y, 0.0, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[3].z, -mu0, 1e-12);

  // Check point-wise weights
  const double w0 = 0.34785484513745 / 2.0;
  const double w1 = 0.65214515486255 / 2.0;
  EXPECT_NEAR(quad.GetWeights()[0], w0, 1e-12);
  EXPECT_NEAR(quad.GetWeights()[1], w1, 1e-12);
  EXPECT_NEAR(quad.GetWeights()[2], w1, 1e-12);
  EXPECT_NEAR(quad.GetWeights()[3], w0, 1e-12);
}

TEST(QuadratureTest, GLCProductQuadrature2DXY)
{
  // n_polar=2, n_azim=4: upper hemisphere only -> 1 polar × 4 azimuthal = 4 directions
  // scattering_order=1 -> 3 moments (2D)
  GLCProductQuadrature2DXY quad(2, 4, 1);
  ASSERT_EQ(quad.GetOmegas().size(), 4);
  EXPECT_EQ(quad.GetDimension(), 2U);
  EXPECT_EQ(quad.GetNumMoments(), 3U);

  // Check weight sum = 1.0
  const double weight_sum =
    std::accumulate(quad.GetWeights().begin(), quad.GetWeights().end(), 0.0);
  EXPECT_NEAR(weight_sum, 1.0, 1e-12);

  // Check pointwise values
  const double v = 1.0 / std::sqrt(3.0);
  const double w = 0.25;
  EXPECT_NEAR(quad.GetOmegas()[0].x, v, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[0].y, v, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[0].z, v, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[1].x, -v, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[1].y, v, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[1].z, v, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[2].x, -v, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[2].y, -v, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[2].z, v, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[3].x, v, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[3].y, -v, 1e-12);
  EXPECT_NEAR(quad.GetOmegas()[3].z, v, 1e-12);

  // Check point-wise weights
  for (size_t i = 0; i < 4; ++i)
    EXPECT_NEAR(quad.GetWeights()[i], w, 1e-12);
}

TEST(QuadratureTest, GLCProductQuadrature3DXYZ)
{
  // n_polar=2, n_azim=4: full sphere -> 2 polar × 4 azimuthal = 8 directions
  // scattering_order=1 -> 4 moments (3D)
  GLCProductQuadrature3DXYZ quad(2, 4, 1);
  ASSERT_EQ(quad.GetOmegas().size(), 8);
  EXPECT_EQ(quad.GetDimension(), 3U);
  EXPECT_EQ(quad.GetNumMoments(), 4U);

  // Check weight sum = 1.0
  const double weight_sum =
    std::accumulate(quad.GetWeights().begin(), quad.GetWeights().end(), 0.0);
  EXPECT_NEAR(weight_sum, 1.0, 1e-12);

  // Check point-wise values and weights
  const double v = 1.0 / std::sqrt(3.0);
  const double s = std::sqrt(2.0 / 3.0);
  const double w = 0.125;
  const std::array<double, 4> phi_vals = {
    M_PI / 4.0, 3.0 * M_PI / 4.0, 5.0 * M_PI / 4.0, 7.0 * M_PI / 4.0};
  for (size_t i = 0; i < 4; ++i)
  {
    const double cx = s * std::cos(phi_vals[i]);
    const double cy = s * std::sin(phi_vals[i]);
    EXPECT_NEAR(quad.GetOmegas()[2 * i + 0].x, cx, 1e-12);
    EXPECT_NEAR(quad.GetOmegas()[2 * i + 0].y, cy, 1e-12);
    EXPECT_NEAR(quad.GetOmegas()[2 * i + 0].z, v, 1e-12);
    EXPECT_NEAR(quad.GetOmegas()[2 * i + 1].x, cx, 1e-12);
    EXPECT_NEAR(quad.GetOmegas()[2 * i + 1].y, cy, 1e-12);
    EXPECT_NEAR(quad.GetOmegas()[2 * i + 1].z, -v, 1e-12);
    EXPECT_NEAR(quad.GetWeights()[2 * i + 0], w, 1e-12);
    EXPECT_NEAR(quad.GetWeights()[2 * i + 1], w, 1e-12);
  }
}

TEST(QuadratureTest, TriangularGalerkinThreeUsesRequestedScatteringOrder)
{
  using Method = OperatorConstructionMethod;
  const auto check = [](const AngularQuadrature& quad, size_t expected)
  {
    ASSERT_EQ(quad.GetNumMoments(), expected);
    for (const auto& harmonic : quad.GetMomentToHarmonicsIndexMap())
      EXPECT_LE(harmonic.ell, quad.GetScatteringOrder());
    const auto& d = quad.GetDiscreteToMomentOperator();
    const auto& m = quad.GetMomentToDiscreteOperator();
    for (size_t i = 0; i < expected; ++i)
      for (size_t j = 0; j < expected; ++j)
      {
        double product = 0.0;
        for (size_t a = 0; a < quad.GetNumAngles(); ++a)
          product += d(a, i) * m(a, j);
        EXPECT_NEAR(product, i == j ? 1.0 : 0.0, 1.0e-12);
      }
  };

  for (unsigned int order : {0U, 1U, 2U})
  {
    check(GLCTriangularQuadrature2DXY(4, order, false, Method::GALERKIN_THREE),
          (order + 1UL) * (order + 2UL) / 2UL);
    check(GLCTriangularQuadrature3DXYZ(4, order, false, Method::GALERKIN_THREE),
          (order + 1UL) * (order + 1UL));
  }

  // Galerkin one determines its own order to obtain a square basis.
  check(GLCTriangularQuadrature2DXY(4, 0, false, Method::GALERKIN_ONE), 12);
  check(GLCTriangularQuadrature3DXYZ(4, 0, false, Method::GALERKIN_ONE), 24);
}

TEST(QuadratureTest, GLCTriangularQuadrature2DXY)
{
  // n_polar=4, upper hemisphere only: 4+8=12 directions
  // scattering_order=1 -> 3 moments (2D)
  GLCTriangularQuadrature2DXY quad(4, 1);
  ASSERT_EQ(quad.GetOmegas().size(), 12);
  EXPECT_EQ(quad.GetDimension(), 2U);
  EXPECT_EQ(quad.GetNumMoments(), 3U);

  // Check weight sum = 1.0
  const double weight_sum =
    std::accumulate(quad.GetWeights().begin(), quad.GetWeights().end(), 0.0);
  EXPECT_NEAR(weight_sum, 1.0, 1e-12);

  // Reference values (W, X, Y, Z)
  const double tol = 5e-4;
  const std::array<std::array<double, 4>, 12> ref = {{
    {0.0870, 0.3595, 0.3595, 0.8611},
    {0.0870, -0.3595, 0.3595, 0.8611},
    {0.0870, -0.3595, -0.3595, 0.8611},
    {0.0870, 0.3595, -0.3595, 0.8611},
    {0.0815, 0.8688, 0.3599, 0.3400},
    {0.0815, 0.3599, 0.8688, 0.3400},
    {0.0815, -0.3599, 0.8688, 0.3400},
    {0.0815, -0.8688, 0.3599, 0.3400},
    {0.0815, -0.8688, -0.3599, 0.3400},
    {0.0815, -0.3599, -0.8688, 0.3400},
    {0.0815, 0.3599, -0.8688, 0.3400},
    {0.0815, 0.8688, -0.3599, 0.3400},
  }};

  // Check point-wise values and weights
  for (size_t i = 0; i < 12; ++i)
  {
    EXPECT_NEAR(quad.GetWeights()[i], ref[i][0], tol);
    EXPECT_NEAR(quad.GetOmegas()[i].x, ref[i][1], tol);
    EXPECT_NEAR(quad.GetOmegas()[i].y, ref[i][2], tol);
    EXPECT_NEAR(quad.GetOmegas()[i].z, ref[i][3], tol);
  }
}

TEST(QuadratureTest, GLCTriangularQuadrature3DXYZ)
{
  // n_polar=4, full sphere: 4+8+8+4=24 directions
  // scattering_order=1 -> 4 moments (3D)
  GLCTriangularQuadrature3DXYZ quad(4, 1);
  ASSERT_EQ(quad.GetOmegas().size(), 24);
  EXPECT_EQ(quad.GetDimension(), 3U);
  EXPECT_EQ(quad.GetNumMoments(), 4U);

  // Check weight sum = 1.0
  const double weight_sum =
    std::accumulate(quad.GetWeights().begin(), quad.GetWeights().end(), 0.0);
  EXPECT_NEAR(weight_sum, 1.0, 1e-12);

  // Reference values (W, X, Y, Z)
  const double tol = 5e-4;
  const std::array<std::array<double, 4>, 24> ref = {{
    {0.0435, 0.3595, 0.3595, 0.8611},    {0.0435, -0.3595, 0.3595, 0.8611},
    {0.0435, -0.3595, -0.3595, 0.8611},  {0.0435, 0.3595, -0.3595, 0.8611},
    {0.0408, 0.8688, 0.3599, 0.3400},    {0.0408, 0.3599, 0.8688, 0.3400},
    {0.0408, -0.3599, 0.8688, 0.3400},   {0.0408, -0.8688, 0.3599, 0.3400},
    {0.0408, -0.8688, -0.3599, 0.3400},  {0.0408, -0.3599, -0.8688, 0.3400},
    {0.0408, 0.3599, -0.8688, 0.3400},   {0.0408, 0.8688, -0.3599, 0.3400},
    {0.0408, 0.8688, 0.3599, -0.3400},   {0.0408, 0.3599, 0.8688, -0.3400},
    {0.0408, -0.3599, 0.8688, -0.3400},  {0.0408, -0.8688, 0.3599, -0.3400},
    {0.0408, -0.8688, -0.3599, -0.3400}, {0.0408, -0.3599, -0.8688, -0.3400},
    {0.0408, 0.3599, -0.8688, -0.3400},  {0.0408, 0.8688, -0.3599, -0.3400},
    {0.0435, 0.3595, 0.3595, -0.8611},   {0.0435, -0.3595, 0.3595, -0.8611},
    {0.0435, -0.3595, -0.3595, -0.8611}, {0.0435, 0.3595, -0.3595, -0.8611},
  }};

  // Check point-wise values and weights
  for (size_t i = 0; i < 24; ++i)
  {
    EXPECT_NEAR(quad.GetWeights()[i], ref[i][0], tol) << "weight mismatch at index " << i;
    EXPECT_NEAR(quad.GetOmegas()[i].x, ref[i][1], tol) << "omega.x mismatch at index " << i;
    EXPECT_NEAR(quad.GetOmegas()[i].y, ref[i][2], tol) << "omega.y mismatch at index " << i;
    EXPECT_NEAR(quad.GetOmegas()[i].z, ref[i][3], tol) << "omega.z mismatch at index " << i;
  }
}

namespace
{

// Checks that each direction maps to its opposite in the quadrature's symmetry class, that the
// map is an involution, and that paired directions carry the same weight.
void
ExpectOppositeDirections(const AngularQuadrature& quad)
{
  constexpr double tol = 1.0e-12;
  const auto opposite = quad.MapOppositeDirections();
  ASSERT_EQ(opposite.size(), quad.GetNumAngles());
  for (size_t n = 0; n < opposite.size(); ++n)
  {
    const auto m = opposite[n];
    ASSERT_LT(m, opposite.size());
    EXPECT_EQ(opposite[m], n) << quad.GetName() << ": direction " << n;
    EXPECT_NEAR(quad.GetWeight(m), quad.GetWeight(n), tol) << quad.GetName() << ": direction " << n;

    const auto& omega_n = quad.GetOmega(n);
    const auto& omega_m = quad.GetOmega(m);
    if (quad.GetDimension() == 1)
    {
      EXPECT_NEAR(omega_m.x, omega_n.x, tol);
      EXPECT_NEAR(omega_m.y, omega_n.y, tol);
      EXPECT_NEAR(omega_m.z, -omega_n.z, tol);
    }
    else if (quad.GetDimension() == 2)
    {
      EXPECT_NEAR(omega_m.x, -omega_n.x, tol);
      EXPECT_NEAR(omega_m.y, -omega_n.y, tol);
      EXPECT_NEAR(omega_m.z, omega_n.z, tol);
    }
    else
    {
      EXPECT_NEAR(omega_m.x, -omega_n.x, tol);
      EXPECT_NEAR(omega_m.y, -omega_n.y, tol);
      EXPECT_NEAR(omega_m.z, -omega_n.z, tol);
    }
  }
}

// A 3D quadrature whose directions are not closed under negation.
class AsymmetricQuadrature : public AngularQuadrature
{
public:
  AsymmetricQuadrature() : AngularQuadrature(AngularQuadratureType::PRODUCT_QUADRATURE, 3, 0)
  {
    omegas_ = {Vector3(0.0, 0.0, 1.0), Vector3(0.0, 0.0, -1.0), Vector3(1.0, 0.0, 0.0)};
    weights_ = {1.0, 1.0, 1.0};
  }
  std::string GetName() const override { return "Asymmetric"; }
};

class UnequalOppositeWeightQuadrature : public AngularQuadrature
{
public:
  UnequalOppositeWeightQuadrature()
    : AngularQuadrature(AngularQuadratureType::PRODUCT_QUADRATURE, 3, 0)
  {
    omegas_ = {Vector3(0.0, 0.0, 1.0), Vector3(0.0, 0.0, -1.0)};
    weights_ = {0.75, 1.25};
  }
  std::string GetName() const override { return "UnequalOppositeWeight"; }
};

} // namespace

TEST(QuadratureTest, MapOppositeDirections)
{
  ExpectOppositeDirections(GLProductQuadrature1DSlab(8, 0));
  ExpectOppositeDirections(GLCProductQuadrature2DXY(4, 8, 0));
  ExpectOppositeDirections(GLCProductQuadrature3DXYZ(4, 8, 0));
  ExpectOppositeDirections(GLCTriangularQuadrature2DXY(4, 0));
  ExpectOppositeDirections(GLCTriangularQuadrature3DXYZ(4, 0));
  // The 2D Lebedev set includes the pole (0, 0, 1), which is its own opposite in 2D.
  ExpectOppositeDirections(LebedevQuadrature2DXY(3, 0));
  ExpectOppositeDirections(LebedevQuadrature3DXYZ(3, 0));
  ExpectOppositeDirections(SLDFEsqQuadrature2DXY(0, 0));
  ExpectOppositeDirections(SLDFEsqQuadrature3DXYZ(0, 0));
  // RZ directions store the symmetric out-of-plane component as z >= 0, including the zero-weight
  // starting directions, so the 2D rule applies.
  ExpectOppositeDirections(GLCProductQuadrature2DRZ(4, 8, 0));
  EXPECT_THROW(UnequalOppositeWeightQuadrature().MapOppositeDirections(), std::logic_error);
}

TEST(QuadratureTest, GLProductQuadrature1DSphericalAngularSequence)
{
  // The angular-redistribution recursion needs one direction sequence in increasing mu, bracketed
  // by zero-weight directions at mu = -1 and mu = +1, with angular cell edges
  // mu_{n+1/2} = mu_{n-1/2} + 2 w_n spanning [-1, 1] and diamond weights tau_n in (0, 1].
  const GLProductQuadrature1DSpherical quad(8, 0);
  const auto& omegas = quad.GetOmegas();
  const auto& weights = quad.GetWeights();
  const auto& map = quad.GetDirectionMap();
  ASSERT_EQ(map.size(), 1U);
  const auto& sequence = map.begin()->second;
  ASSERT_EQ(sequence.size(), 10U);

  EXPECT_NEAR(omegas[sequence.front()].z, -1.0, 1.0e-14);
  EXPECT_NEAR(omegas[sequence.back()].z, 1.0, 1.0e-14);
  EXPECT_EQ(weights[sequence.front()], 0.0);
  EXPECT_EQ(weights[sequence.back()], 0.0);

  const auto& tau = quad.GetDiamondDifferenceFactor();
  double mu_edge = -1.0;
  double alpha = 0.0;
  for (size_t p = 0; p < sequence.size(); ++p)
  {
    const auto n = sequence[p];
    if (p > 0)
    {
      EXPECT_GT(omegas[n].z, omegas[sequence[p - 1]].z);
    }
    EXPECT_GT(tau[n], 0.0);
    EXPECT_LE(tau[n], 1.0);
    mu_edge += 2.0 * weights[n];
    alpha -= 2.0 * weights[n] * omegas[n].z;
  }
  EXPECT_NEAR(mu_edge, 1.0, 1.0e-13);
  EXPECT_NEAR(alpha, 0.0, 1.0e-13);
}

TEST(QuadratureTest, CurvilinearQuadratureWeightsSumToOne)
{
  // All OpenSn quadratures normalize their weights to one, so boundary angular-flux inputs mean
  // the same thing in every geometry.
  const GLCProductQuadrature2DRZ rz(4, 8, 0);
  EXPECT_NEAR(rz.GetWeightSum(), 1.0, 1.0e-12);
  const GLProductQuadrature1DSpherical spherical(8, 0);
  EXPECT_NEAR(spherical.GetWeightSum(), 1.0, 1.0e-12);
}

namespace
{

/// Max |D^T M - I| over the moment space of a quadrature built with the standard operators.
double
MomentOperatorDeviation(const AngularQuadrature& quad)
{
  const auto& d2m = quad.GetDiscreteToMomentOperator();
  const auto& m2d = quad.GetMomentToDiscreteOperator();
  const auto num_angles = quad.GetNumAngles();
  const auto num_moments = quad.GetNumMoments();
  double deviation = 0.0;
  for (size_t i = 0; i < num_moments; ++i)
    for (size_t j = 0; j < num_moments; ++j)
    {
      double value = 0.0;
      for (size_t n = 0; n < num_angles; ++n)
        value += d2m(n, i) * m2d(n, j);
      deviation = std::max(deviation, std::fabs(value - (i == j ? 1.0 : 0.0)));
    }
  return deviation;
}

} // namespace

TEST(QuadratureTest, StandardMomentOperatorsAreInverse)
{
  // Sets that integrate the harmonic products through scattering order 3 exactly.
  EXPECT_LT(MomentOperatorDeviation(GLProductQuadrature1DSlab(8, 3)), 1.0e-12);
  EXPECT_LT(MomentOperatorDeviation(GLCProductQuadrature2DXY(4, 8, 3)), 1.0e-12);
  EXPECT_LT(MomentOperatorDeviation(GLCProductQuadrature3DXYZ(4, 8, 3)), 1.0e-12);
  EXPECT_LT(MomentOperatorDeviation(GLCProductQuadrature2DRZ(4, 8, 3)), 1.0e-12);
  EXPECT_LT(MomentOperatorDeviation(LebedevQuadrature3DXYZ(11, 3)), 1.0e-12);
  EXPECT_LT(MomentOperatorDeviation(LebedevQuadrature2DXY(11, 3)), 1.0e-12);

  // Four azimuthal angles put every direction at cos(2 phi) = 0, so a scattering-order-2
  // moment is lost and D^T M deviates from the identity by O(1).
  EXPECT_GT(MomentOperatorDeviation(GLCProductQuadrature3DXYZ(2, 4, 2)), 0.5);
}

TEST(QuadratureTest, MapOppositeDirectionsMissingDirectionThrows)
{
  const AsymmetricQuadrature quad;
  EXPECT_THROW(quad.MapOppositeDirections(), std::logic_error);
}

TEST(QuadratureTest, MapOppositeDirectionsRejectsAsymmetricSLDFERefinement)
{
  // Reproduce the first locally refined quadrature from the SLDFE tutorial. Refining only around
  // this direction leaves the quadrature without matching directions near its opposite.
  SLDFEsqQuadrature3DXYZ quad(4, 0);
  const double pi = std::acos(-1.0);
  const Vector3 refinement_direction(
    1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0));
  quad.LocallyRefine(refinement_direction, 30.0 * pi / 180.0, false);
  quad.LocallyRefine(refinement_direction, 10.0 * pi / 180.0, false);

  try
  {
    quad.MapOppositeDirections();
    FAIL() << "An asymmetrically refined SLDFE quadrature must not map every opposite direction.";
  }
  catch (const std::logic_error& error)
  {
    EXPECT_NE(std::string(error.what()).find("No opposite direction"), std::string::npos);
  }
}

TEST(QuadratureTest, MomentAliasing)
{
  // Two polar cosines +-1/sqrt(3) and four azimuthal angles pi/4 + k pi/2. The harmonics of
  // degrees 0 and 1 are integrated exactly. The harmonics (2, 0), proportional to P_2(mu), and
  // (2, 2), proportional to cos(2 phi), vanish at every direction, so those moments are lost and
  // the diagonal of D^T M is zero instead of one.
  const GLCProductQuadrature3DXYZ coarse(2, 4, 2);
  EXPECT_LT(coarse.MomentAliasing(0), 1.0e-12);
  EXPECT_LT(coarse.MomentAliasing(1), 1.0e-12);
  EXPECT_NEAR(coarse.MomentAliasing(2), 1.0, 1.0e-12);
  EXPECT_EQ(coarse.MomentAliasing(3), 0.0);

  // The value of a degree does not depend on the higher moments of the quadrature.
  const GLCProductQuadrature3DXYZ coarse_p5(2, 4, 5);
  for (unsigned int ell = 0; ell <= 2; ++ell)
    EXPECT_NEAR(coarse_p5.MomentAliasing(ell), coarse.MomentAliasing(ell), 1.0e-12);

  // With P_4(1/sqrt(3)) = -7/18, moment (4, 0) puts 9 * (-7/18) = -3.5 in the zeroth moment.
  EXPECT_GE(coarse_p5.MomentAliasing(4), 3.5 - 1.0e-12);

  // Four polar and eight azimuthal angles integrate the products of harmonics through degree 7.
  const GLCProductQuadrature3DXYZ exact(4, 8, 3);
  for (unsigned int ell = 0; ell <= 3; ++ell)
    EXPECT_LT(exact.MomentAliasing(ell), 1.0e-12);

  const GLCProductQuadrature3DXYZ galerkin(
    2, 4, 2, false, OperatorConstructionMethod::GALERKIN_ONE);
  EXPECT_EQ(galerkin.MomentAliasing(2), 0.0);
}

TEST(QuadratureTest, ZerothMomentAliasing)
{
  // One polar level per hemisphere puts every direction at mu = 1/sqrt(3), where P_2 vanishes but
  // P_4 = -7/18. The sphere integral of the harmonic (4, 0) under D^T M is therefore
  // (2 * 4 + 1) P_4(1/sqrt(3)) = -3.5 instead of zero, and every lower harmonic integrates to zero.
  const GLCProductQuadrature2DXY one_level(2, 16, 5);
  EXPECT_NEAR(one_level.ZerothMomentAliasing(5), 3.5, 1.0e-12);
  EXPECT_NEAR(one_level.ZerothMomentAliasing(4), 3.5, 1.0e-12);
  EXPECT_LT(one_level.ZerothMomentAliasing(3), 1.0e-12);

  // Two polar levels per hemisphere integrate P_l(mu) through degree 7, so row 0 is exact through
  // scattering order 7 although D^T M is not the identity at scattering order 5.
  const GLCProductQuadrature2DXY two_levels(4, 16, 7);
  EXPECT_LT(two_levels.ZerothMomentAliasing(7), 1.0e-12);
  EXPECT_LT(two_levels.ZerothMomentAliasing(7), AngularQuadrature::moment_operator_tolerance);
  EXPECT_GT(one_level.ZerothMomentAliasing(5), AngularQuadrature::moment_operator_tolerance);

  // Galerkin operators are inverse to each other by construction, so the directions that alias with
  // the standard operators do not.
  for (const auto method :
       {OperatorConstructionMethod::GALERKIN_ONE, OperatorConstructionMethod::GALERKIN_THREE})
  {
    const GLCProductQuadrature2DXY galerkin(2, 16, 5, false, method);
    EXPECT_LT(galerkin.ZerothMomentAliasing(5), 1.0e-12);
  }
}
