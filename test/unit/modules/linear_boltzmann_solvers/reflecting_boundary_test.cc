// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/boundary/reflecting_boundary.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/steady_state_solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/groupset/lbs_groupset.h"
#include "framework/gpu/device_binding.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/curvilinear_product_quadrature.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/math/quadratures/angular/sldfe_sq_quadrature.h"
#include "framework/runtime.h"
#include "test/unit/common/mesh_builders.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

using namespace opensn;

namespace
{

// Two 2D directions that are mirror images across a constant-x plane, with given weights.
class MirrorPairQuadrature : public AngularQuadrature
{
public:
  MirrorPairQuadrature(double weight, double mirror_weight)
    : AngularQuadrature(AngularQuadratureType::PRODUCT_QUADRATURE, 2, 0)
  {
    omegas_ = {Vector3(0.6, 0.0, 0.8), Vector3(-0.6, 0.0, 0.8)};
    weights_ = {weight, mirror_weight};
  }

  std::string GetName() const override { return "MirrorPairQuadrature"; }
};

// The weight tolerance that MapReflectedDirections accepts.
double
WeightTolerance(double weight, double mirror_weight)
{
  return 64.0 * std::numeric_limits<double>::epsilon() *
         std::max({1.0, std::fabs(weight), std::fabs(mirror_weight)});
}

} // namespace

TEST(ReflectingBoundaryTest, MapsDirectionsToTheirMirrorImages)
{
  const GLCProductQuadrature3DXYZ quadrature(4, 8, 0);
  const std::vector<Vector3> normals = {Vector3(-1.0, 0.0, 0.0),
                                        Vector3(1.0, 0.0, 0.0),
                                        Vector3(0.0, -1.0, 0.0),
                                        Vector3(0.0, 1.0, 0.0),
                                        Vector3(0.0, 0.0, -1.0),
                                        Vector3(0.0, 0.0, 1.0)};
  for (const auto& normal : normals)
  {
    const auto reflected = ReflectingBoundary::MapReflectedDirections(
      quadrature, normal, CoordinateSystemType::CARTESIAN);
    ASSERT_EQ(reflected.size(), quadrature.GetNumAngles());
    for (size_t n = 0; n < reflected.size(); ++n)
    {
      const auto& omega = quadrature.GetOmega(n);
      const auto& mirror = quadrature.GetOmega(reflected[n]);
      const auto expected = omega - 2.0 * normal * omega.Dot(normal);
      EXPECT_NEAR((mirror - expected).Norm(), 0.0, 1.0e-12);
      EXPECT_EQ(reflected[reflected[n]], n);
      EXPECT_NEAR(quadrature.GetWeight(reflected[n]),
                  quadrature.GetWeight(n),
                  WeightTolerance(quadrature.GetWeight(n), quadrature.GetWeight(reflected[n])));
    }
  }
}

TEST(ReflectingBoundaryTest, MapsLocallyRefinedMirrorPairs)
{
  SLDFEsqQuadrature2DXY quadrature(0, 0);
  const Vector3 normal(1.0, 0.0, 0.0);
  // Concentrate directions about both normals. At depth 12, several
  // distinct candidates have dot products within 1e-8 of unity.
  for (int depth = 0; depth < 12; ++depth)
  {
    const double width = std::ldexp(0.8, -depth);
    quadrature.LocallyRefine(normal, width);
    quadrature.LocallyRefine(-1.0 * normal, width);
  }
  const auto reflected =
    ReflectingBoundary::MapReflectedDirections(quadrature, normal, CoordinateSystemType::CARTESIAN);
  ASSERT_EQ(reflected.size(), quadrature.GetNumAngles());
  for (size_t n = 0; n < reflected.size(); ++n)
  {
    const auto& omega = quadrature.GetOmega(n);
    const auto& mirror = quadrature.GetOmega(reflected[n]);
    EXPECT_EQ(mirror.x, -omega.x);
    EXPECT_EQ(mirror.y, omega.y);
    EXPECT_EQ(mirror.z, omega.z);
    EXPECT_EQ(reflected[reflected[n]], n);
    EXPECT_EQ(quadrature.GetWeight(reflected[n]), quadrature.GetWeight(n));
  }

  // A further cut on only one side no longer gives a symmetric grid.
  quadrature.LocallyRefine(normal, std::ldexp(0.8, -12));
  EXPECT_THROW(
    ReflectingBoundary::MapReflectedDirections(quadrature, normal, CoordinateSystemType::CARTESIAN),
    std::logic_error);
}

TEST(ReflectingBoundaryTest, RejectsNonReciprocalMirrorPair)
{
  // The third direction is close to the first and has no distinct partner.
  class UnpairedRay : public MirrorPairQuadrature
  {
  public:
    UnpairedRay() : MirrorPairQuadrature(1.0 / 3.0, 1.0 / 3.0)
    {
      omegas_.push_back(Vector3(0.6, 1.e-5, 0.8).Normalized());
      weights_.push_back(1.0 / 3.0);
    }
  };
  EXPECT_THROW(ReflectingBoundary::MapReflectedDirections(
                 UnpairedRay(), Vector3(1.0, 0.0, 0.0), CoordinateSystemType::CARTESIAN),
               std::logic_error);
}

TEST(ReflectingBoundaryTest, PreservesAngularTolerance)
{
  // Tilting the normal by alpha separates the mirror from the supplied
  // direction by 2 * 0.6 * sin(alpha). Test either side of sqrt(2e-8).
  const MirrorPairQuadrature pair(0.5, 0.5);
  const auto inside = Vector3(1.0, 1.e-4, 0.0).Normalized();
  const auto outside = Vector3(1.0, 1.3e-4, 0.0).Normalized();
  const auto reflected =
    ReflectingBoundary::MapReflectedDirections(pair, inside, CoordinateSystemType::CARTESIAN);
  ASSERT_EQ(reflected.size(), 2U);
  EXPECT_EQ(reflected[0], 1U);
  EXPECT_EQ(reflected[1], 0U);
  EXPECT_THROW(
    ReflectingBoundary::MapReflectedDirections(pair, outside, CoordinateSystemType::CARTESIAN),
    std::logic_error);
}

TEST(ReflectingBoundaryTest, MapsRZDirectionsOnTheAxisAndConstantZPlanes)
{
  const GLCProductQuadrature2DRZ quadrature(4, 8, 0);
  // The symmetry axis (rmin) and the constant-z planes (zmin, zmax).
  const std::vector<Vector3> normals = {
    Vector3(-1.0, 0.0, 0.0), Vector3(0.0, -1.0, 0.0), Vector3(0.0, 1.0, 0.0)};
  for (const auto& normal : normals)
  {
    const auto reflected = ReflectingBoundary::MapReflectedDirections(
      quadrature, normal, CoordinateSystemType::CYLINDRICAL);
    ASSERT_EQ(reflected.size(), quadrature.GetNumAngles());
    for (size_t n = 0; n < reflected.size(); ++n)
    {
      const auto& omega = quadrature.GetOmega(n);
      const auto expected = omega - 2.0 * normal * omega.Dot(normal);
      EXPECT_NEAR((quadrature.GetOmega(reflected[n]) - expected).Norm(), 0.0, 1.0e-12);
      EXPECT_EQ(reflected[reflected[n]], n);
    }
  }
}

TEST(ReflectingBoundaryTest, RejectsRZOuterRadialBoundary)
{
  const GLCProductQuadrature2DRZ quadrature(4, 8, 0);
  EXPECT_THROW(ReflectingBoundary::MapReflectedDirections(
                 quadrature, Vector3(1.0, 0.0, 0.0), CoordinateSystemType::CYLINDRICAL),
               std::invalid_argument);
}

TEST(ReflectingBoundaryTest, MapsSphericalMuToMinusMu)
{
  const GLProductQuadrature1DSpherical quadrature(8, 0);
  const auto reflected = ReflectingBoundary::MapReflectedDirections(
    quadrature, Vector3(0.0, 0.0, 1.0), CoordinateSystemType::SPHERICAL);
  ASSERT_EQ(reflected.size(), quadrature.GetNumAngles());
  for (size_t n = 0; n < reflected.size(); ++n)
  {
    const auto& omega = quadrature.GetOmega(n);
    const auto& mirror = quadrature.GetOmega(reflected[n]);
    EXPECT_NE(reflected[n], n);
    EXPECT_NEAR(mirror.z, -omega.z, 1.0e-12);
    EXPECT_NEAR(mirror.x, omega.x, 1.0e-12);
    EXPECT_EQ(reflected[reflected[n]], n);
  }
}

TEST(ReflectingBoundaryTest, RejectsMirrorDirectionsWithDifferentWeights)
{
  const Vector3 normal(-1.0, 0.0, 0.0);

  // Equal weights: the pair maps onto itself.
  const auto reflected = ReflectingBoundary::MapReflectedDirections(
    MirrorPairQuadrature(0.5, 0.5), normal, CoordinateSystemType::CARTESIAN);
  ASSERT_EQ(reflected.size(), 2U);
  EXPECT_EQ(reflected[0], 1U);
  EXPECT_EQ(reflected[1], 0U);

  // Different weights: the boundary would not conserve the reflected current.
  EXPECT_THROW(ReflectingBoundary::MapReflectedDirections(
                 MirrorPairQuadrature(0.5, 0.75), normal, CoordinateSystemType::CARTESIAN),
               std::logic_error);
}

TEST(ReflectingBoundaryTest, RejectsQuadratureWithoutMirrorDirection)
{
  // The mirror of (0.6, 0, 0.8) across a constant-z plane, (0.6, 0, -0.8), is not in the set.
  EXPECT_THROW(ReflectingBoundary::MapReflectedDirections(MirrorPairQuadrature(0.5, 0.5),
                                                          Vector3(0.0, 0.0, 1.0),
                                                          CoordinateSystemType::CARTESIAN),
               std::logic_error);
}

TEST(ReflectingBoundaryTest, RejectsInvalidAngularFluxGroupsets)
{
  const auto mesh = BuildBoxMesh(1.0, 2, 0.0);
  std::vector<LBSGroupset> groupsets{LBSGroupset(0)};
  groupsets.front().size = 1;
  BoundaryBank bank(groupsets);
  const ReflectingBoundary boundary(
    bank, std::numeric_limits<std::uint64_t>::max(), mesh, groupsets, Vector3(-1.0, 0.0, 0.0));
  EXPECT_EQ(boundary.GetAngularFluxFieldSize(0), 0U);
  EXPECT_THROW(boundary.GetAngularFluxFieldSize(-1), std::out_of_range);
  EXPECT_THROW(boundary.GetAngularFluxFieldSize(1), std::out_of_range);
}

/*
 * WGDSA adds -3/2 mu J to the lagged fluxes of a reflecting boundary, with J the current of their
 * change. The fluxes here are uniform: the new value is 3 and the old one 2. The change c is 1 with
 * subtract_old and 3 without it. With half-range moments m1 = sum w mu and m2 = sum w mu^2 = 1/6,
 * which the quadrature integrates exactly for its unit weight sum, J = c m1. Every new value
 * becomes 3 - 3/2 mu c m1, and the current of the change becomes c m1 (1 - 3/2 m2) = 3/4 c m1.
 */
TEST(ReflectingBoundaryTest, AddsTheCurrentToTheLaggedFluxes)
{
  auto mesh = BuildSquareMesh(1.0, 4, 0.0);
  mesh->SetUniformBlockID(0);

  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 0}));
  const std::shared_ptr<AngularQuadrature> quadrature =
    std::make_shared<GLCProductQuadrature2DXY>(4, 8, 0);
  groupset.AddParameter("angular_quadrature", quadrature);
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  groupsets.AddParameter(groupset);

  ParameterBlock material("0");
  material.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  material.AddParameter(
    "xs", std::make_shared<MultiGroupXS>(MultiGroupXS::CreateSimpleOneGroup(1.0, 0.0)));
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  xs_map.AddParameter(material);

  ParameterBlock boundaries("boundary_conditions");
  boundaries.ChangeToArray();
  for (const std::string name : {"xmin", "xmax"})
  {
    ParameterBlock boundary(std::to_string(boundaries.GetNumParameters()));
    boundary.AddParameter("name", name);
    boundary.AddParameter("type", std::string("reflecting"));
    boundaries.AddParameter(boundary);
  }

  ParameterBlock params;
  params.AddParameter("mesh", mesh);
  params.AddParameter("num_groups", 1);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(boundaries);
  auto problem = DiscreteOrdinatesProblem::Create(params);

  double m1 = 0.0;
  double m2 = 0.0;
  double mu_min = 1.0;
  double mu_max = 0.0;
  for (size_t n = 0; n < quadrature->GetNumAngles(); ++n)
  {
    const double mu = quadrature->GetOmega(n).x;
    if (mu <= 0.0)
      continue;
    m1 += quadrature->GetWeight(n) * mu;
    m2 += quadrature->GetWeight(n) * mu * mu;
    mu_min = std::min(mu_min, mu);
    mu_max = std::max(mu_max, mu);
  }
  ASSERT_NEAR(m2, 1.0 / 6.0, 1.0e-12);

  unsigned int num_lagging = 0;
  for (const auto& [id, boundary] : problem->GetSweepBoundaries())
  {
    const auto size = boundary->CountDelayedAngularDOFsNew(0);
    if (size == 0)
      continue;
    ++num_lagging;
    for (const bool subtract_old : {true, false})
    {
      size_t index = 0;
      boundary->SetOldDelayedAngularDOFsFromVector(0, std::vector<double>(size, 2.0), index);
      index = 0;
      boundary->SetNewDelayedAngularDOFsFromVector(0, std::vector<double>(size, 3.0), index);
      boundary->AddCurrentToNewDelayedAngularFlux(0, *quadrature, subtract_old);

      const double current = (subtract_old ? 1.0 : 3.0) * m1;
      std::vector<double> values;
      boundary->AppendNewDelayedAngularDOFsToVector(0, values);
      ASSERT_EQ(values.size(), size);
      EXPECT_NEAR(*std::ranges::max_element(values), 3.0 - 1.5 * mu_min * current, 1.0e-12);
      EXPECT_NEAR(*std::ranges::min_element(values), 3.0 - 1.5 * mu_max * current, 1.0e-12);

      boundary->TallyDelayedIncomingCurrent(
        0,
        *quadrature,
        subtract_old,
        [&](std::uint32_t, unsigned int, unsigned int, unsigned int, double value)
        { EXPECT_NEAR(value, 0.75 * current, 1.0e-12); });
    }
  }
  // One boundary of the pair lags. With several ranks, a rank may not touch it.
  mpi_comm.all_reduce(num_lagging, mpi::op::max<unsigned int>());
  EXPECT_EQ(num_lagging, 1U);
}

TEST(ReflectingBoundaryTest, DeviceCBCBoundaryTransferPreservesLeakage)
{
  if (mpi_comm.size() != 1 or GetVisibleGPUIDs().empty())
    GTEST_SKIP() << "This test requires one rank with a GPU.";

  auto mesh = BuildBoxMesh(1.0, 2, 0.0);
  mesh->SetUniformBlockID(0);

  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 0}));
  const std::shared_ptr<AngularQuadrature> quadrature =
    std::make_shared<GLCProductQuadrature3DXYZ>(2, 4, 0);
  groupset.AddParameter("angular_quadrature", quadrature);
  groupset.AddParameter("inner_linear_method", std::string("classic_richardson"));
  groupset.AddParameter("allow_cycles", false);
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  groupsets.AddParameter(groupset);

  ParameterBlock material("0");
  material.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  material.AddParameter(
    "xs", std::make_shared<MultiGroupXS>(MultiGroupXS::CreateSimpleOneGroup(1.0, 0.0)));
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  xs_map.AddParameter(material);

  ParameterBlock boundaries("boundary_conditions");
  boundaries.ChangeToArray();
  for (const std::string name : {"xmin", "xmax", "ymin", "zmax"})
  {
    const bool is_source = name == "zmax";
    ParameterBlock boundary(std::to_string(boundaries.GetNumParameters()));
    boundary.AddParameter("name", name);
    boundary.AddParameter("type", std::string(is_source ? "isotropic" : "reflecting"));
    if (is_source)
      boundary.AddParameter(ParameterBlock("group_strength", std::vector<double>{1.0}));
    boundaries.AddParameter(boundary);
  }

  ParameterBlock params;
  params.AddParameter("mesh", mesh);
  params.AddParameter("num_groups", 1);
  params.AddParameter("sweep_type", std::string("CBC"));
  params.AddParameter("use_gpus", true);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(boundaries);
  ParameterBlock options("options");
  options.AddParameter("save_angular_flux", true);
  params.AddParameter(options);
  auto problem = DiscreteOrdinatesProblem::Create(params);

  ParameterBlock solve_params;
  solve_params.AddParameter("problem", std::shared_ptr<Problem>(problem));
  auto solver = SteadyStateSourceSolver::Create(solve_params);
  solver->Initialize();
  solver->Execute();
  ASSERT_TRUE(solver->IsConverged());

  problem->TransferDeviceBoundaryData(0, true, true);
  const auto Leakage = [&](const std::string& name)
  { return ComputeLeakage(*problem, 0, problem->FindBoundaryID(name).value()).at(0); };
  EXPECT_NEAR(Leakage("xmax"), 0.0, 1.0e-12);

  // Without a volume source, the net leakage and the absorption of the last sweep add up to zero.
  // The inflow at zmax drives a positive outflow through both vacuum boundaries.
  double balance = 0.0;
  for (const auto* name : {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax"})
    balance += Leakage(name);
  const auto phi = std::as_const(problem->GetPhiNewLocal()).Data();
  const auto& layout = problem->GetFluxMomentLayout();
  double absorption = 0.0;
  for (const auto& cell : mesh->GetLocalCells())
  {
    const auto& volumes = problem->GetUnitCellMatrices().at(cell->local_id).intV_shapeI;
    for (unsigned int i = 0; i < volumes.Rows(); ++i)
      absorption +=
        volumes(i) *
        phi[layout.MapDOF(problem->GetSpatialDiscretization().MapDOFLocal(*cell, i), 0, 0)];
  }
  EXPECT_GT(absorption, 0.0);
  EXPECT_NEAR(balance + absorption, 0.0, 1.0e-12);
  const auto zmin_leakage = Leakage("zmin");
  const auto ymax_leakage = Leakage("ymax");
  EXPECT_GT(zmin_leakage, 0.0);
  EXPECT_GT(ymax_leakage, 0.0);

  const auto& boundaries_by_id = problem->GetSweepBoundaries();
  const auto xmin = problem->FindBoundaryID("xmin").value();
  auto& lagged = *boundaries_by_id.at(xmin);
  ASSERT_GT(lagged.CountDelayedAngularDOFsOld(0), 0U);
  std::vector<double> old_flux(lagged.CountDelayedAngularDOFsOld(0), 2.0);
  std::vector<double> new_flux(lagged.CountDelayedAngularDOFsNew(0), 3.0);
  std::size_t index = 0;
  lagged.SetOldDelayedAngularDOFsFromVector(0, old_flux, index);
  index = 0;
  lagged.SetNewDelayedAngularDOFsFromVector(0, new_flux, index);
  const auto zmax = problem->FindBoundaryID("zmax").value();
  auto* source = boundaries_by_id.at(zmax)->GetBoundaryFlux(0);
  *source = 4.0;

  problem->TransferDeviceBoundaryData(0, false);

  std::vector<double> actual_old;
  std::vector<double> actual_new;
  lagged.AppendOldDelayedAngularDOFsToVector(0, actual_old);
  lagged.AppendNewDelayedAngularDOFsToVector(0, actual_new);
  EXPECT_EQ(actual_old, old_flux);
  EXPECT_EQ(actual_new, new_flux);
  EXPECT_DOUBLE_EQ(*source, 4.0);

  // Compare the host range with the inflow record from the saved device angular flux.
  ASSERT_TRUE(problem->HasBoundaryInflow());
  const auto ymin = problem->FindBoundaryID("ymin").value();
  auto& mirror = *boundaries_by_id.at(ymin);
  double max_inflow = 0.0;
  for (const auto& cell : mesh->GetLocalCells())
    for (unsigned int f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];
      if (face.has_neighbor or face.neighbor_id != ymin)
        continue;
      for (unsigned int n = 0; n < quadrature->GetNumAngles(); ++n)
        if (quadrature->GetOmega(n).Dot(face.normal) < 0.0)
          for (unsigned int fi = 0; fi < face.vertex_ids.size(); ++fi)
          {
            const auto expected = problem->GetBoundaryInflow(0, cell->local_id, f, fi, n, 0);
            EXPECT_DOUBLE_EQ(*mirror.PsiIncoming(cell->local_id, f, fi, n, 0, 0), expected);
            max_inflow = std::max(max_inflow, expected);
          }
    }
  EXPECT_GT(max_inflow, 0.0);

  problem->TransferDeviceBoundaryData(0, true);
  EXPECT_DOUBLE_EQ(Leakage("zmin"), zmin_leakage);
  EXPECT_DOUBLE_EQ(Leakage("ymax"), ymax_leakage);
}
