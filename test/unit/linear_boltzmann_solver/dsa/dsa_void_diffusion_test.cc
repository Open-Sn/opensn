// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_curvilinear_problem/discrete_ordinates_curvilinear_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/curvilinear_product_quadrature.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/logical_volume/rpp_logical_volume.h"
#include "framework/mesh/mesh_generator/orthogonal_mesh_generator.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

using namespace opensn;

namespace
{

/// Nodes from 0 to `length` with `per_unit` cells per unit length.
std::vector<double>
Nodes(int length, int per_unit)
{
  std::vector<double> nodes;
  for (int i = 0; i <= length * per_unit; ++i)
    nodes.push_back(static_cast<double>(i) / per_unit);
  return nodes;
}

std::shared_ptr<Mesh>
BuildMesh(const std::vector<std::vector<double>>& node_sets, const std::string& coord_sys)
{
  ParameterBlock array("node_sets");
  for (std::size_t i = 0; i < node_sets.size(); ++i)
    array.AddParameter(ParameterBlock(std::to_string(i + 1), node_sets[i]));
  array.ChangeToArray();
  ParameterBlock block("");
  block.AddParameter(array);
  block.AddParameter("coord_sys", coord_sys);
  auto params = OrthogonalMeshGenerator::GetInputParameters();
  params.AssignParameters(block);
  return OrthogonalMeshGenerator(params).Execute();
}

/// Sets block 1 in the box [xmin, xmax] x [ymin, ymax] x [zmin, zmax], unbounded where not given.
void
SetBlock1(Mesh& grid,
          const std::vector<std::pair<std::string, double>>& bounds,
          const std::vector<std::string>& infinite)
{
  ParameterBlock box;
  for (const auto& [name, value] : bounds)
    box.AddParameter(name, value);
  for (const auto& name : infinite)
    box.AddParameter(name, true);
  grid.SetBlockIDFromLogicalVolume(*RPPLogicalVolume::Create(box), 1, true);
}

std::shared_ptr<MultiGroupXS>
LoadXS(const std::string& contents)
{
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = std::filesystem::temp_directory_path() /
                    ("opensn_dsa_void_diffusion_r" + std::to_string(mpi_comm.rank()) + "_" +
                     std::to_string(now) + ".xs");
  {
    std::ofstream out(path);
    out << contents;
  }
  auto xs = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path.string()));
  std::filesystem::remove(path);
  return xs;
}

std::shared_ptr<MultiGroupXS>
OneGroupXS(double sigma_t)
{
  return std::make_shared<MultiGroupXS>(MultiGroupXS::CreateSimpleOneGroup(sigma_t, 0.5));
}

/// Parameters of a problem with block 0 of `scatterer`, block 1 of `inner`, and one groupset.
ParameterBlock
ProblemParams(const std::shared_ptr<Mesh>& grid,
              int num_groups,
              const std::shared_ptr<AngularQuadrature>& quadrature,
              const std::shared_ptr<MultiGroupXS>& scatterer,
              const std::shared_ptr<MultiGroupXS>& inner,
              double void_sigma_tr,
              bool apply_tgdsa = false)
{
  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, num_groups - 1}));
  groupset.AddParameter("angular_quadrature", quadrature);
  if (apply_tgdsa)
    groupset.AddParameter("apply_tgdsa", true);
  ParameterBlock groupsets("groupsets");
  groupsets.AddParameter(groupset);
  groupsets.ChangeToArray();

  ParameterBlock xs_map("xs_map");
  int block = 0;
  for (const auto& xs : {scatterer, inner})
  {
    ParameterBlock entry(std::to_string(block));
    entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{block}));
    entry.AddParameter("xs", xs);
    xs_map.AddParameter(entry);
    ++block;
  }
  xs_map.ChangeToArray();

  ParameterBlock options("options");
  options.AddParameter("dsa_void_sigma_tr", void_sigma_tr);

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", num_groups);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(options);
  return params;
}

void
ExpectRelativeNear(double actual, double expected)
{
  EXPECT_NEAR(actual, expected, 1.0e-12 * std::fabs(expected));
}

} // namespace

// A slab cell of unit width with walls on both sides has V / S = 1/2. The void groups follow the
// current cross sections, so an in-place Scale that moves group 0 out of the void class gives it
// 1/(3 sigma_tr), and the coefficient of the other group follows its scaled cross section.
TEST(DSAVoidDiffusionTest, FollowsInPlaceScaling)
{
  auto grid = BuildMesh({Nodes(3, 4)}, "cartesian");
  grid->SetUniformBlockID(0);
  SetBlock1(*grid, {{"zmin", 1.0}, {"zmax", 2.0}}, {"infx", "infy"});

  auto scatterer = LoadXS("NUM_GROUPS 2\nNUM_MOMENTS 1\n"
                          "SIGMA_T_BEGIN\n0 1.0\n1 1.0\nSIGMA_T_END\n");
  auto thin = LoadXS("NUM_GROUPS 2\nNUM_MOMENTS 1\n"
                     "SIGMA_T_BEGIN\n0 1.0e-6\n1 0.5\nSIGMA_T_END\n");
  const auto quadrature =
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLProductQuadrature1DSlab>(2, 0));
  auto problem =
    DiscreteOrdinatesProblem::Create(ProblemParams(grid, 2, quadrature, scatterer, thin, 1.0e-3));

  auto diffusion = problem->GetDSADiffusionCoefficient(*thin);
  ASSERT_EQ(diffusion.size(), 2U);
  ExpectRelativeNear(diffusion[0], 0.5);
  ExpectRelativeNear(diffusion[1], 1.0 / (3.0 * 0.5));

  thin->Scale(1.0e4);
  diffusion = problem->GetDSADiffusionCoefficient(*thin);
  ExpectRelativeNear(diffusion[0], 1.0 / (3.0 * 1.0e-2));
  ExpectRelativeNear(diffusion[1], 1.0 / (3.0 * 5.0e3));

  thin->Scale(1.0);
  diffusion = problem->GetDSADiffusionCoefficient(*thin);
  ExpectRelativeNear(diffusion[0], 0.5);
  ExpectRelativeNear(diffusion[1], 1.0 / (3.0 * 0.5));

  // A material without void groups keeps its own coefficient.
  ExpectRelativeNear(problem->GetDSADiffusionCoefficient(*scatterer)[0], 1.0 / 3.0);
}

// A spherical void shell between r = 1 and r = 2, with walls at both radii, has
// V / S = (4 pi/3)(2^3 - 1^3) / (4 pi (1^2 + 2^2)) = 7/15. The slab length over the spherical
// wall area would give 1 / (20 pi).
TEST(DSAVoidDiffusionTest, SphericalShellUsesPhysicalVolumeAndArea)
{
  auto grid = BuildMesh({Nodes(3, 4)}, "spherical");
  grid->SetUniformBlockID(0);
  SetBlock1(*grid, {{"zmin", 1.0}, {"zmax", 2.0}}, {"infx", "infy"});

  auto void_xs = OneGroupXS(0.0);
  const auto quadrature =
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLProductQuadrature1DSpherical>(4, 0));
  auto problem = DiscreteOrdinatesCurvilinearProblem::Create(
    ProblemParams(grid, 1, quadrature, OneGroupXS(1.0), void_xs, 1.0e-12));

  ExpectRelativeNear(problem->GetDSADiffusionCoefficient(*void_xs)[0], 7.0 / 15.0);
}

// An L-shaped r-z void of the cells [1, 2] x [1, 3] and [2, 3] x [1, 2], with walls on every
// face, revolved about the axis: V = 2 pi (3/2 + 3/2 + 5/2) and S = 2 pi (2 + 2 + 3 + 4 + 4), so
// V / S = 11/30. The plane area over the plane perimeter would give 3/8.
TEST(DSAVoidDiffusionTest, CylindricalRegionUsesRevolvedVolumeAndArea)
{
  auto grid = BuildMesh({Nodes(4, 2), Nodes(4, 2)}, "cylindrical");
  grid->SetUniformBlockID(0);
  SetBlock1(*grid, {{"xmin", 1.0}, {"xmax", 2.0}, {"ymin", 1.0}, {"ymax", 3.0}}, {"infz"});
  SetBlock1(*grid, {{"xmin", 2.0}, {"xmax", 3.0}, {"ymin", 1.0}, {"ymax", 2.0}}, {"infz"});

  auto void_xs = OneGroupXS(0.0);
  const auto quadrature =
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLCProductQuadrature2DRZ>(2, 4, 0));
  auto problem = DiscreteOrdinatesCurvilinearProblem::Create(
    ProblemParams(grid, 1, quadrature, OneGroupXS(1.0), void_xs, 1.0e-12));

  ExpectRelativeNear(problem->GetDSADiffusionCoefficient(*void_xs)[0], 11.0 / 30.0);
}

// PackGroupsetXS adds the time absorption tau = 1/(v theta dt) to the coefficient of a void group
// as D0 / (1 + 3 D0 tau) with D0 = V / S. A slab cell of unit width with walls on both sides has
// V / S = 1/2, and 1/v = 2 with 1/(theta dt) = 1/4 gives tau = 1/2, so D = (1/2)/(7/4) = 2/7.
// The scatterer (sigma_tr = 1) gets 1/(3 (1 + 1/2)) = 2/9.
TEST(DSAVoidDiffusionTest, PackGroupsetXSAddsTimeAbsorptionToVoidCoefficient)
{
  auto grid = BuildMesh({Nodes(3, 4)}, "cartesian");
  grid->SetUniformBlockID(0);
  SetBlock1(*grid, {{"zmin", 1.0}, {"zmax", 2.0}}, {"infx", "infy"});

  auto scatterer = LoadXS("NUM_GROUPS 1\nNUM_MOMENTS 1\n"
                          "SIGMA_T_BEGIN\n0 1.0\nSIGMA_T_END\n"
                          "INV_VELOCITY_BEGIN\n0 2.0\nINV_VELOCITY_END\n");
  auto void_xs = LoadXS("NUM_GROUPS 1\nNUM_MOMENTS 1\n"
                        "SIGMA_T_BEGIN\n0 0.0\nSIGMA_T_END\n"
                        "INV_VELOCITY_BEGIN\n0 2.0\nINV_VELOCITY_END\n");
  const auto quadrature =
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLProductQuadrature1DSlab>(2, 0));
  auto problem = DiscreteOrdinatesProblem::Create(
    ProblemParams(grid, 1, quadrature, scatterer, void_xs, 1.0e-12));

  const auto steady = PackGroupsetXS(*problem, 0, 0, 0.0);
  ExpectRelativeNear(steady.at(1).Dg.at(0), 0.5);
  ExpectRelativeNear(steady.at(0).Dg.at(0), 1.0 / 3.0);

  const auto transient = PackGroupsetXS(*problem, 0, 0, 0.25);
  ExpectRelativeNear(transient.at(1).Dg.at(0), 2.0 / 7.0);
  ExpectRelativeNear(transient.at(1).sigR.at(0), 0.5);
  ExpectRelativeNear(transient.at(0).Dg.at(0), 2.0 / 9.0);
}

// The void groups and regions follow the mode. With sigma_t = (2, 1) and the P1 transfer
// S1[1][0] = 0.9995, the forward transport cross sections are (2 - 0.9995, 1) and the adjoint
// ones (2, 1 - 0.9995). With the threshold 1e-3 only adjoint group 1 is void, so the forward
// problem keeps 1/(3 sigma_tr) in both groups. Switching to adjoint mode rebuilds the regions and
// gives group 1 the V / S of the slab cell, 1/2.
TEST(DSAVoidDiffusionTest, AdjointModeUsesAdjointTransportCrossSection)
{
  auto grid = BuildMesh({Nodes(3, 4)}, "cartesian");
  grid->SetUniformBlockID(0);
  SetBlock1(*grid, {{"zmin", 1.0}, {"zmax", 2.0}}, {"infx", "infy"});

  auto scatterer = LoadXS("NUM_GROUPS 2\nNUM_MOMENTS 1\n"
                          "SIGMA_T_BEGIN\n0 1.0\n1 1.0\nSIGMA_T_END\n");
  auto forward_peaked = LoadXS("NUM_GROUPS 2\nNUM_MOMENTS 2\n"
                               "SIGMA_T_BEGIN\n0 2.0\n1 1.0\nSIGMA_T_END\n"
                               "TRANSFER_MOMENTS_BEGIN\n"
                               "M_GFROM_GTO_VAL 0 0 1 1.0\n"
                               "M_GFROM_GTO_VAL 1 0 1 0.9995\n"
                               "TRANSFER_MOMENTS_END\n");
  const auto quadrature =
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLProductQuadrature1DSlab>(2, 1));
  auto problem = DiscreteOrdinatesProblem::Create(
    ProblemParams(grid, 2, quadrature, scatterer, forward_peaked, 1.0e-3));

  auto diffusion = problem->GetDSADiffusionCoefficient(*forward_peaked);
  ASSERT_EQ(diffusion.size(), 2U);
  ExpectRelativeNear(diffusion[0], 1.0 / (3.0 * (2.0 - 0.9995)));
  ExpectRelativeNear(diffusion[1], 1.0 / 3.0);

  problem->SetAdjoint(true);
  diffusion = problem->GetDSADiffusionCoefficient(*forward_peaked);
  ExpectRelativeNear(diffusion[0], 1.0 / 6.0);
  ExpectRelativeNear(diffusion[1], 0.5);

  problem->SetAdjoint(false);
  diffusion = problem->GetDSADiffusionCoefficient(*forward_peaked);
  ExpectRelativeNear(diffusion[0], 1.0 / (3.0 * (2.0 - 0.9995)));
  ExpectRelativeNear(diffusion[1], 1.0 / 3.0);
}

// Without TGDSA, an adjoint problem uses the adjoint coefficients only. With sigma_t = (1, 2) and
// S1[1][0] = 0.9995, group 0 is void in forward mode, but the adjoint transport cross sections are
// (1, 1.0005). The regions of the material are therefore not found, and it keeps 1/(3 sigma_tr),
// also when Scale moves both adjoint cross sections below the threshold.
TEST(DSAVoidDiffusionTest, AdjointModeIgnoresForwardVoidGroup)
{
  auto grid = BuildMesh({Nodes(3, 4)}, "cartesian");
  grid->SetUniformBlockID(0);
  SetBlock1(*grid, {{"zmin", 1.0}, {"zmax", 2.0}}, {"infx", "infy"});

  auto scatterer = LoadXS("NUM_GROUPS 2\nNUM_MOMENTS 1\n"
                          "SIGMA_T_BEGIN\n0 1.0\n1 1.0\nSIGMA_T_END\n");
  auto forward_void = LoadXS("NUM_GROUPS 2\nNUM_MOMENTS 2\n"
                             "SIGMA_T_BEGIN\n0 1.0\n1 2.0\nSIGMA_T_END\n"
                             "TRANSFER_MOMENTS_BEGIN\n"
                             "M_GFROM_GTO_VAL 0 0 1 1.0\n"
                             "M_GFROM_GTO_VAL 1 0 1 0.9995\n"
                             "TRANSFER_MOMENTS_END\n");
  const auto quadrature =
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLProductQuadrature1DSlab>(2, 1));
  auto problem = DiscreteOrdinatesProblem::Create(
    ProblemParams(grid, 2, quadrature, scatterer, forward_void, 1.0e-3));
  problem->SetAdjoint(true);

  for (const double scale : {1.0, 5.0e-4})
  {
    forward_void->Scale(scale);
    const auto diffusion = problem->GetDSADiffusionCoefficient(*forward_void);
    ASSERT_EQ(diffusion.size(), 2U);
    ExpectRelativeNear(diffusion[0], 1.0 / (3.0 * scale));
    ExpectRelativeNear(diffusion[1], 1.0 / (3.0 * scale * 1.0005));
  }
}

// TGDSA collapses the coefficients of the acceleration methods. A void material has no
// group-to-group scattering, so its two-grid spectrum is flat and its collapsed coefficient is
// the V / S of the slab cell, 1/2, in both groups.
TEST(DSAVoidDiffusionTest, TwoGridCollapsedCoefficientUsesVoidCoefficient)
{
  auto grid = BuildMesh({Nodes(3, 4)}, "cartesian");
  grid->SetUniformBlockID(0);
  SetBlock1(*grid, {{"zmin", 1.0}, {"zmax", 2.0}}, {"infx", "infy"});

  auto scatterer = LoadXS("NUM_GROUPS 2\nNUM_MOMENTS 1\n"
                          "SIGMA_T_BEGIN\n0 1.0\n1 2.0\nSIGMA_T_END\n"
                          "TRANSFER_MOMENTS_BEGIN\n"
                          "M_GFROM_GTO_VAL 0 0 0 0.8\n"
                          "M_GFROM_GTO_VAL 0 0 1 0.15\n"
                          "M_GFROM_GTO_VAL 0 1 0 0.05\n"
                          "M_GFROM_GTO_VAL 0 1 1 1.9\n"
                          "TRANSFER_MOMENTS_END\n");
  auto void_xs = LoadXS("NUM_GROUPS 2\nNUM_MOMENTS 1\n"
                        "SIGMA_T_BEGIN\n0 0.0\n1 0.0\nSIGMA_T_END\n"
                        "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 0.0\n"
                        "TRANSFER_MOMENTS_END\n");
  const auto quadrature =
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLProductQuadrature1DSlab>(2, 0));
  auto problem = DiscreteOrdinatesProblem::Create(
    ProblemParams(grid, 2, quadrature, scatterer, void_xs, 1.0e-12, true));

  const auto& tginfo = problem->GetGroupsets().at(0).tg_acceleration_info_.map_mat_id_2_tginfo;
  ExpectRelativeNear(tginfo.at(1).collapsed_D, 0.5);
}
