// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/parameters/parameter_block.h"
#include <gtest/gtest.h>
#include <memory>
#include <optional>
#include <string>
#include <vector>

using namespace opensn;

namespace
{

/// Two-group, one-precursor-family cross sections of a fissionable material.
std::shared_ptr<MultiGroupXS>
FissionableXS()
{
  return std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(
    std::string(OPENSN_TEST_ROOT) + "/assets/xs/xs2g_delayed_crit_1p.cxs"));
}

/// Two-group cross sections without fission.
std::shared_ptr<MultiGroupXS>
NonFissionableXS()
{
  return std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(
    std::string(OPENSN_TEST_ROOT) + "/assets/xs/simple_2g_downscatter_td.cxs"));
}

/// A two-group problem with one material, and use_precursors only when `use_precursors` is set.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(const std::shared_ptr<MultiGroupXS>& xs, const std::optional<bool> use_precursors)
{
  auto grid = BuildSquareMesh(1.0, 2, 0.0);
  grid->SetUniformBlockID(0);

  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 1}));
  groupset.AddParameter(
    "angular_quadrature",
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLCProductQuadrature2DXY>(2, 4, 0)));
  ParameterBlock groupsets("groupsets");
  groupsets.AddParameter(groupset);
  groupsets.ChangeToArray();

  ParameterBlock entry("0");
  entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  entry.AddParameter("xs", xs);
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(entry);
  xs_map.ChangeToArray();

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", 2);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  if (use_precursors.has_value())
  {
    ParameterBlock options("options");
    options.AddParameter("use_precursors", *use_precursors);
    params.AddParameter(options);
  }
  return DiscreteOrdinatesProblem::Create(params);
}

} // namespace

// Without a given value, precursor treatment is on exactly when a material is fissionable.
TEST(PrecursorDefaultTest, FollowsFissionableMaterialWhenNotGiven)
{
  EXPECT_TRUE(MakeProblem(FissionableXS(), std::nullopt)->GetOptions().use_precursors);
  EXPECT_FALSE(MakeProblem(NonFissionableXS(), std::nullopt)->GetOptions().use_precursors);
}

// A given value is kept whatever the materials are.
TEST(PrecursorDefaultTest, GivenValueIsKept)
{
  EXPECT_TRUE(MakeProblem(NonFissionableXS(), true)->GetOptions().use_precursors);
  EXPECT_FALSE(MakeProblem(FissionableXS(), false)->GetOptions().use_precursors);
}

// Replacing the cross sections re-evaluates the default, but not a given value.
TEST(PrecursorDefaultTest, CrossSectionChangeReevaluatesOnlyTheDefault)
{
  auto problem = MakeProblem(NonFissionableXS(), std::nullopt);
  problem->SetBlockID2XSMap({{0, FissionableXS()}});
  EXPECT_TRUE(problem->GetOptions().use_precursors);
  EXPECT_EQ(problem->GetNumPrecursors(), 1);
  problem->SetBlockID2XSMap({{0, NonFissionableXS()}});
  EXPECT_FALSE(problem->GetOptions().use_precursors);

  auto prompt = MakeProblem(NonFissionableXS(), false);
  prompt->SetBlockID2XSMap({{0, FissionableXS()}});
  EXPECT_FALSE(prompt->GetOptions().use_precursors);
}
