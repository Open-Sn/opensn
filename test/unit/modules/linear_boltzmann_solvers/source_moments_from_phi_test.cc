// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/point_source/point_source.h"
#include "modules/linear_boltzmann_solvers/uncollided_problem/uncollided_problem.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/mesh/logical_volume/rpp_logical_volume.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <chrono>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <typeinfo>
#include <vector>

using namespace opensn;

namespace
{

/// Copy of a flux-moment vector, for comparisons.
std::vector<double>
ToVector(const GroupsetBlockedVector& values)
{
  return {values.Data().begin(), values.Data().end()};
}

// Two groups with P1 scattering, up- and downscattering, and fission into both groups. All values
// are dyadic, so the source moments made from dyadic flux moments are exact in double precision.
// kTransfer[ell][g][gp] is the transfer from group gp to group g, kProduction[g][gp] = chi[g] *
// nu * sigma_f[gp] with chi = (0.75, 0.25), nu = 2.5 and sigma_f = (0.0625, 0.125).
constexpr double kTransfer[2][2][2] = {{{0.5, 0.125}, {0.25, 1.0}}, {{0.375, 0.0}, {0.0625, 0.5}}};
constexpr double kProduction[2][2] = {{0.1171875, 0.234375}, {0.0390625, 0.078125}};

std::shared_ptr<MultiGroupXS>
LoadXS(const std::string& contents)
{
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = std::filesystem::temp_directory_path() /
                    ("opensn_source_moments_from_phi_r" + std::to_string(mpi_comm.rank()) + "_" +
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
MakeTwoGroupXS()
{
  return LoadXS("NUM_GROUPS 2\nNUM_MOMENTS 2\n"
                "SIGMA_T_BEGIN\n0 1.0\n1 2.0\nSIGMA_T_END\n"
                "SIGMA_F_BEGIN\n0 0.0625\n1 0.125\nSIGMA_F_END\n"
                "NU_BEGIN\n0 2.5\n1 2.5\nNU_END\n"
                "CHI_BEGIN\n0 0.75\n1 0.25\nCHI_END\n"
                "TRANSFER_MOMENTS_BEGIN\n"
                "M_GFROM_GTO_VAL 0 0 0 0.5\n"
                "M_GFROM_GTO_VAL 0 0 1 0.25\n"
                "M_GFROM_GTO_VAL 0 1 0 0.125\n"
                "M_GFROM_GTO_VAL 0 1 1 1.0\n"
                "M_GFROM_GTO_VAL 1 0 0 0.375\n"
                "M_GFROM_GTO_VAL 1 0 1 0.0625\n"
                "M_GFROM_GTO_VAL 1 1 1 0.5\n"
                "TRANSFER_MOMENTS_END\n");
}

/// One groupset per group, so that the source moments include across-groupset scattering and
/// fission. Without arguments, it is a 2D XY problem with P1 scattering.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(std::shared_ptr<AngularQuadrature> first = nullptr,
            std::shared_ptr<AngularQuadrature> second = nullptr)
{
  if (not first)
    first = std::make_shared<GLCProductQuadrature2DXY>(2, 4, 1);
  if (not second)
    second = first;
  auto grid = first->GetDimension() == 3 ? BuildBoxMesh(1.0, 2, 0.0) : BuildSquareMesh(1.0, 8, 0.0);
  grid->SetUniformBlockID(0);

  ParameterBlock groupsets("groupsets");
  for (int g = 0; g < 2; ++g)
  {
    ParameterBlock groupset(std::to_string(g));
    groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{g, g}));
    groupset.AddParameter("angular_quadrature", g == 0 ? first : second);
    groupsets.AddParameter(groupset);
  }
  groupsets.ChangeToArray();

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter("xs", MakeTwoGroupXS());
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(xs_entry);
  xs_map.ChangeToArray();

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", 2);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  return DiscreteOrdinatesProblem::Create(params);
}

/// Dyadic values offset + step * (k % period), k the local index.
std::vector<double>
MakeVector(std::size_t size, double offset, double step, std::size_t period)
{
  std::vector<double> values(size);
  for (std::size_t k = 0; k < size; ++k)
    values[k] = offset + step * static_cast<double>(k % period);
  return values;
}

/// The source moments of the cross sections above: at every node and moment of degree ell,
/// q_g = sum_gp kTransfer[ell][g][gp] phi_gp, plus sum_gp kProduction[g][gp] phi_gp for ell = 0.
std::vector<double>
ReferenceSourceMoments(const LBSProblem& problem, const std::vector<double>& phi)
{
  const auto& sdm = problem.GetSpatialDiscretization();
  const auto& transport_views = problem.GetCellTransportViews();
  const auto& moment_map = problem.GetGroupset(0).quadrature->GetMomentToHarmonicsIndexMap();
  std::vector<double> q(phi.size(), 0.0);
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
    for (unsigned int i = 0; i < sdm.GetCellNumNodes(*cell); ++i)
      for (unsigned int m = 0; m < problem.GetNumMoments(); ++m)
      {
        const auto ell = moment_map[m].ell;
        for (unsigned int g = 0; g < 2; ++g)
        {
          double value = 0.0;
          for (unsigned int gp = 0; gp < 2; ++gp)
          {
            const double phi_gp = phi[transport_views[cell->local_id].MapDOF(i, m, gp)];
            value += kTransfer[ell][g][gp] * phi_gp;
            if (ell == 0)
              value += kProduction[g][gp] * phi_gp;
          }
          q[transport_views[cell->local_id].MapDOF(i, m, g)] = value;
        }
      }
  return q;
}

// Returns the error of a problem with four groups and one groupset for each quadrature.
std::string
ConfigurationError(const std::vector<std::shared_ptr<AngularQuadrature>>& quadratures)
{
  constexpr int num_groups = 4;
  const int groupset_size = num_groups / static_cast<int>(quadratures.size());
  auto grid = BuildBoxMesh(1.0, 2, 0.0);
  grid->SetUniformBlockID(0);
  ParameterBlock groupsets("groupsets");
  for (std::size_t gs = 0; gs < quadratures.size(); ++gs)
  {
    const int first = static_cast<int>(gs) * groupset_size;
    ParameterBlock groupset(std::to_string(gs));
    groupset.AddParameter(
      ParameterBlock("groups_from_to", std::vector<int>{first, first + groupset_size - 1}));
    groupset.AddParameter("angular_quadrature", quadratures[gs]);
    groupsets.AddParameter(groupset);
  }
  groupsets.ChangeToArray();

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter("xs",
                        LoadXS("NUM_GROUPS 4\nNUM_MOMENTS 1\n"
                               "SIGMA_T_BEGIN\n0 1.0\n1 1.0\n2 1.0\n3 1.0\nSIGMA_T_END\n"));
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(xs_entry);
  xs_map.ChangeToArray();
  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", num_groups);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);

  try
  {
    DiscreteOrdinatesProblem::Create(params);
  }
  catch (const std::invalid_argument& error)
  {
    return error.what();
  }
  return {};
}

} // namespace

// Groupsets whose quadratures list different spherical harmonics, or the same harmonics in a
// different order, are rejected: the moment index would couple different harmonics.
TEST(MakeSourceMomentsFromPhiTest, RejectsDifferentHarmonicsBetweenGroupsets)
{
  const auto full = std::make_shared<GLCProductQuadrature3DXYZ>(4, 8, 2);
  const auto reduced = std::make_shared<GLCProductQuadrature3DXYZ>(
    2, 4, 2, false, OperatorConstructionMethod::GALERKIN_THREE);
  ASSERT_EQ(full->GetScatteringOrder(), reduced->GetScatteringOrder());
  ASSERT_NE(full->GetNumMoments(), reduced->GetNumMoments());
  EXPECT_THROW(MakeProblem(full, reduced), std::invalid_argument);
  EXPECT_THROW(MakeProblem(reduced, full), std::invalid_argument);

  const auto standard = std::make_shared<GLCProductQuadrature3DXYZ>(4, 8, 1);
  const auto galerkin = std::make_shared<GLCProductQuadrature3DXYZ>(
    4, 8, 1, false, OperatorConstructionMethod::GALERKIN_THREE);
  ASSERT_EQ(standard->GetNumMoments(), galerkin->GetNumMoments());
  ASSERT_NE(standard->GetMomentToHarmonicsIndexMap(), galerkin->GetMomentToHarmonicsIndexMap());
  EXPECT_THROW(MakeProblem(standard, galerkin), std::invalid_argument);
  EXPECT_NO_THROW(MakeProblem(standard, standard));
}

// The error lists every groupset with other harmonics.
TEST(MakeSourceMomentsFromPhiTest, ListsEveryGroupsetWithDifferentHarmonics)
{
  const auto standard = std::make_shared<GLCProductQuadrature3DXYZ>(4, 8, 1);
  const auto galerkin = std::make_shared<GLCProductQuadrature3DXYZ>(
    4, 8, 1, false, OperatorConstructionMethod::GALERKIN_THREE);
  ASSERT_NE(standard->GetMomentToHarmonicsIndexMap(), galerkin->GetMomentToHarmonicsIndexMap());

  const auto message = ConfigurationError({standard, galerkin, galerkin, standard});
  for (int gs = 0; gs < 4; ++gs)
  {
    const auto text = "Groupset " + std::to_string(gs) + ": its quadrature selects different";
    EXPECT_EQ(message.find(text) != std::string::npos, gs == 1 or gs == 2) << message;
  }
}

// The form without an argument makes the source moments from phi_new: with phi_old different from
// phi_new, it gives bit for bit the result of the overload given phi_new, equal to the reference
// source moments of phi_new and different from those of phi_old.
TEST(MakeSourceMomentsFromPhiTest, NoArgumentFormUsesPhiNew)
{
  auto problem = MakeProblem();
  const auto num_local_dofs = problem->GetPhiNewLocal().Size();
  ASSERT_EQ(num_local_dofs,
            problem->GetSpatialDiscretization().GetNumLocalDOFs(problem->GetUnknownManager()));
  ASSERT_EQ(problem->GetNumMoments(), 3U);

  const auto phi_new = MakeVector(num_local_dofs, 1.0, 0.125, 11);
  const auto phi_old = MakeVector(num_local_dofs, 4.0, -0.25, 5);
  problem->SetPhiNewFrom(phi_new);
  problem->SetPhiOldFrom(phi_old);

  const auto from_phi_new = problem->MakeSourceMomentsFromPhi();
  const auto expected = ReferenceSourceMoments(*problem, phi_new);
  EXPECT_EQ(from_phi_new, problem->MakeSourceMomentsFromPhi(phi_new));
  EXPECT_EQ(from_phi_new, expected);
  EXPECT_NE(from_phi_new, ReferenceSourceMoments(*problem, phi_old));
}

// The overload makes the source moments from the given flux moments and leaves phi_new, phi_old and
// the external source moments unchanged.
TEST(MakeSourceMomentsFromPhiTest, OverloadLeavesProblemStateUnchanged)
{
  auto problem = MakeProblem();
  const auto num_local_dofs = problem->GetPhiNewLocal().Size();

  const auto phi_new = MakeVector(num_local_dofs, 1.0, 0.125, 11);
  const auto phi_old = MakeVector(num_local_dofs, 4.0, -0.25, 5);
  const auto ext_src = MakeVector(num_local_dofs, -1.0, -0.5, 3);
  const auto phi = MakeVector(num_local_dofs, 0.5, 0.0625, 7);
  problem->SetPhiNewFrom(phi_new);
  problem->SetPhiOldFrom(phi_old);
  problem->SetExtSrcMomentsFrom(ext_src);

  const auto source_moments = problem->MakeSourceMomentsFromPhi(phi);
  EXPECT_EQ(source_moments, ReferenceSourceMoments(*problem, phi));
  EXPECT_NE(source_moments, ReferenceSourceMoments(*problem, phi_new));
  EXPECT_EQ(ToVector(problem->GetPhiNewLocal()), phi_new);
  EXPECT_EQ(ToVector(problem->GetPhiOldLocal()), phi_old);
  EXPECT_EQ(problem->GetExtSrcMomentsLocal(), ext_src);
}

// Flux moments whose size is not the problem's number of local DOFs are refused before any state
// changes. The short vector has the capacity of a correct one, so that a missing check reads
// allocated memory, and it is tried only after the long one has been refused.
TEST(MakeSourceMomentsFromPhiTest, WrongSizeThrows)
{
  auto problem = MakeProblem();
  const auto num_local_dofs = problem->GetPhiNewLocal().Size();
  ASSERT_GT(num_local_dofs, 0U);

  const auto phi_new = MakeVector(num_local_dofs, 1.0, 0.125, 11);
  const auto phi_old = MakeVector(num_local_dofs, 4.0, -0.25, 5);
  problem->SetPhiNewFrom(phi_new);
  problem->SetPhiOldFrom(phi_old);

  const auto too_long = MakeVector(num_local_dofs + 1, 0.5, 0.0625, 7);
  std::vector<double> too_short;
  too_short.reserve(num_local_dofs);
  too_short.assign(num_local_dofs - 1, 0.5);
  ASSERT_THROW(problem->MakeSourceMomentsFromPhi(too_long), std::invalid_argument);
  EXPECT_THROW(problem->MakeSourceMomentsFromPhi(too_short), std::invalid_argument);
  EXPECT_EQ(ToVector(problem->GetPhiNewLocal()), phi_new);
  EXPECT_EQ(ToVector(problem->GetPhiOldLocal()), phi_old);
}

// An UncollidedProblem has no source function, so making the source moments throws a
// std::logic_error (not a subclass such as std::invalid_argument) whose message names the problem
// and the operation, and the problem's flux moments and external source moments are left
// unchanged. The problem has its own name, so that the message is checked for the problem's name
// and not for its type.
TEST(MakeSourceMomentsFromPhiTest, UncollidedProblemThrowsWithoutStateChange)
{
  if (mpi_comm.size() != 1)
    GTEST_SKIP() << "Uncollided flux generation runs with exactly one MPI rank.";

  auto grid = BuildBoxMesh(1.0, 4, 0.0);
  grid->SetUniformBlockID(0);

  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 0}));
  ParameterBlock groupsets("groupsets");
  groupsets.AddParameter(groupset);
  groupsets.ChangeToArray();

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter(
    "xs", std::make_shared<MultiGroupXS>(MultiGroupXS::CreateSimpleOneGroup(1.0, 0.5)));
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(xs_entry);
  xs_map.ChangeToArray();

  ParameterBlock point_source;
  point_source.AddParameter(ParameterBlock("location", std::vector<double>{0.3, 0.4, 0.35}));
  point_source.AddParameter(ParameterBlock("strength", std::vector<double>{1.0}));
  ParameterBlock near_source;
  near_source.AddParameter("xmin", -0.01);
  near_source.AddParameter("xmax", 1.01);
  near_source.AddParameter("ymin", -0.01);
  near_source.AddParameter("ymax", 1.01);
  near_source.AddParameter("zmin", -0.01);
  near_source.AddParameter("zmax", 1.01);

  const std::string problem_name = "uncollided_point_source";
  ParameterBlock params;
  params.AddParameter("name", problem_name);
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", 1);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(ParameterBlock(
    "point_sources", std::vector<std::shared_ptr<PointSource>>{PointSource::Create(point_source)}));
  params.AddParameter("method", std::string("sweep"));
  params.AddParameter("ray_tracer", std::string("cell_walk"));
  params.AddParameter(ParameterBlock(
    "near_source",
    std::vector<std::shared_ptr<LogicalVolume>>{RPPLogicalVolume::Create(near_source)}));
  auto problem = UncollidedProblem::Create(params);
  ASSERT_EQ(problem->GetName(), problem_name);

  const auto num_local_dofs = problem->GetPhiNewLocal().Size();
  const auto phi_new = MakeVector(num_local_dofs, 1.0, 0.125, 11);
  const auto phi_old = MakeVector(num_local_dofs, 4.0, -0.25, 5);
  const auto ext_src = MakeVector(num_local_dofs, -1.0, -0.5, 3);
  problem->SetPhiNewFrom(phi_new);
  problem->SetPhiOldFrom(phi_old);
  problem->SetExtSrcMomentsFrom(ext_src);

  const auto phi = MakeVector(num_local_dofs, 0.5, 0.0625, 7);
  EXPECT_THROW(
    {
      try
      {
        problem->MakeSourceMomentsFromPhi(phi);
      }
      catch (const std::logic_error& error)
      {
        const std::string message = error.what();
        EXPECT_TRUE(typeid(error) == typeid(std::logic_error)) << typeid(error).name();
        EXPECT_NE(message.find(problem_name), std::string::npos) << message;
        EXPECT_NE(message.find("MakeSourceMomentsFromPhi"), std::string::npos) << message;
        throw;
      }
    },
    std::logic_error);
  EXPECT_EQ(ToVector(problem->GetPhiNewLocal()), phi_new);
  EXPECT_EQ(ToVector(problem->GetPhiOldLocal()), phi_old);
  EXPECT_EQ(problem->GetExtSrcMomentsLocal(), ext_src);
}

// ReverseMomentDirections multiplies each moment of degree ell by (-1)^ell, so it negates the P1
// moments, keeps the P0 moments, and is its own inverse.
TEST(MakeSourceMomentsFromPhiTest, ReverseMomentDirectionsNegatesOddMoments)
{
  auto problem = MakeProblem();
  const auto& sdm = problem->GetSpatialDiscretization();
  const auto& transport_views = problem->GetCellTransportViews();
  const auto& moment_map = problem->GetGroupset(0).quadrature->GetMomentToHarmonicsIndexMap();
  const auto phi = MakeVector(problem->GetPhiNewLocal().Size(), 1.0, 0.125, 11);

  auto reversed = phi;
  problem->ReverseMomentDirections(reversed);
  for (const auto& cell : problem->GetGrid()->GetLocalCells())
    for (unsigned int i = 0; i < sdm.GetCellNumNodes(*cell); ++i)
      for (unsigned int m = 0; m < problem->GetNumMoments(); ++m)
        for (unsigned int g = 0; g < 2; ++g)
        {
          const auto dof = transport_views[cell->local_id].MapDOF(i, m, g);
          EXPECT_EQ(reversed[dof], moment_map[m].ell % 2 == 0 ? phi[dof] : -phi[dof]);
        }

  problem->ReverseMomentDirections(reversed);
  EXPECT_EQ(reversed, phi);

  std::vector<double> wrong_size(phi.size() + 1, 1.0);
  EXPECT_THROW(problem->ReverseMomentDirections(wrong_size), std::logic_error);
}

// Source moments are applied in the solver orientation. After an adjoint solution is reoriented to
// the physical orientation, the form without an argument maps it back first, so it gives bit for
// bit the source moments of the solver-oriented flux, not those of the stored physical one.
TEST(MakeSourceMomentsFromPhiTest, NoArgumentFormUsesSolverOrientedAdjointFlux)
{
  auto problem = MakeProblem();
  problem->SetAdjoint(true);
  const auto solver_phi = MakeVector(problem->GetPhiNewLocal().Size(), 1.0, 0.125, 11);
  problem->SetPhiNewFrom(solver_phi);
  problem->ReorientAdjointSolution();
  ASSERT_TRUE(problem->IsAdjointSolutionReoriented());
  const auto physical_phi = ToVector(problem->GetPhiNewLocal());
  ASSERT_NE(physical_phi, solver_phi);

  const auto source_moments = problem->MakeSourceMomentsFromPhi();
  EXPECT_EQ(source_moments, problem->MakeSourceMomentsFromPhi(solver_phi));
  EXPECT_NE(source_moments, problem->MakeSourceMomentsFromPhi(physical_phi));
  EXPECT_EQ(ToVector(problem->GetPhiNewLocal()), physical_phi);
}
