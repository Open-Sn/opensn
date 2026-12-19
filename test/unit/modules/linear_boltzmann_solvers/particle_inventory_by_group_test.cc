// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_curvilinear_problem/discrete_ordinates_curvilinear_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/curvilinear_product_quadrature.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/mesh_generator/orthogonal_mesh_generator.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include "framework/utils/collective_error.h"
#include <gtest/gtest.h>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <system_error>
#include <unistd.h>
#include <utility>
#include <vector>

using namespace opensn;

// The particle inventory of each group, the integral of phi_g / v_g, which a BDF2 step uses to move
// each particle species' table to the state N^n. A flux that is constant in each group has the
// inventory INV_VELOCITY_g phi_g V, with V the volume of the domain in its coordinate system, and
// the inventories sum to ComputeParticleInventory.

namespace
{

constexpr unsigned int kNumGroups = 3;
constexpr unsigned int kNumCells = 8;
constexpr double kLength = 2.0;
const std::vector<double> kInverseVelocity = {0.25, 1.0, 2.0};
/// The constant flux of each group: distinct, so a swap or a sum of groups changes every value.
const std::vector<double> kFlux = {1.0, 3.0, 0.5};

/// The cross sections of the three groups, loaded from a file that each rank writes and removes.
/// Collective: a failure on any rank, such as a file that cannot be written, is raised on every
/// rank, so that no rank goes on alone into the collective construction of the problem.
std::shared_ptr<MultiGroupXS>
MakeXS()
{
  std::shared_ptr<MultiGroupXS> xs;
  RunWithCollectiveErrors(
    [&]
    {
      const auto path = (std::filesystem::temp_directory_path() /
                         ("opensn_inventory_by_group_" + std::to_string(getpid()) + "_r" +
                          std::to_string(mpi_comm.rank()) + ".xs"))
                          .string();
      try
      {
        {
          std::ofstream out(path);
          out << "NUM_GROUPS 3\nNUM_MOMENTS 1\n"
                 "PARTICLE_TYPES_BEGIN\n0 neutron\n1 neutron\n2 photon\nPARTICLE_TYPES_END\n"
                 "SIGMA_T_BEGIN\n0 1.0\n1 0.8\n2 0.1\nSIGMA_T_END\n"
                 "INV_VELOCITY_BEGIN\n0 0.25\n1 1.0\n2 2.0\nINV_VELOCITY_END\n"
                 "TRANSFER_MOMENTS_BEGIN\n"
                 "M_GFROM_GTO_VAL 0 0 1 0.4\n"
                 "M_GFROM_GTO_VAL 0 0 2 0.1\n"
                 "TRANSFER_MOMENTS_END\n";
          out.close();
          if (out.fail())
            throw std::runtime_error("failed to write \"" + path + "\"");
        }
        xs = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path));
        std::filesystem::remove(path);
      }
      catch (...)
      {
        std::error_code ignored;
        std::filesystem::remove(path, ignored);
        throw;
      }
    });
  return xs;
}

/// A line [0, kLength] of kNumCells cells in the coordinate system `coord_sys`: a slab or a
/// sphere, each with its own problem type and quadrature.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(const std::string& coord_sys)
{
  std::vector<double> nodes(kNumCells + 1);
  for (unsigned int i = 0; i <= kNumCells; ++i)
    nodes[i] = kLength * static_cast<double>(i) / kNumCells;
  ParameterBlock node_sets("node_sets");
  node_sets.AddParameter(ParameterBlock("1", nodes));
  node_sets.ChangeToArray();
  ParameterBlock mesh_block("");
  mesh_block.AddParameter(node_sets);
  mesh_block.AddParameter("coord_sys", coord_sys);
  auto mesh_params = OrthogonalMeshGenerator::GetInputParameters();
  mesh_params.AssignParameters(mesh_block);
  auto grid = OrthogonalMeshGenerator(mesh_params).Execute();
  grid->SetUniformBlockID(0);

  const bool spherical = coord_sys == "spherical";
  std::shared_ptr<AngularQuadrature> quadrature;
  if (spherical)
    quadrature = std::make_shared<GLProductQuadrature1DSpherical>(4, 0);
  else
    quadrature = std::make_shared<GLProductQuadrature1DSlab>(4, 0);
  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 2}));
  groupset.AddParameter("angular_quadrature", quadrature);
  ParameterBlock groupsets("groupsets");
  groupsets.AddParameter(groupset);
  groupsets.ChangeToArray();

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter("xs", MakeXS());
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(xs_entry);
  xs_map.ChangeToArray();

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", static_cast<int>(kNumGroups));
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  if (spherical)
    return DiscreteOrdinatesCurvilinearProblem::Create(params);
  return DiscreteOrdinatesProblem::Create(params);
}

/// The flux kFlux[g] at every node of every local cell.
std::vector<double>
ConstantFlux(const DiscreteOrdinatesProblem& problem)
{
  std::vector<double> phi(problem.GetPhiNewLocal().Size(), 0.0);
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
  {
    const auto& transport_view = problem.GetCellTransportViews()[cell->local_id];
    for (int i = 0; i < transport_view.GetNumNodes(); ++i)
      for (unsigned int g = 0; g < kNumGroups; ++g)
        phi[transport_view.MapDOF(i, 0, g)] = kFlux[g];
  }
  return phi;
}

/// Checks the inventories of the constant flux against INV_VELOCITY_g phi_g `volume` on every
/// rank, and their sum against ComputeParticleInventory. With more than one rank, each rank must
/// hold only part of the cells, so the inventories need the sum over the ranks. Collective.
void
CheckInventories(const DiscreteOrdinatesProblem& problem, const double volume)
{
  const auto local_cells = static_cast<int>(problem.GetGrid()->GetLocalCellCount());
  int global_cells = 0;
  mpi_comm.all_reduce(local_cells, global_cells, mpi::op::sum<int>());
  ASSERT_EQ(global_cells, static_cast<int>(kNumCells));
  if (mpi_comm.size() > 1)
  {
    EXPECT_LT(local_cells, global_cells) << "rank " << mpi_comm.rank() << " holds every cell";
  }

  const auto phi = ConstantFlux(problem);
  const auto inventory = ComputeParticleInventoryByGroup(problem, phi);
  // ComputeParticleInventory below is collective, so every rank must stop here or none.
  int sized = inventory.size() == kNumGroups ? 1 : 0;
  mpi_comm.all_reduce(sized, mpi::op::min<int>());
  ASSERT_EQ(sized, 1) << "rank " << mpi_comm.rank() << ": " << inventory.size() << " groups";
  double sum = 0.0;
  for (unsigned int g = 0; g < kNumGroups; ++g)
  {
    const double expected = kInverseVelocity[g] * kFlux[g] * volume;
    EXPECT_NEAR(inventory[g], expected, 1.0e-13 * expected)
      << "group " << g << ", rank " << mpi_comm.rank();
    sum += inventory[g];
  }
  const double total = ComputeParticleInventory(problem, phi);
  EXPECT_NEAR(sum, total, 1.0e-14 * total) << "rank " << mpi_comm.rank();
}

} // namespace

TEST(ParticleInventoryByGroupTest, ConstantFluxInASlab)
{
  // Per unit area, the slab's volume is its length.
  const auto problem = MakeProblem("cartesian");
  CheckInventories(*problem, kLength);
}

TEST(ParticleInventoryByGroupTest, ConstantFluxInASphere)
{
  // The sphere's volume 4 pi R^3 / 3 includes the integral measure 4 pi of the coordinate system.
  const auto problem = MakeProblem("spherical");
  CheckInventories(*problem, 4.0 * M_PI * kLength * kLength * kLength / 3.0);
}

TEST(ParticleInventoryByGroupTest, RefusesAFluxOfTheWrongSize)
{
  const auto problem = MakeProblem("cartesian");
  const std::vector<double> phi(problem->GetPhiNewLocal().Size() + 1, 1.0);
  EXPECT_THROW(ComputeParticleInventoryByGroup(*problem, phi), std::logic_error);
}
