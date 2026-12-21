// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/io/lbs_problem_io.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/mesh/mesh/cell.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include "framework/utils/hdf_utils.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

// The fixture is that of legacy_restart_test.cc on a finer mesh: 2D, P1, three groups in two
// unequal groupsets, (0) and (1, 2), so the solver stores flux moments by groupset rather than in
// the [node][moment][group] order of the files. With 128 x 128 cells, the flux moments and the
// angular flux of the larger groupset of every rank hold more than one default block at 1, 2, and
// 4 ranks, so the streams cross block boundaries.
constexpr unsigned int kGroups = 3;
constexpr unsigned int kCellsPerSide = 128;

std::shared_ptr<MultiGroupXS>
MakeThreeGroupXS()
{
  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path =
    std::filesystem::temp_directory_path() /
    ("opensn_flux_file_io_r" + std::to_string(mpi_comm.rank()) + "_" + std::to_string(now) + ".xs");
  {
    std::ofstream out(path);
    out << "NUM_GROUPS 3\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n0 1.0\n1 2.0\n2 3.0\nSIGMA_T_END\n";
  }
  auto xs = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path.string()));
  std::filesystem::remove(path);
  return xs;
}

std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(const std::string& write_restart_stem = "")
{
  auto grid = BuildSquareMesh(1.0, kCellsPerSide, 0.0);
  grid->SetUniformBlockID(0);

  const auto quadrature =
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLCProductQuadrature2DXY>(2, 8, 1));
  ParameterBlock groupsets("groupsets");
  const std::vector<std::vector<int>> ranges = {{0, 0}, {1, 2}};
  for (std::size_t gs = 0; gs < ranges.size(); ++gs)
  {
    ParameterBlock groupset(std::to_string(gs));
    groupset.AddParameter(ParameterBlock("groups_from_to", ranges[gs]));
    groupset.AddParameter("angular_quadrature", quadrature);
    groupsets.AddParameter(groupset);
  }
  groupsets.ChangeToArray();

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter("xs", MakeThreeGroupXS());
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(xs_entry);
  xs_map.ChangeToArray();

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", static_cast<int>(kGroups));
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  if (not write_restart_stem.empty())
  {
    ParameterBlock options("options");
    options.AddParameter("write_restart_path", write_restart_stem);
    params.AddParameter(options);
  }
  return DiscreteOrdinatesProblem::Create(params);
}

/// A file stem in the temporary directory, the same on every rank.
std::string
MakeStem(const std::string& name)
{
  std::int64_t stamp = std::chrono::steady_clock::now().time_since_epoch().count();
  mpi_comm.broadcast(stamp, 0);
  return (std::filesystem::temp_directory_path() /
          ("opensn_flux_file_io_" + name + "_" + std::to_string(stamp) + "_"))
    .string();
}

/// Removes this rank's file when the test ends, after every rank is done with every file.
class RankFile
{
public:
  explicit RankFile(std::string name) : name_(std::move(name)) {}
  RankFile(const RankFile&) = delete;
  RankFile& operator=(const RankFile&) = delete;
  RankFile(RankFile&&) = delete;
  RankFile& operator=(RankFile&&) = delete;
  ~RankFile()
  {
    mpi_comm.barrier();
    std::error_code error;
    std::filesystem::remove(name_, error);
  }

  const std::string& Name() const { return name_; }

private:
  std::string name_;
};

/**
 * The value stored for node `node` of the cell with global ID `cell`, moment or direction
 * `component`, and global group `group`. The values are distinct and exact in double precision.
 */
double
FileValue(std::uint64_t cell, std::size_t node, std::size_t component, unsigned int group)
{
  return 1024.0 * static_cast<double>(cell) + 128.0 * static_cast<double>(node) +
         4.0 * static_cast<double>(component) + static_cast<double>(group) + 0.5;
}

/// Flux moments in the problem's layout, with FileValue at each (cell, node, moment, group).
std::vector<double>
MakeFluxMoments(const DiscreteOrdinatesProblem& problem, double offset = 0.0)
{
  const auto& discretization = problem.GetSpatialDiscretization();
  const auto& transport_views = problem.GetCellTransportViews();
  std::vector<double> phi(problem.GetFluxMomentLayout().GetNumLocalDOFs(), -1.0);
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
    for (std::size_t i = 0; i < discretization.GetCellNumNodes(*cell); ++i)
      for (unsigned int m = 0; m < problem.GetNumMoments(); ++m)
        for (unsigned int g = 0; g < kGroups; ++g)
          phi[transport_views[cell->local_id].MapDOF(i, m, g)] =
            offset + FileValue(cell->global_id, i, m, g);
  return phi;
}

/// Angular fluxes of each groupset in nodal order, with FileValue at each (cell, node, direction,
/// group).
std::vector<std::vector<double>>
MakeAngularFluxes(const DiscreteOrdinatesProblem& problem)
{
  const auto& discretization = problem.GetSpatialDiscretization();
  std::vector<std::vector<double>> psi;
  for (const auto& groupset : problem.GetGroupsets())
  {
    auto& values = psi.emplace_back(discretization.GetNumLocalDOFs(groupset.psi_uk_man_), -1.0);
    for (const auto& cell : problem.GetGrid()->GetLocalCells())
      for (std::size_t i = 0; i < discretization.GetCellNumNodes(*cell); ++i)
        for (std::size_t n = 0; n < groupset.quadrature->GetNumAngles(); ++n)
          for (unsigned int g = 0; g < groupset.GetNumGroups(); ++g)
            values[discretization.MapDOFLocal(*cell, i, groupset.psi_uk_man_, n, g)] =
              FileValue(cell->global_id, i, n, groupset.first_group + g);
  }
  return psi;
}

/**
 * The values of this rank's file in the documented order, [cell][node][component][group], built
 * from the mesh alone: the local cells in local order and each cell's nodes in cell node order.
 */
std::vector<double>
ExpectedFileValues(const DiscreteOrdinatesProblem& problem,
                   std::size_t num_components,
                   unsigned int first_group,
                   unsigned int num_groups,
                   double offset = 0.0)
{
  const auto& discretization = problem.GetSpatialDiscretization();
  std::vector<double> values;
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
    for (std::size_t i = 0; i < discretization.GetCellNumNodes(*cell); ++i)
      for (std::size_t c = 0; c < num_components; ++c)
        for (unsigned int g = 0; g < num_groups; ++g)
          values.push_back(offset + FileValue(cell->global_id, i, c, first_group + g));
  return values;
}

/// Expects the mesh group of a file to list the local cells in local order with their nodes.
void
ExpectFileMesh(hid_t file, const DiscreteOrdinatesProblem& problem)
{
  const auto& discretization = problem.GetSpatialDiscretization();
  std::vector<std::uint64_t> cell_ids, num_cell_nodes;
  std::vector<double> nodes_x, nodes_y, nodes_z;
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
  {
    cell_ids.push_back(cell->global_id);
    num_cell_nodes.push_back(discretization.GetCellNumNodes(*cell));
    for (const auto& node : discretization.GetCellNodeLocations(*cell))
    {
      nodes_x.push_back(node.x);
      nodes_y.push_back(node.y);
      nodes_z.push_back(node.z);
    }
  }
  std::vector<std::uint64_t> file_ids, file_counts;
  std::vector<double> file_x, file_y, file_z;
  EXPECT_TRUE(H5ReadDataset1D<std::uint64_t>(file, "mesh/cell_ids", file_ids));
  EXPECT_TRUE(H5ReadDataset1D<std::uint64_t>(file, "mesh/num_cell_nodes", file_counts));
  EXPECT_TRUE(H5ReadDataset1D<double>(file, "mesh/nodes_x", file_x));
  EXPECT_TRUE(H5ReadDataset1D<double>(file, "mesh/nodes_y", file_y));
  EXPECT_TRUE(H5ReadDataset1D<double>(file, "mesh/nodes_z", file_z));
  EXPECT_EQ(file_ids, cell_ids);
  EXPECT_EQ(file_counts, num_cell_nodes);
  EXPECT_EQ(file_x, nodes_x);
  EXPECT_EQ(file_y, nodes_y);
  EXPECT_EQ(file_z, nodes_z);
}

/// The largest value over the ranks.
std::size_t
GlobalMax(std::size_t value)
{
  auto local = static_cast<std::uint64_t>(value);
  std::uint64_t global = 0;
  mpi_comm.all_reduce(local, global, mpi::op::max<std::uint64_t>());
  return static_cast<std::size_t>(global);
}

/// Expects the largest rank's flux moments and angular fluxes to span more than one block.
void
ExpectSeveralBlocks(const DiscreteOrdinatesProblem& problem)
{
  const auto block = H5Dataset1DStream<double>::DEFAULT_BLOCK_SIZE;
  EXPECT_GT(GlobalMax(problem.GetFluxMomentLayout().GetNumLocalDOFs()), block);
  std::size_t largest_groupset = 0;
  for (const auto& groupset : problem.GetGroupsets())
    largest_groupset = std::max(
      largest_groupset, problem.GetSpatialDiscretization().GetNumLocalDOFs(groupset.psi_uk_man_));
  EXPECT_GT(GlobalMax(largest_groupset), block);
}

/// A defect written into rank zero's file by WriteFileWithOldCalls.
enum class Defect
{
  NONE,
  VALUES_SHORT,
  VALUES_LONG,
  NAN_IN_LAST_BLOCK,
  DUPLICATE_CELL,
  NON_LOCAL_CELL,
  MOVED_NODE,
  WRONG_NODE_COUNT,
  SHORT_COORDINATES
};

/// The datasets of one file, built in memory and written with H5WriteDataset1D.
struct FileData
{
  std::vector<std::uint64_t> cell_ids, num_cell_nodes;
  std::vector<double> nodes_x, nodes_y, nodes_z;
  /// One vector of values per values dataset: one for flux moments, one per groupset for angular
  /// fluxes.
  std::vector<std::vector<double>> values;
};

/**
 * The mesh of this rank and, for each local cell node, `num_components` x `num_groups` values
 * taken from `value(cell, node, component, group)`. With `reverse_nodes`, each cell lists its
 * nodes, with their coordinates and values, in reverse order.
 */
template <typename ValueFunction>
void
AppendCells(FileData& data,
            std::vector<double>& values,
            const DiscreteOrdinatesProblem& problem,
            bool reverse_nodes,
            std::size_t num_components,
            unsigned int num_groups,
            const ValueFunction& value,
            bool with_mesh)
{
  const auto& discretization = problem.GetSpatialDiscretization();
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
  {
    const auto& nodes = discretization.GetCellNodeLocations(*cell);
    if (with_mesh)
    {
      data.cell_ids.push_back(cell->global_id);
      data.num_cell_nodes.push_back(nodes.size());
    }
    for (std::size_t k = 0; k < nodes.size(); ++k)
    {
      const auto i = reverse_nodes ? nodes.size() - 1 - k : k;
      if (with_mesh)
      {
        data.nodes_x.push_back(nodes[i].x);
        data.nodes_y.push_back(nodes[i].y);
        data.nodes_z.push_back(nodes[i].z);
      }
      for (std::size_t c = 0; c < num_components; ++c)
        for (unsigned int g = 0; g < num_groups; ++g)
          values.push_back(value(*cell, i, c, g));
    }
  }
}

/// Applies `defect` to the datasets. The values defects apply to the last values dataset.
void
ApplyDefect(FileData& data, Defect defect, std::uint64_t num_global_cells)
{
  auto& values = data.values.back();
  switch (defect)
  {
    case Defect::NONE:
      break;
    case Defect::VALUES_SHORT:
      values.pop_back();
      break;
    case Defect::VALUES_LONG:
      values.push_back(1.0);
      break;
    case Defect::NAN_IN_LAST_BLOCK:
      values.back() = std::numeric_limits<double>::quiet_NaN();
      break;
    case Defect::DUPLICATE_CELL:
      data.cell_ids[1] = data.cell_ids[0];
      break;
    case Defect::NON_LOCAL_CELL:
      data.cell_ids[0] = num_global_cells;
      break;
    case Defect::MOVED_NODE:
      data.nodes_x[0] += 1.0e-6;
      break;
    case Defect::WRONG_NODE_COUNT:
      data.num_cell_nodes[0] += 1;
      break;
    case Defect::SHORT_COORDINATES:
      data.nodes_x.pop_back();
      break;
  }
}

/// Writes the mesh group and its attributes as the writers did before they streamed.
void
WriteMeshWithOldCalls(hid_t file, const FileData& data, std::size_t num_local_nodes)
{
  ASSERT_TRUE(H5CreateGroup(file, "mesh"));
  ASSERT_TRUE(H5CreateAttribute(file, "mesh/num_local_cells", data.cell_ids.size()));
  ASSERT_TRUE(H5CreateAttribute(file, "mesh/num_local_nodes", num_local_nodes));
  ASSERT_TRUE(H5WriteDataset1D(file, "mesh/cell_ids", data.cell_ids));
  ASSERT_TRUE(H5WriteDataset1D(file, "mesh/num_cell_nodes", data.num_cell_nodes));
  ASSERT_TRUE(H5WriteDataset1D(file, "mesh/nodes_x", data.nodes_x));
  ASSERT_TRUE(H5WriteDataset1D(file, "mesh/nodes_y", data.nodes_y));
  ASSERT_TRUE(H5WriteDataset1D(file, "mesh/nodes_z", data.nodes_z));
}

/// Writes this rank's flux-moment file of `phi` with whole-dataset calls, with a forward role.
void
WriteFluxFileWithOldCalls(const std::string& file_name,
                          const DiscreteOrdinatesProblem& problem,
                          const std::vector<double>& phi,
                          bool reverse_nodes,
                          Defect defect)
{
  const auto& transport_views = problem.GetCellTransportViews();
  const auto num_moments = problem.GetNumMoments();
  FileData data;
  AppendCells(
    data,
    data.values.emplace_back(),
    problem,
    reverse_nodes,
    num_moments,
    kGroups,
    [&](const Cell& cell, std::size_t i, std::size_t m, unsigned int g)
    { return phi[transport_views[cell.local_id].MapDOF(i, m, g)]; },
    true);
  ApplyDefect(data, defect, problem.GetGrid()->GetGlobalNumberOfCells());

  const H5FileHandle file(H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  ASSERT_GE(file.Id(), 0);
  ASSERT_TRUE(H5CreateAttribute(file.Id(), "num_moments", num_moments));
  ASSERT_TRUE(H5CreateAttribute(file.Id(), "num_groups", kGroups));
  ASSERT_TRUE(H5CreateAttribute(
    file.Id(), "solution_role", static_cast<unsigned int>(FluxSolutionRole::FORWARD)));
  ASSERT_TRUE(H5CreateAttribute(file.Id(),
                                "adjoint_orientation",
                                static_cast<unsigned int>(AdjointFluxOrientation::UNSPECIFIED)));
  WriteMeshWithOldCalls(file.Id(), data, problem.GetSpatialDiscretization().GetNumLocalNodes());
  ASSERT_TRUE(H5WriteDataset1D(file.Id(), "values", data.values.back()));
}

/// Writes this rank's angular-flux file of `psi` with whole-dataset calls, with a forward role.
void
WriteAngularFileWithOldCalls(const std::string& file_name,
                             const DiscreteOrdinatesProblem& problem,
                             const std::vector<std::vector<double>>& psi,
                             bool reverse_nodes,
                             Defect defect)
{
  const auto& discretization = problem.GetSpatialDiscretization();
  const auto& groupsets = problem.GetGroupsets();
  FileData data;
  for (const auto& groupset : groupsets)
    AppendCells(
      data,
      data.values.emplace_back(),
      problem,
      reverse_nodes,
      groupset.quadrature->GetNumAngles(),
      groupset.GetNumGroups(),
      [&](const Cell& cell, std::size_t i, std::size_t n, unsigned int g)
      { return psi[groupset.id][discretization.MapDOFLocal(cell, i, groupset.psi_uk_man_, n, g)]; },
      groupset.id == 0);
  ApplyDefect(data, defect, problem.GetGrid()->GetGlobalNumberOfCells());

  const H5FileHandle file(H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  ASSERT_GE(file.Id(), 0);
  ASSERT_TRUE(H5CreateAttribute(file.Id(), "num_groupsets", groupsets.size()));
  ASSERT_TRUE(H5CreateAttribute(
    file.Id(), "solution_role", static_cast<unsigned int>(FluxSolutionRole::FORWARD)));
  ASSERT_TRUE(H5CreateAttribute(file.Id(),
                                "adjoint_orientation",
                                static_cast<unsigned int>(AdjointFluxOrientation::UNSPECIFIED)));
  WriteMeshWithOldCalls(file.Id(), data, discretization.GetNumLocalNodes());
  for (const auto& groupset : groupsets)
  {
    const auto group_name = "groupset_" + std::to_string(groupset.id);
    const auto& quadrature = groupset.quadrature;
    ASSERT_TRUE(H5CreateGroup(file.Id(), group_name));
    ASSERT_TRUE(
      H5CreateAttribute(file.Id(), group_name + "/num_directions", quadrature->GetNumAngles()));
    ASSERT_TRUE(H5CreateAttribute(file.Id(), group_name + "/num_groups", groupset.GetNumGroups()));
    std::vector<double> omegas;
    for (const auto& omega : quadrature->GetOmegas())
      omegas.insert(omegas.end(), {omega.x, omega.y, omega.z});
    ASSERT_TRUE(H5WriteDataset1D(file.Id(), group_name + "/omegas", omegas));
    ASSERT_TRUE(H5WriteDataset1D(file.Id(), group_name + "/weights", quadrature->GetWeights()));
    ASSERT_TRUE(H5WriteDataset1D(file.Id(), group_name + "/values", data.values[groupset.id]));
  }
}

/// A file defect, the substring of the error that names it, and the test name.
struct Rejection
{
  Defect defect;
  const char* reason;
  const char* name;
};

const std::vector<Rejection> mesh_and_value_rejections = {
  {Defect::VALUES_SHORT, "do not match the nodes", "values too short"},
  {Defect::VALUES_LONG, "do not match the nodes", "values too long"},
  {Defect::NAN_IN_LAST_BLOCK, "non-finite", "NaN in the last block"},
  {Defect::DUPLICATE_CELL, "more than once", "duplicate cell"},
  {Defect::NON_LOCAL_CELL, "not a local cell", "non-local cell"},
  {Defect::MOVED_NODE, "Incompatible node locations", "node moved beyond tolerance"},
  {Defect::WRONG_NODE_COUNT, "Incompatible number of cell nodes", "wrong node count"},
  {Defect::SHORT_COORDINATES, "node coordinates", "short coordinate dataset"}};

/// Expects `read` to throw std::runtime_error naming `reason` on every rank.
template <typename Read>
void
ExpectRejectedOnEveryRank(const Read& read, const std::string& reason)
{
  try
  {
    read();
    ADD_FAILURE() << "The file was not rejected; expected: " << reason;
  }
  catch (const std::runtime_error& error)
  {
    // The error of rank 0, whose file is bad, is raised on every rank.
    const std::string message = error.what();
    EXPECT_TRUE(message.starts_with("Rank 0: ")) << message;
    EXPECT_NE(message.find(reason), std::string::npos) << message;
  }
}

/// This rank's defect: `defect` on rank 0, none elsewhere.
Defect
OnRankZero(Defect defect)
{
  return mpi_comm.rank() == 0 ? defect : Defect::NONE;
}

} // namespace

/// The flux-moment file holds the local cells in local order, each cell's node coordinates in node
/// order, and the values in [cell][node][moment][group] order, checked against values made from
/// (cell, node, moment, group) without the reader. The file reads back exactly into a destination
/// vector and into the problem.
TEST(FluxFileIOTest, FluxMomentsFileOrderAndRoundTrip)
{
  auto problem = MakeProblem();
  ExpectSeveralBlocks(*problem);
  const auto stem = MakeStem("flux_order");
  const RankFile file_name(stem + std::to_string(mpi_comm.rank()) + ".h5");

  auto phi = MakeFluxMoments(*problem);
  LBSSolverIO::WriteFluxMoments(*problem, stem, phi, FluxSolutionRole::FORWARD);
  {
    const H5FileHandle file(H5Fopen(file_name.Name().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
    ASSERT_GE(file.Id(), 0);
    ExpectFileMesh(file.Id(), *problem);
    std::vector<double> values;
    EXPECT_TRUE(H5ReadDataset1D<double>(file.Id(), "values", values));
    EXPECT_EQ(values, ExpectedFileValues(*problem, problem->GetNumMoments(), 0, kGroups));
  }

  std::vector<double> destination;
  LBSSolverIO::ReadFluxMoments(*problem, stem, false, destination);
  EXPECT_EQ(destination, phi);
  LBSSolverIO::ReadFluxMoments(*problem, stem, false);
  const auto phi_old = std::as_const(*problem).GetPhiOldLocal().Data();
  EXPECT_TRUE(std::equal(phi_old.begin(), phi_old.end(), phi.begin(), phi.end()));
}

/// A flux-moment file written with whole-dataset calls, as before the writers streamed, reads as
/// the streamed file does, into a destination vector and into the problem, also with the nodes of
/// every cell listed in reverse order.
TEST(FluxFileIOTest, FluxMomentsOldFileAndNodeRemapping)
{
  auto problem = MakeProblem();
  const auto phi = MakeFluxMoments(*problem);
  for (const bool reverse_nodes : {false, true})
  {
    SCOPED_TRACE(reverse_nodes ? "reversed nodes" : "nodes in order");
    const auto stem = MakeStem("flux_old_calls");
    const RankFile file_name(stem + std::to_string(mpi_comm.rank()) + ".h5");
    WriteFluxFileWithOldCalls(file_name.Name(), *problem, phi, reverse_nodes, Defect::NONE);
    std::vector<double> destination;
    LBSSolverIO::ReadFluxMoments(*problem, stem, false, destination);
    EXPECT_EQ(destination, phi);
    problem->GetPhiOldLocal().Fill(-1.0);
    LBSSolverIO::ReadFluxMoments(*problem, stem, false);
    const auto phi_old = std::as_const(*problem).GetPhiOldLocal().Data();
    EXPECT_TRUE(std::equal(phi_old.begin(), phi_old.end(), phi.begin(), phi.end()));
  }
}

/// A flux-moment file with a defect in rank 0's file is rejected on every rank, and neither the
/// destination vector nor the problem's flux moments change.
TEST(FluxFileIOTest, FluxMomentsRejections)
{
  auto problem = MakeProblem();
  const auto phi = MakeFluxMoments(*problem);
  const auto previous = MakeFluxMoments(*problem, 0.125);
  problem->GetPhiOldLocal().Assign(previous);
  for (const auto& rejection : mesh_and_value_rejections)
  {
    SCOPED_TRACE(rejection.name);
    const auto stem = MakeStem("flux_rejection");
    const RankFile file_name(stem + std::to_string(mpi_comm.rank()) + ".h5");
    WriteFluxFileWithOldCalls(file_name.Name(), *problem, phi, false, OnRankZero(rejection.defect));

    std::vector<double> destination = previous;
    ExpectRejectedOnEveryRank(
      [&] { LBSSolverIO::ReadFluxMoments(*problem, stem, false, destination); }, rejection.reason);
    EXPECT_EQ(destination, previous);
    ExpectRejectedOnEveryRank([&] { LBSSolverIO::ReadFluxMoments(*problem, stem, false); },
                              rejection.reason);
    const auto phi_old = std::as_const(*problem).GetPhiOldLocal().Data();
    EXPECT_TRUE(std::equal(phi_old.begin(), phi_old.end(), previous.begin(), previous.end()));
  }
}

/// The angular-flux file holds each groupset's values in [cell][node][direction][group] order. The
/// file reads back exactly into destination vectors and into the problem's angular flux, also when
/// it was written with whole-dataset calls and with the nodes of every cell in reverse order.
TEST(FluxFileIOTest, AngularFluxesFileOrderAndRoundTrip)
{
  auto problem = MakeProblem();
  ExpectSeveralBlocks(*problem);
  const auto psi = MakeAngularFluxes(*problem);
  {
    const auto stem = MakeStem("angular_order");
    const RankFile file_name(stem + std::to_string(mpi_comm.rank()) + ".h5");
    auto source = psi;
    DiscreteOrdinatesProblemIO::WriteAngularFluxes(
      *problem, stem, source, FluxSolutionRole::FORWARD);
    {
      const H5FileHandle file(H5Fopen(file_name.Name().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
      ASSERT_GE(file.Id(), 0);
      ExpectFileMesh(file.Id(), *problem);
      for (const auto& groupset : problem->GetGroupsets())
      {
        std::vector<double> values;
        EXPECT_TRUE(H5ReadDataset1D<double>(
          file.Id(), "groupset_" + std::to_string(groupset.id) + "/values", values));
        EXPECT_EQ(values,
                  ExpectedFileValues(*problem,
                                     groupset.quadrature->GetNumAngles(),
                                     groupset.first_group,
                                     groupset.GetNumGroups()));
      }
    }

    std::vector<std::vector<double>> destination;
    DiscreteOrdinatesProblemIO::ReadAngularFluxes(*problem, stem, destination);
    EXPECT_EQ(destination, psi);
    DiscreteOrdinatesProblemIO::ReadAngularFluxes(*problem, stem);
    for (std::size_t gs = 0; gs < psi.size(); ++gs)
      EXPECT_EQ(problem->GetPsiNewLocal().GetNodalVector(gs), psi[gs]);

    // The problem's angular flux, written back, is the same file.
    const auto copy_stem = MakeStem("angular_copy");
    const RankFile copy_name(copy_stem + std::to_string(mpi_comm.rank()) + ".h5");
    DiscreteOrdinatesProblemIO::WriteAngularFluxes(*problem, copy_stem);
    DiscreteOrdinatesProblemIO::ReadAngularFluxes(*problem, copy_stem, destination);
    EXPECT_EQ(destination, psi);
  }

  for (const bool reverse_nodes : {false, true})
  {
    SCOPED_TRACE(reverse_nodes ? "reversed nodes" : "nodes in order");
    const auto stem = MakeStem("angular_old_calls");
    const RankFile file_name(stem + std::to_string(mpi_comm.rank()) + ".h5");
    WriteAngularFileWithOldCalls(file_name.Name(), *problem, psi, reverse_nodes, Defect::NONE);
    std::vector<std::vector<double>> destination;
    DiscreteOrdinatesProblemIO::ReadAngularFluxes(*problem, stem, destination);
    EXPECT_EQ(destination, psi);
    for (std::size_t gs = 0; gs < psi.size(); ++gs)
      problem->GetPsiNewLocal().Zero(gs);
    DiscreteOrdinatesProblemIO::ReadAngularFluxes(*problem, stem);
    for (std::size_t gs = 0; gs < psi.size(); ++gs)
      EXPECT_EQ(problem->GetPsiNewLocal().GetNodalVector(gs), psi[gs]);
  }
}

/// An angular-flux file with a defect in rank 0's file, in the mesh or in the values of the last
/// groupset, is rejected on every rank, and neither the destination vectors nor the problem's
/// angular flux change. A values defect is found after the first groupset has been read.
TEST(FluxFileIOTest, AngularFluxesRejections)
{
  auto problem = MakeProblem();
  const auto psi = MakeAngularFluxes(*problem);
  const std::vector<std::vector<double>> previous = {{1.0, 2.0}};
  auto previous_psi = psi;
  for (auto& values : previous_psi)
    for (auto& value : values)
      value = 0.5 - value;
  for (std::size_t gs = 0; gs < previous_psi.size(); ++gs)
    problem->GetPsiNewLocal().SetNodalVector(gs, previous_psi[gs]);
  for (const auto& rejection : mesh_and_value_rejections)
  {
    SCOPED_TRACE(rejection.name);
    const auto stem = MakeStem("angular_rejection");
    const RankFile file_name(stem + std::to_string(mpi_comm.rank()) + ".h5");
    WriteAngularFileWithOldCalls(
      file_name.Name(), *problem, psi, false, OnRankZero(rejection.defect));
    auto destination = previous;
    // The values defects are in the last groupset; the angular-flux reader names the groupset.
    const std::string reason =
      rejection.defect == Defect::VALUES_SHORT or rejection.defect == Defect::VALUES_LONG
        ? "do not match the nodes, directions"
        : rejection.reason;
    ExpectRejectedOnEveryRank(
      [&] { DiscreteOrdinatesProblemIO::ReadAngularFluxes(*problem, stem, destination); }, reason);
    EXPECT_EQ(destination, previous);
    ExpectRejectedOnEveryRank(
      [&] { DiscreteOrdinatesProblemIO::ReadAngularFluxes(*problem, stem); }, reason);
    for (std::size_t gs = 0; gs < previous_psi.size(); ++gs)
      EXPECT_EQ(problem->GetPsiNewLocal().GetNodalVector(gs), previous_psi[gs]);
  }
}

namespace
{

/// Replaces the dataset `name` of an open file with `values`.
template <typename T>
void
ReplaceDataset(hid_t file, const std::string& name, const std::vector<T>& values)
{
  ASSERT_GE(H5Ldelete(file, name.c_str(), H5P_DEFAULT), 0);
  ASSERT_TRUE(H5WriteDataset1D<T>(file, name, values));
}

/// Reads the dataset `name` of an open file.
template <typename T>
std::vector<T>
ReadDataset(hid_t file, const std::string& name)
{
  std::vector<T> values;
  EXPECT_TRUE(H5ReadDataset1D<T>(file, name, values));
  return values;
}

/// A restart file defect written into rank zero's file.
enum class RestartDefect
{
  VALUE_SIZE,
  PHI_NEW_SIZE,
  DUPLICATE_CELL,
  MISSING_CELL
};

/// Applies `defect` to this rank's restart file.
void
ApplyRestartDefect(const std::string& file_name, RestartDefect defect, std::size_t stride)
{
  const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDWR, H5P_DEFAULT));
  ASSERT_GE(file.Id(), 0);
  switch (defect)
  {
    case RestartDefect::VALUE_SIZE:
    {
      auto phi_old = ReadDataset<double>(file.Id(), "phi_old");
      phi_old.push_back(0.0);
      ReplaceDataset(file.Id(), "phi_old", phi_old);
      break;
    }
    case RestartDefect::PHI_NEW_SIZE:
    {
      auto phi_new = ReadDataset<double>(file.Id(), "phi_new");
      phi_new.pop_back();
      ReplaceDataset(file.Id(), "phi_new", phi_new);
      break;
    }
    case RestartDefect::DUPLICATE_CELL:
    {
      auto cell_ids = ReadDataset<std::uint64_t>(file.Id(), "mesh/cell_ids");
      cell_ids[1] = cell_ids[0];
      ReplaceDataset(file.Id(), "mesh/cell_ids", cell_ids);
      break;
    }
    case RestartDefect::MISSING_CELL:
    {
      // Drop the last cell, its nodes, and its values.
      auto cell_ids = ReadDataset<std::uint64_t>(file.Id(), "mesh/cell_ids");
      auto counts = ReadDataset<std::uint64_t>(file.Id(), "mesh/num_cell_nodes");
      const auto num_nodes = counts.back();
      cell_ids.pop_back();
      counts.pop_back();
      ReplaceDataset(file.Id(), "mesh/cell_ids", cell_ids);
      ReplaceDataset(file.Id(), "mesh/num_cell_nodes", counts);
      for (const auto* name : {"mesh/nodes_x", "mesh/nodes_y", "mesh/nodes_z"})
      {
        auto values = ReadDataset<double>(file.Id(), name);
        values.resize(values.size() - num_nodes);
        ReplaceDataset(file.Id(), name, values);
      }
      for (const auto* name : {"phi_old", "phi_new"})
      {
        auto values = ReadDataset<double>(file.Id(), name);
        values.resize(values.size() - num_nodes * stride);
        ReplaceDataset(file.Id(), name, values);
      }
      break;
    }
  }
}

} // namespace

/// The restart file holds phi_old and phi_new in [cell][node][moment][group] order, and a problem
/// of the same partition reads both back exactly.
TEST(FluxFileIOTest, RestartFileOrderAndRoundTrip)
{
  const auto stem = MakeStem("restart_order");
  const RankFile file_name(stem + std::to_string(mpi_comm.rank()) + ".restart.h5");
  auto writer = MakeProblem(stem);
  ExpectSeveralBlocks(*writer);
  const auto phi_old = MakeFluxMoments(*writer);
  const auto phi_new = MakeFluxMoments(*writer, -2.0e8);
  writer->GetPhiOldLocal().Assign(phi_old);
  writer->GetPhiNewLocal().Assign(phi_new);
  ASSERT_TRUE(writer->WriteRestartData());
  {
    const H5FileHandle file(H5Fopen(file_name.Name().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
    ASSERT_GE(file.Id(), 0);
    ExpectFileMesh(file.Id(), *writer);
    const auto num_moments = writer->GetNumMoments();
    EXPECT_EQ(ReadDataset<double>(file.Id(), "phi_old"),
              ExpectedFileValues(*writer, num_moments, 0, kGroups));
    EXPECT_EQ(ReadDataset<double>(file.Id(), "phi_new"),
              ExpectedFileValues(*writer, num_moments, 0, kGroups, -2.0e8));
  }
  // Every rank reads the header from the file of rank 0.
  mpi_comm.barrier();

  auto reader = MakeProblem();
  EXPECT_TRUE(reader->ReadRestartData({}, file_name.Name()));
  const auto read_old = std::as_const(*reader).GetPhiOldLocal().Data();
  const auto read_new = std::as_const(*reader).GetPhiNewLocal().Data();
  EXPECT_TRUE(std::equal(read_old.begin(), read_old.end(), phi_old.begin(), phi_old.end()));
  EXPECT_TRUE(std::equal(read_new.begin(), read_new.end(), phi_new.begin(), phi_new.end()));
}

namespace
{

/**
 * Rewrites this rank's restart file with its cells, and the nodes of each cell, in reverse order,
 * moving the coordinates and the values with them.
 */
void
ReverseRestartFile(const std::string& file_name, std::size_t stride)
{
  const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDWR, H5P_DEFAULT));
  ASSERT_GE(file.Id(), 0);
  const auto cell_ids = ReadDataset<std::uint64_t>(file.Id(), "mesh/cell_ids");
  const auto counts = ReadDataset<std::uint64_t>(file.Id(), "mesh/num_cell_nodes");
  std::vector<std::uint64_t> offsets(counts.size() + 1, 0);
  for (std::size_t c = 0; c < counts.size(); ++c)
    offsets[c + 1] = offsets[c] + counts[c];

  // The file node of each position of the reversed file.
  std::vector<std::uint64_t> node_order;
  for (std::size_t c = counts.size(); c-- > 0;)
    for (std::uint64_t k = counts[c]; k-- > 0;)
      node_order.push_back(offsets[c] + k);

  ReplaceDataset(
    file.Id(), "mesh/cell_ids", std::vector<std::uint64_t>(cell_ids.rbegin(), cell_ids.rend()));
  ReplaceDataset(
    file.Id(), "mesh/num_cell_nodes", std::vector<std::uint64_t>(counts.rbegin(), counts.rend()));
  for (const auto* name : {"mesh/nodes_x", "mesh/nodes_y", "mesh/nodes_z"})
  {
    const auto values = ReadDataset<double>(file.Id(), name);
    std::vector<double> reversed;
    reversed.reserve(node_order.size());
    for (const auto node : node_order)
      reversed.push_back(values[node]);
    ReplaceDataset(file.Id(), name, reversed);
  }
  for (const auto* name : {"phi_old", "phi_new"})
  {
    const auto values = ReadDataset<double>(file.Id(), name);
    std::vector<double> reversed;
    for (const auto node : node_order)
      reversed.insert(reversed.end(),
                      values.begin() + static_cast<std::ptrdiff_t>(node * stride),
                      values.begin() + static_cast<std::ptrdiff_t>((node + 1) * stride));
    ReplaceDataset(file.Id(), name, reversed);
  }
}

} // namespace

/// A restart whose files list the cells and nodes in another order than the reader's partition is
/// read by matching cells and nodes, every rank reading every file and skipping the cells of other
/// ranks, and gives back the values exactly.
TEST(FluxFileIOTest, RestartRemappedRead)
{
  const auto stem = MakeStem("restart_remapped");
  const RankFile file_name(stem + std::to_string(mpi_comm.rank()) + ".restart.h5");
  auto writer = MakeProblem(stem);
  const auto phi_old = MakeFluxMoments(*writer);
  const auto phi_new = MakeFluxMoments(*writer, -2.0e8);
  writer->GetPhiOldLocal().Assign(phi_old);
  writer->GetPhiNewLocal().Assign(phi_new);
  ASSERT_TRUE(writer->WriteRestartData());
  ReverseRestartFile(file_name.Name(), std::size_t{writer->GetNumMoments()} * kGroups);
  mpi_comm.barrier();

  auto reader = MakeProblem();
  EXPECT_TRUE(reader->ReadRestartData({}, file_name.Name()));
  const auto read_old = std::as_const(*reader).GetPhiOldLocal().Data();
  const auto read_new = std::as_const(*reader).GetPhiNewLocal().Data();
  EXPECT_TRUE(std::equal(read_old.begin(), read_old.end(), phi_old.begin(), phi_old.end()));
  EXPECT_TRUE(std::equal(read_new.begin(), read_new.end(), phi_new.begin(), phi_new.end()));
}

/// A restart with a defect in rank 0's file is rejected on every rank, and the problem's flux
/// moments do not change: a phi_old or phi_new dataset of the wrong size, a cell listed twice, and
/// a missing cell. A defect in phi_new is found after phi_old has been checked in full.
TEST(FluxFileIOTest, RestartRejections)
{
  struct RestartRejection
  {
    RestartDefect defect;
    const char* reason;
    const char* name;
  };
  const std::vector<RestartRejection> rejections = {
    {RestartDefect::VALUE_SIZE, "but its cell metadata requires", "phi_old size"},
    {RestartDefect::PHI_NEW_SIZE, "restart dataset `phi_new` has size", "phi_new size"},
    {RestartDefect::DUPLICATE_CELL, "duplicate cell", "duplicate cell"},
    {RestartDefect::MISSING_CELL, "missing global cell", "missing cell"}};
  for (const auto& [defect, reason, name] : rejections)
  {
    SCOPED_TRACE(name);
    const auto stem = MakeStem("restart_rejection");
    const RankFile file_name(stem + std::to_string(mpi_comm.rank()) + ".restart.h5");
    auto problem = MakeProblem(stem);
    problem->GetPhiOldLocal().Assign(MakeFluxMoments(*problem));
    problem->GetPhiNewLocal().Assign(MakeFluxMoments(*problem, 1.0));
    ASSERT_TRUE(problem->WriteRestartData());
    if (mpi_comm.rank() == 0)
      ApplyRestartDefect(file_name.Name(), defect, std::size_t{problem->GetNumMoments()} * kGroups);
    mpi_comm.barrier();

    // Other values than the restart's, which the rejected read must leave in place.
    const auto previous_old = MakeFluxMoments(*problem, 0.125);
    const auto previous_new = MakeFluxMoments(*problem, -3.0);
    problem->GetPhiOldLocal().Assign(previous_old);
    problem->GetPhiNewLocal().Assign(previous_new);

    try
    {
      problem->ReadRestartData({}, file_name.Name());
      ADD_FAILURE() << "The restart was not rejected; expected: " << reason;
    }
    catch (const std::invalid_argument& error)
    {
      const std::string message = error.what();
      EXPECT_TRUE(message.starts_with("Rank 0: ")) << message;
      EXPECT_NE(message.find(reason), std::string::npos) << message;
    }
    const auto phi_old = std::as_const(*problem).GetPhiOldLocal().Data();
    const auto phi_new = std::as_const(*problem).GetPhiNewLocal().Data();
    EXPECT_TRUE(
      std::equal(phi_old.begin(), phi_old.end(), previous_old.begin(), previous_old.end()));
    EXPECT_TRUE(
      std::equal(phi_new.begin(), phi_new.end(), previous_new.begin(), previous_new.end()));
  }
}
