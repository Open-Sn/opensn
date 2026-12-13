// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/compute/discrete_ordinates_compute.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include "framework/utils/hdf_utils.h"
#include <gtest/gtest.h>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <system_error>
#include <unistd.h>
#include <utility>
#include <vector>

using namespace opensn;

// The uncollided source and outflow rates per group: the optional datasets "production by group"
// and "out-flow by group" of an uncollided flux file, which a problem whose groups have particle
// types needs to split the uncollided rates by species. The files are written here with the HDF5
// API, so a file without the datasets stands for a file written before they were recorded.

namespace
{

constexpr unsigned int kNumGroups = 2;

/// The rates of the files below, chosen exactly representable: the scalar attributes and, per
/// group, two rates that differ from each other and from the other dataset's, so a swap of groups
/// or of datasets changes every value.
constexpr double kSourceRate = 1.0;
constexpr double kOutflowRate = 0.5;
const std::vector<double> kSourceByGroup = {0.75, 0.25};
const std::vector<double> kOutflowByGroup = {0.375, 0.125};

std::string
TempFileName(const std::string& stem, const std::string& extension)
{
  return (std::filesystem::temp_directory_path() /
          ("opensn_" + stem + "_" + std::to_string(getpid()) + "_r" +
           std::to_string(mpi_comm.rank()) + extension))
    .string();
}

/// Two groups with the transfer 0 -> 1; with `typed`, group 0 is a neutron group and group 1 a
/// photon group. The total cross sections are the same either way, so one file serves both.
std::shared_ptr<MultiGroupXS>
MakeTwoGroupXS(const bool typed)
{
  const auto path = TempFileName(typed ? "rates_by_group_typed" : "rates_by_group_untyped", ".xs");
  {
    std::ofstream out(path);
    out << "NUM_GROUPS 2\nNUM_MOMENTS 1\n";
    if (typed)
      out << "PARTICLE_TYPES_BEGIN\n0 neutron\n1 photon\nPARTICLE_TYPES_END\n";
    out << "SIGMA_T_BEGIN\n0 1.0\n1 2.0\nSIGMA_T_END\n"
           "TRANSFER_MOMENTS_BEGIN\n"
           "M_GFROM_GTO_VAL 0 0 0 0.5\n"
           "M_GFROM_GTO_VAL 0 0 1 0.25\n"
           "M_GFROM_GTO_VAL 0 1 1 1.0\n"
           "TRANSFER_MOMENTS_END\n";
  }
  auto xs = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path));
  std::filesystem::remove(path);
  return xs;
}

/// A 3D box of 3 x 3 x 3 hexahedra with the cross sections above, P0, vacuum boundaries, and the
/// uncollided flux of `uncollided_file` when it is not empty.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(const bool typed, const std::string& uncollided_file = "")
{
  auto grid = BuildBoxMesh(1.0, 3, 0.0);
  grid->SetUniformBlockID(0);

  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 1}));
  groupset.AddParameter(
    "angular_quadrature",
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLCProductQuadrature3DXYZ>(2, 4, 0)));
  ParameterBlock groupsets("groupsets");
  groupsets.AddParameter(groupset);
  groupsets.ChangeToArray();

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter("xs", MakeTwoGroupXS(typed));
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(xs_entry);
  xs_map.ChangeToArray();

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", static_cast<int>(kNumGroups));
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  if (not uncollided_file.empty())
    params.AddParameter("uncollided_flux", uncollided_file);
  return DiscreteOrdinatesProblem::Create(params);
}

/// The cell datasets of an uncollided flux file of the problem, gathered on every rank in rank
/// order. Collective.
struct FileCells
{
  std::vector<std::uint64_t> ids;
  std::vector<std::uint64_t> node_counts;
  std::vector<double> x, y, z, sigma_t;
  size_t num_nodes = 0;
};

FileCells
GatherCells(const DiscreteOrdinatesProblem& problem)
{
  const auto& grid = problem.GetGrid();
  const auto& discretization = problem.GetSpatialDiscretization();
  const auto& views = problem.GetCellTransportViews();
  std::vector<std::uint64_t> ids, counts;
  std::vector<double> x, y, z, sigma_t;
  for (const auto& cell : grid->GetLocalCells())
  {
    ids.push_back(cell->global_id);
    const auto num_nodes = discretization.GetCellNumNodes(*cell);
    counts.push_back(num_nodes);
    for (size_t i = 0; i < num_nodes; ++i)
    {
      const auto& vertex = grid->GlobalVertex(cell->vertex_ids[i]);
      x.push_back(vertex.x);
      y.push_back(vertex.y);
      z.push_back(vertex.z);
    }
    for (const auto value : views[cell->local_id].GetXS().GetSigmaTotal())
      sigma_t.push_back(value);
  }
  FileCells cells;
  mpi_comm.all_gather(ids, cells.ids);
  mpi_comm.all_gather(counts, cells.node_counts);
  mpi_comm.all_gather(x, cells.x);
  mpi_comm.all_gather(y, cells.y);
  mpi_comm.all_gather(z, cells.z);
  mpi_comm.all_gather(sigma_t, cells.sigma_t);
  cells.num_nodes = cells.x.size();
  return cells;
}

/// The rates by group a file holds; a dataset is left out when its entry is empty.
struct RatesByGroup
{
  std::optional<std::vector<double>> source;
  std::optional<std::vector<double>> outflow;
};

/// Writes, on rank 0, a forward uncollided flux file of the cells with a zero flux (so the
/// first-collision source is zero) and the rates above, with the given rates by group. Returns on
/// every rank whether rank 0 wrote it. Collective.
bool
WriteFile(const std::string& file_name, const FileCells& cells, const RatesByGroup& by_group)
{
  int written = 0;
  if (mpi_comm.rank() == 0)
  {
    const H5FileHandle file(H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
    bool ok = file.Id() >= 0;
    ok = ok and H5WriteDataset1D<std::uint64_t>(file.Id(), "cell ids", cells.ids) and
         H5WriteDataset1D<std::uint64_t>(file.Id(), "cell node counts", cells.node_counts) and
         H5WriteDataset1D<double>(file.Id(), "nodes x", cells.x) and
         H5WriteDataset1D<double>(file.Id(), "nodes y", cells.y) and
         H5WriteDataset1D<double>(file.Id(), "nodes z", cells.z) and
         H5WriteDataset1D<double>(file.Id(), "cell sigma_t", cells.sigma_t) and
         H5WriteDataset1D<double>(
           file.Id(), "0,0", std::vector<double>(cells.num_nodes * kNumGroups, 0.0)) and
         H5CreateAttribute<unsigned int>(file.Id(), "num groups", kNumGroups) and
         H5CreateAttribute<unsigned int>(file.Id(), "max moment order", 0U) and
         H5CreateAttribute<std::uint64_t>(file.Id(), "global cell count", cells.ids.size()) and
         H5CreateAttribute<double>(file.Id(), "production", kSourceRate) and
         H5CreateAttribute<double>(file.Id(), "out-flow", kOutflowRate) and
         H5CreateAttribute<std::uint64_t>(file.Id(), "reflecting boundary count", 0);
    if (ok and by_group.source.has_value())
      ok = H5WriteDataset1D<double>(file.Id(), "production by group", by_group.source.value());
    if (ok and by_group.outflow.has_value())
      ok = H5WriteDataset1D<double>(file.Id(), "out-flow by group", by_group.outflow.value());
    written = ok ? 1 : 0;
  }
  mpi_comm.broadcast(written, 0);
  return written == 1;
}

/// The file name every rank uses: the name rank 0 writes.
std::string
SharedFileName(const std::string& stem)
{
  int pid = getpid();
  mpi_comm.broadcast(pid, 0);
  return (std::filesystem::temp_directory_path() /
          ("opensn_" + stem + "_" + std::to_string(pid) + ".h5"))
    .string();
}

/// Removes a file on rank 0 when it goes out of scope, after all ranks are done with it.
class SharedFileRemover
{
public:
  explicit SharedFileRemover(std::string file_name) : file_name_(std::move(file_name)) {}
  SharedFileRemover(const SharedFileRemover&) = delete;
  SharedFileRemover& operator=(const SharedFileRemover&) = delete;
  SharedFileRemover(SharedFileRemover&&) = delete;
  SharedFileRemover& operator=(SharedFileRemover&&) = delete;
  ~SharedFileRemover()
  {
    mpi_comm.barrier();
    if (mpi_comm.rank() == 0)
    {
      std::error_code error;
      std::filesystem::remove(file_name_, error);
    }
  }

private:
  std::string file_name_;
};

/// The message of the std::invalid_argument that `f` throws, or "" when it throws none.
template <typename F>
std::string
InvalidArgument(const F& f)
{
  try
  {
    f();
  }
  catch (const std::invalid_argument& err)
  {
    return err.what();
  }
  return "";
}

const RatesByGroup kBothRates{kSourceByGroup, kOutflowByGroup};
const RatesByGroup kNoRates{};

} // namespace

/// A file with both datasets gives the rates by group as written, beside the scalar rates.
TEST(UncollidedRatesByGroupTest, ReadsTheRatesByGroup)
{
  const auto problem = MakeProblem(false);
  const auto file_name = SharedFileName("rates_by_group_read");
  const SharedFileRemover remover(file_name);
  ASSERT_TRUE(WriteFile(file_name, GatherCells(*problem), kBothRates));

  const auto data = DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name);
  EXPECT_EQ(data.source_rate, kSourceRate);
  EXPECT_EQ(data.outflow_rate, kOutflowRate);
  EXPECT_EQ(data.source_rate_by_group, kSourceByGroup);
  EXPECT_EQ(data.outflow_rate_by_group, kOutflowByGroup);
}

/// A file written before the rates were recorded per group is read with empty rates by group.
TEST(UncollidedRatesByGroupTest, ReadsAFileWithoutRatesByGroup)
{
  const auto problem = MakeProblem(false);
  const auto file_name = SharedFileName("rates_by_group_old");
  const SharedFileRemover remover(file_name);
  ASSERT_TRUE(WriteFile(file_name, GatherCells(*problem), kNoRates));

  const auto data = DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name);
  EXPECT_EQ(data.source_rate, kSourceRate);
  EXPECT_EQ(data.outflow_rate, kOutflowRate);
  EXPECT_TRUE(data.source_rate_by_group.empty());
  EXPECT_TRUE(data.outflow_rate_by_group.empty());
}

/// One dataset without the other, or a dataset with other than one entry per group, is refused,
/// whether or not the problem has particle types.
TEST(UncollidedRatesByGroupTest, RejectsIncompleteRatesByGroup)
{
  const auto problem = MakeProblem(false);
  const auto cells = GatherCells(*problem);
  const auto file_name = SharedFileName("rates_by_group_reject");
  const SharedFileRemover remover(file_name);
  const std::string message = "invalid uncollided source and outflow rates by group";

  const std::vector<std::pair<std::string, RatesByGroup>> cases = {
    {"source only", {kSourceByGroup, std::nullopt}},
    {"outflow only", {std::nullopt, kOutflowByGroup}},
    {"source one entry short", {std::vector<double>{0.75}, kOutflowByGroup}},
    {"source one entry long", {std::vector<double>{0.75, 0.25, 0.0}, kOutflowByGroup}},
    {"outflow one entry short", {kSourceByGroup, std::vector<double>{0.375}}},
    {"outflow one entry long", {kSourceByGroup, std::vector<double>{0.375, 0.125, 0.0}}},
  };
  for (const auto& [name, by_group] : cases)
  {
    ASSERT_TRUE(WriteFile(file_name, cells, by_group)) << name;
    const auto error =
      InvalidArgument([&] { DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name); });
    EXPECT_NE(error.find(message), std::string::npos) << name << ": \"" << error << "\"";
  }

  // The same files as the input of a problem with particle types.
  for (const auto& [name, by_group] : cases)
  {
    ASSERT_TRUE(WriteFile(file_name, cells, by_group)) << name;
    const auto error = InvalidArgument([&] { MakeProblem(true, file_name); });
    EXPECT_NE(error.find(message), std::string::npos) << name << ": \"" << error << "\"";
  }
}

/// A problem whose groups have particle types refuses a file without rates by group at load; a
/// problem without particle types accepts it as before. Both accept a file with them and keep the
/// rates by group as written.
TEST(UncollidedRatesByGroupTest, TypedProblemRefusesAFileWithoutRatesByGroup)
{
  const auto cells = GatherCells(*MakeProblem(false));
  const auto old_file = SharedFileName("rates_by_group_typed_old");
  const auto new_file = SharedFileName("rates_by_group_typed_new");
  const SharedFileRemover old_remover(old_file);
  const SharedFileRemover new_remover(new_file);
  ASSERT_TRUE(WriteFile(old_file, cells, kNoRates));
  ASSERT_TRUE(WriteFile(new_file, cells, kBothRates));

  const auto error = InvalidArgument([&] { MakeProblem(true, old_file); });
  EXPECT_NE(error.find("holds no source and outflow rates by group"), std::string::npos)
    << "\"" << error << "\"";
  EXPECT_NE(error.find("Regenerate the file."), std::string::npos) << "\"" << error << "\"";

  std::shared_ptr<DiscreteOrdinatesProblem> untyped_old;
  ASSERT_NO_THROW(untyped_old = MakeProblem(false, old_file));
  EXPECT_TRUE(untyped_old->HasUncollidedFlux());
  EXPECT_EQ(untyped_old->GetUncollidedSourceRate(), kSourceRate);
  EXPECT_EQ(untyped_old->GetUncollidedOutflowRate(), kOutflowRate);
  EXPECT_TRUE(untyped_old->GetUncollidedSourceRateByGroup().empty());
  EXPECT_TRUE(untyped_old->GetUncollidedOutflowRateByGroup().empty());

  for (const bool typed : {true, false})
  {
    std::shared_ptr<DiscreteOrdinatesProblem> problem;
    ASSERT_NO_THROW(problem = MakeProblem(typed, new_file)) << "typed " << typed;
    EXPECT_EQ(problem->GetUncollidedSourceRate(), kSourceRate);
    EXPECT_EQ(problem->GetUncollidedOutflowRate(), kOutflowRate);
    EXPECT_EQ(problem->GetUncollidedSourceRateByGroup(), kSourceByGroup);
    EXPECT_EQ(problem->GetUncollidedOutflowRateByGroup(), kOutflowByGroup);
  }
}

/// With a zero uncollided flux and no other source, the balance table of an unsolved problem holds
/// the file's rates alone: the total production and outflow are the scalar rates; in a problem
/// with particle types, each species' production and outflow are the rates of its groups, which
/// its uncollided_outflow_rate repeats, and its balance is their difference. Without particle
/// types there are no species tables. The rates are counted once on any number of ranks.
TEST(UncollidedRatesByGroupTest, BalanceTableSplitsTheRatesBySpecies)
{
  const auto cells = GatherCells(*MakeProblem(false));
  const auto file_name = SharedFileName("rates_by_group_balance");
  const SharedFileRemover remover(file_name);
  ASSERT_TRUE(WriteFile(file_name, cells, kBothRates));

  for (const bool typed : {true, false})
  {
    const auto problem = MakeProblem(typed, file_name);
    const auto table = ComputeBalanceTable(*problem);
    EXPECT_EQ(table.absorption_rate, 0.0) << "typed " << typed;
    EXPECT_EQ(table.production_rate, kSourceRate) << "typed " << typed;
    EXPECT_EQ(table.inflow_rate, 0.0) << "typed " << typed;
    EXPECT_EQ(table.outflow_rate, kOutflowRate) << "typed " << typed;
    EXPECT_EQ(table.uncollided_outflow_rate, std::optional<double>(kOutflowRate))
      << "typed " << typed;
    EXPECT_EQ(table.balance, kSourceRate - kOutflowRate) << "typed " << typed;
    if (not typed)
    {
      EXPECT_TRUE(table.species.empty());
      continue;
    }
    ASSERT_EQ(table.species.size(), 2U);
    const std::vector<ParticleType> names = {ParticleType::NEUTRON, ParticleType::PHOTON};
    for (size_t s = 0; s < 2; ++s)
    {
      const auto& species = table.species[s];
      EXPECT_EQ(species.particle_type, names[s]) << "species " << s;
      EXPECT_EQ(species.absorption_rate, 0.0) << "species " << s;
      EXPECT_EQ(species.production_rate, kSourceByGroup[s]) << "species " << s;
      EXPECT_EQ(species.inflow_rate, 0.0) << "species " << s;
      EXPECT_EQ(species.outflow_rate, kOutflowByGroup[s]) << "species " << s;
      EXPECT_EQ(species.uncollided_outflow_rate, std::optional<double>(kOutflowByGroup[s]))
        << "species " << s;
      EXPECT_EQ(species.cross_species_transfer_rate, 0.0) << "species " << s;
      EXPECT_EQ(species.balance, kSourceByGroup[s] - kOutflowByGroup[s]) << "species " << s;
    }
  }
}

/// The scaling factor of the balance table multiplies the production, the uncollided source
/// included, and not the outflow, in the total and in each species alike: with a factor of 2 each
/// species' production is twice the source rates of its groups, its outflow the outflow rates of
/// its groups, and its balance their difference.
TEST(UncollidedRatesByGroupTest, BalanceTableScalesTheUncollidedSource)
{
  const auto cells = GatherCells(*MakeProblem(false));
  const auto file_name = SharedFileName("rates_by_group_scaled");
  const SharedFileRemover remover(file_name);
  ASSERT_TRUE(WriteFile(file_name, cells, kBothRates));

  constexpr double scale = 2.0;
  const auto problem = MakeProblem(true, file_name);
  const auto table = ComputeBalanceTable(*problem, scale);
  EXPECT_EQ(table.production_rate, scale * kSourceRate);
  EXPECT_EQ(table.outflow_rate, kOutflowRate);
  EXPECT_EQ(table.uncollided_outflow_rate, std::optional<double>(kOutflowRate));
  EXPECT_EQ(table.balance, scale * kSourceRate - kOutflowRate);
  ASSERT_EQ(table.species.size(), 2U);
  for (size_t s = 0; s < 2; ++s)
  {
    const auto& species = table.species[s];
    EXPECT_EQ(species.production_rate, scale * kSourceByGroup[s]) << "species " << s;
    EXPECT_EQ(species.outflow_rate, kOutflowByGroup[s]) << "species " << s;
    EXPECT_EQ(species.uncollided_outflow_rate, std::optional<double>(kOutflowByGroup[s]))
      << "species " << s;
    EXPECT_EQ(species.balance, scale * kSourceByGroup[s] - kOutflowByGroup[s]) << "species " << s;
  }
}
