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
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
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
/// first-collision source is zero), the given scalar rates (by default the rates above), and the
/// given rates by group. Returns on every rank whether rank 0 wrote it. Collective.
bool
WriteFile(const std::string& file_name,
          const FileCells& cells,
          const RatesByGroup& by_group,
          const double source_rate = kSourceRate,
          const double outflow_rate = kOutflowRate)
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
         H5CreateAttribute<double>(file.Id(), "production", source_rate) and
         H5CreateAttribute<double>(file.Id(), "out-flow", outflow_rate) and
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

/// Adds to the file, on rank 0, a chunked dataset `name` of `size` doubles whose chunks are never
/// written, so the file stays small however large the dataset is. Returns on every rank whether
/// rank 0 added it. Collective.
bool
AddUnwrittenDataset(const std::string& file_name, const std::string& name, const hsize_t size)
{
  int added = 0;
  if (mpi_comm.rank() == 0)
  {
    const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDWR, H5P_DEFAULT));
    const hsize_t chunk = 1024;
    const H5IdHandle space(H5Screate_simple(1, &size, nullptr), H5Sclose);
    const H5IdHandle properties(H5Pcreate(H5P_DATASET_CREATE), H5Pclose);
    if (file.Id() >= 0 and space.Id() >= 0 and properties.Id() >= 0 and
        H5Pset_chunk(properties.Id(), 1, &chunk) >= 0)
    {
      const H5IdHandle dataset(H5Dcreate2(file.Id(),
                                          name.c_str(),
                                          H5T_NATIVE_DOUBLE,
                                          space.Id(),
                                          H5P_DEFAULT,
                                          properties.Id(),
                                          H5P_DEFAULT),
                               H5Dclose);
      added = dataset.Id() >= 0 ? 1 : 0;
    }
  }
  mpi_comm.broadcast(added, 0);
  return added == 1;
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

/// A dataset by group is sized before it is read: a dataset of 2^59 entries, which a read would
/// try to allocate (2^62 bytes, more than any address space), is refused with the same error as
/// a dataset one entry too long, in either dataset, whether or not the problem has particle
/// types.
TEST(UncollidedRatesByGroupTest, SizesTheRatesByGroupBeforeReadingThem)
{
  const auto problem = MakeProblem(false);
  const auto cells = GatherCells(*problem);
  const auto file_name = SharedFileName("rates_by_group_huge");
  const SharedFileRemover remover(file_name);
  const hsize_t huge = hsize_t{1} << 59;

  const std::vector<std::pair<std::string, RatesByGroup>> cases = {
    {"production by group", {std::nullopt, kOutflowByGroup}},
    {"out-flow by group", {kSourceByGroup, std::nullopt}},
  };
  for (const auto& [dataset, by_group] : cases)
  {
    SCOPED_TRACE(dataset);
    ASSERT_TRUE(WriteFile(file_name, cells, by_group));
    ASSERT_TRUE(AddUnwrittenDataset(file_name, dataset, huge));
    EXPECT_THROW(DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name),
                 std::invalid_argument);
    EXPECT_THROW(MakeProblem(true, file_name), std::invalid_argument);
    const auto error =
      InvalidArgument([&] { DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name); });
    EXPECT_NE(error.find(file_name), std::string::npos) << error;
  }
}

/// A NaN or an infinite rate in any group of either dataset is refused, by a problem with or
/// without particle types; the error names the file, the dataset and the group. A NaN or an
/// infinity passes the comparison of the sum with the total, so only the check of each entry
/// refuses it.
TEST(UncollidedRatesByGroupTest, RejectsRatesByGroupThatAreNotFinite)
{
  const auto problem = MakeProblem(false);
  const auto cells = GatherCells(*problem);
  const auto file_name = SharedFileName("rates_by_group_nonfinite");
  const SharedFileRemover remover(file_name);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();

  for (const bool outflow : {false, true})
    for (const double value : {nan, inf, -inf})
      for (unsigned int g = 0; g < kNumGroups; ++g)
      {
        auto source = kSourceByGroup;
        auto outflow_by_group = kOutflowByGroup;
        (outflow ? outflow_by_group : source)[g] = value;
        const std::string dataset = outflow ? "out-flow by group" : "production by group";
        SCOPED_TRACE(dataset + " value " + std::to_string(value) + " group " + std::to_string(g));
        ASSERT_TRUE(WriteFile(file_name, cells, {source, outflow_by_group}));

        const auto error = InvalidArgument(
          [&] { DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name); });
        EXPECT_NE(error.find(file_name), std::string::npos) << error;
        EXPECT_NE(error.find("\"" + dataset + "\""), std::string::npos) << error;
        EXPECT_NE(error.find("group " + std::to_string(g)), std::string::npos) << error;
        for (const bool typed : {false, true})
          EXPECT_THROW(MakeProblem(typed, file_name), std::invalid_argument) << "typed " << typed;
      }

  // A total that is not finite is refused too, though the rates by group are.
  for (const bool outflow : {false, true})
  {
    SCOPED_TRACE(outflow ? "out-flow" : "production");
    ASSERT_TRUE(WriteFile(
      file_name, cells, kBothRates, outflow ? kSourceRate : nan, outflow ? nan : kOutflowRate));
    const auto error =
      InvalidArgument([&] { DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name); });
    EXPECT_NE(error.find(file_name), std::string::npos) << error;
  }
}

/// The rates by group must add up to their total within 1e-12 of the larger of the total and the
/// sum of the magnitudes of the rates. Each case is far (a factor of at least 14) from that bound,
/// and from the bound of an absolute 1e-12 or of a scale without the magnitudes wherever its
/// decision differs. A finite negative outflow is a rate like any other.
TEST(UncollidedRatesByGroupTest, ChecksTheRatesByGroupAgainstTheirTotals)
{
  const auto problem = MakeProblem(false);
  const auto cells = GatherCells(*problem);
  const auto file_name = SharedFileName("rates_by_group_sum");
  const SharedFileRemover remover(file_name);

  struct Case
  {
    std::string name;
    RatesByGroup by_group;
    double source_rate;
    double outflow_rate;
    bool accepted;
    std::string dataset; // the dataset a refusal names
  };
  const double big = 1048576.0; // 2^20
  const double small = std::ldexp(1.0, -20);
  const std::vector<Case> cases = {
    // The example of the review: production [0.75, 0.5] against a total of 1.0.
    {"production off its total",
     {std::vector<double>{0.75, 0.5}, kOutflowByGroup},
     1.0,
     0.5,
     false,
     "production by group"},
    {"outflow off its total",
     {kSourceByGroup, std::vector<double>{0.375, 0.25}},
     1.0,
     0.5,
     false,
     "out-flow by group"},
    // Off by 2^-46 (1.4e-14, a factor of 70 under 1e-12) and by 2^-36 (1.5e-11, 14 over).
    {"production within",
     {std::vector<double>{0.75, 0.25 + std::ldexp(1.0, -46)}, kOutflowByGroup},
     1.0,
     0.5,
     true,
     ""},
    {"production beyond",
     {std::vector<double>{0.75, 0.25 + std::ldexp(1.0, -36)}, kOutflowByGroup},
     1.0,
     0.5,
     false,
     "production by group"},
    // A total of 2^20 off by 2^-30 (9.3e-10): relative 8.9e-16, accepted; absolute it is 930
    // times 1e-12.
    {"large production",
     {std::vector<double>{0.75 * big, 0.25 * big + std::ldexp(1.0, -30)}, kOutflowByGroup},
     big,
     0.5,
     true,
     ""},
    {"large outflow",
     {kSourceByGroup, std::vector<double>{0.75 * big, 0.25 * big + std::ldexp(1.0, -30)}},
     1.0,
     big,
     true,
     ""},
    // A total of 2^-20 off by 2^-50 (8.9e-16): relative 9.3e-10, refused; absolute it is 1100
    // times under 1e-12.
    {"small production",
     {std::vector<double>{0.75 * small, 0.25 * small + std::ldexp(1.0, -50)}, kOutflowByGroup},
     small,
     0.5,
     false,
     "production by group"},
    {"small outflow",
     {kSourceByGroup, std::vector<double>{0.75 * small, 0.25 * small + std::ldexp(1.0, -50)}},
     1.0,
     small,
     false,
     "out-flow by group"},
    // Finite negative outflow, exactly on its total.
    {"negative outflow", {kSourceByGroup, std::vector<double>{0.625, -0.125}}, 1.0, 0.5, true, ""},
    // Cancelling outflow 1024 - 1023.5 = 0.5, off by 2^-36 (1.5e-11): within 1e-12 of the sum of
    // the magnitudes (2.0e-9, a factor of 140), beyond 1e-12 of the total or the sum (5e-13, a
    // factor of 29).
    {"cancelling outflow",
     {kSourceByGroup, std::vector<double>{1024.0, -1023.5 + std::ldexp(1.0, -36)}},
     1.0,
     0.5,
     true,
     ""},
  };
  for (const auto& c : cases)
  {
    SCOPED_TRACE(c.name);
    ASSERT_TRUE(WriteFile(file_name, cells, c.by_group, c.source_rate, c.outflow_rate));
    if (c.accepted)
    {
      UncollidedFluxData data;
      ASSERT_NO_THROW(data = DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name));
      EXPECT_EQ(data.source_rate, c.source_rate);
      EXPECT_EQ(data.outflow_rate, c.outflow_rate);
      EXPECT_EQ(data.source_rate_by_group, c.by_group.source.value());
      EXPECT_EQ(data.outflow_rate_by_group, c.by_group.outflow.value());
      EXPECT_NO_THROW(MakeProblem(true, file_name));
    }
    else
    {
      const auto error = InvalidArgument(
        [&] { DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name); });
      EXPECT_NE(error.find(file_name), std::string::npos) << error;
      EXPECT_NE(error.find("\"" + c.dataset + "\""), std::string::npos) << error;
      for (const bool typed : {false, true})
        EXPECT_THROW(MakeProblem(typed, file_name), std::invalid_argument) << "typed " << typed;
    }
  }
}
