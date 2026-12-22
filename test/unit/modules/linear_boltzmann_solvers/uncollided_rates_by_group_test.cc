// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/compute/discrete_ordinates_compute.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/point_source/point_source.h"
#include "modules/linear_boltzmann_solvers/uncollided_problem/uncollided_problem.h"
#include "modules/linear_boltzmann_solvers/uncollided_problem/uncollided_solver.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/hdf_utils.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <tuple>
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

/// The cross sections of the native file `text`, which each rank writes to a file of its own named
/// after `stem`, loads and removes. Collective: a failure on any rank, such as a file that cannot
/// be written, is raised on every rank, so that no rank goes on alone into a collective step.
std::shared_ptr<MultiGroupXS>
LoadFromText(const std::string& stem, const std::string& text)
{
  std::shared_ptr<MultiGroupXS> xs;
  RunWithCollectiveErrors(
    [&]
    {
      const auto path = TempFileName(stem, ".xs");
      try
      {
        {
          std::ofstream out(path);
          out << text;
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

/// Two groups with the transfer 0 -> 1; with `typed`, group 0 is a neutron group and group 1 a
/// photon group. The total cross sections are the same either way, so one file serves both.
/// Collective, as LoadFromText.
std::shared_ptr<MultiGroupXS>
MakeTwoGroupXS(const bool typed)
{
  std::string text = "NUM_GROUPS 2\nNUM_MOMENTS 1\n";
  if (typed)
    text += "PARTICLE_TYPES_BEGIN\n0 neutron\n1 photon\nPARTICLE_TYPES_END\n";
  text += "SIGMA_T_BEGIN\n0 1.0\n1 2.0\nSIGMA_T_END\n"
          "TRANSFER_MOMENTS_BEGIN\n"
          "M_GFROM_GTO_VAL 0 0 0 0.5\n"
          "M_GFROM_GTO_VAL 0 0 1 0.25\n"
          "M_GFROM_GTO_VAL 0 1 1 1.0\n"
          "TRANSFER_MOMENTS_END\n";
  return LoadFromText(typed ? "rates_by_group_typed" : "rates_by_group_untyped", text);
}

/// Four groups with the transfers 0 -> 2 and 1 -> 3; with `typed`, groups 0 and 2 are neutron
/// groups and groups 1 and 3 photon groups, so that each species has two groups that are not
/// adjacent. Collective, as LoadFromText.
std::shared_ptr<MultiGroupXS>
MakeFourGroupXS(const bool typed)
{
  std::string text = "NUM_GROUPS 4\nNUM_MOMENTS 1\n";
  if (typed)
    text += "PARTICLE_TYPES_BEGIN\n0 neutron\n1 photon\n2 neutron\n3 photon\nPARTICLE_TYPES_END\n";
  text += "SIGMA_T_BEGIN\n0 1.0\n1 2.0\n2 1.0\n3 2.0\nSIGMA_T_END\n"
          "TRANSFER_MOMENTS_BEGIN\n"
          "M_GFROM_GTO_VAL 0 0 0 0.5\n"
          "M_GFROM_GTO_VAL 0 0 2 0.25\n"
          "M_GFROM_GTO_VAL 0 1 1 1.0\n"
          "M_GFROM_GTO_VAL 0 1 3 0.5\n"
          "M_GFROM_GTO_VAL 0 2 2 0.5\n"
          "M_GFROM_GTO_VAL 0 3 3 1.0\n"
          "TRANSFER_MOMENTS_END\n";
  return LoadFromText(typed ? "rates_by_group_typed4" : "rates_by_group_untyped4", text);
}

/// A 3D box of 3 x 3 x 3 hexahedra with the cross sections `xs` of `num_groups` groups, P0, vacuum
/// boundaries, and the uncollided flux of `uncollided_file` when it is not empty.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblemWith(const std::shared_ptr<MultiGroupXS>& xs,
                const unsigned int num_groups,
                const std::string& uncollided_file)
{
  auto grid = BuildBoxMesh(1.0, 3, 0.0);
  grid->SetUniformBlockID(0);

  ParameterBlock groupset("0");
  groupset.AddParameter(
    ParameterBlock("groups_from_to", std::vector<int>{0, static_cast<int>(num_groups) - 1}));
  groupset.AddParameter(
    "angular_quadrature",
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLCProductQuadrature3DXYZ>(2, 4, 0)));
  ParameterBlock groupsets("groupsets");
  groupsets.AddParameter(groupset);
  groupsets.ChangeToArray();

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter("xs", xs);
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(xs_entry);
  xs_map.ChangeToArray();

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", static_cast<int>(num_groups));
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  if (not uncollided_file.empty())
    params.AddParameter("uncollided_flux", uncollided_file);
  return DiscreteOrdinatesProblem::Create(params);
}

/// The two-group problem of MakeTwoGroupXS.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(const bool typed, const std::string& uncollided_file = "")
{
  return MakeProblemWith(MakeTwoGroupXS(typed), kNumGroups, uncollided_file);
}

/// The four-group problem of MakeFourGroupXS.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeFourGroupProblem(const bool typed, const std::string& uncollided_file = "")
{
  return MakeProblemWith(MakeFourGroupXS(typed), 4, uncollided_file);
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

/// Writes, on this rank alone, a forward uncollided flux file of the cells with a zero flux (so
/// the first-collision source is zero), the given scalar rates, and the given rates by group, for
/// a problem of `num_groups` groups. Returns whether it wrote it.
bool
WriteLocalFile(const std::string& file_name,
               const FileCells& cells,
               const RatesByGroup& by_group,
               const double source_rate = kSourceRate,
               const double outflow_rate = kOutflowRate,
               const unsigned int num_groups = kNumGroups)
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
         file.Id(), "0,0", std::vector<double>(cells.num_nodes * num_groups, 0.0)) and
       H5CreateAttribute<unsigned int>(file.Id(), "num groups", num_groups) and
       H5CreateAttribute<unsigned int>(file.Id(), "max moment order", 0U) and
       H5CreateAttribute<std::uint64_t>(file.Id(), "global cell count", cells.ids.size()) and
       H5CreateAttribute<double>(file.Id(), "production", source_rate) and
       H5CreateAttribute<double>(file.Id(), "out-flow", outflow_rate) and
       H5CreateAttribute<std::uint64_t>(file.Id(), "reflecting boundary count", 0);
  if (ok and by_group.source.has_value())
    ok = H5WriteDataset1D<double>(file.Id(), "production by group", by_group.source.value());
  if (ok and by_group.outflow.has_value())
    ok = H5WriteDataset1D<double>(file.Id(), "out-flow by group", by_group.outflow.value());
  return ok;
}

/// Writes the file above on rank 0, by default with the rates above. Returns on every rank whether
/// rank 0 wrote it. Collective: every rank waits until all ranks are done with an earlier file of
/// the same name, which rank 0 truncates, and only then does rank 0 write.
bool
WriteFile(const std::string& file_name,
          const FileCells& cells,
          const RatesByGroup& by_group,
          const double source_rate = kSourceRate,
          const double outflow_rate = kOutflowRate,
          const unsigned int num_groups = kNumGroups)
{
  mpi_comm.barrier();
  int written = 0;
  if (mpi_comm.rank() == 0)
    written =
      WriteLocalFile(file_name, cells, by_group, source_rate, outflow_rate, num_groups) ? 1 : 0;
  mpi_comm.broadcast(written, 0);
  return written == 1;
}

/// Adds to the file, on rank 0, a chunked dataset `name` of `size` doubles whose chunks are never
/// written, so the file stays small however large the dataset is. Returns on every rank whether
/// rank 0 added it. Collective: rank 0 opens the file only once every rank is done with it.
bool
AddUnwrittenDataset(const std::string& file_name, const std::string& name, const hsize_t size)
{
  mpi_comm.barrier();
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

/// Removes a file of this rank when it goes out of scope, also when a fatal assertion leaves the
/// test early. Not collective.
class LocalFileRemover
{
public:
  explicit LocalFileRemover(std::string file_name) : file_name_(std::move(file_name)) {}
  LocalFileRemover(const LocalFileRemover&) = delete;
  LocalFileRemover& operator=(const LocalFileRemover&) = delete;
  LocalFileRemover(LocalFileRemover&&) = delete;
  LocalFileRemover& operator=(LocalFileRemover&&) = delete;
  ~LocalFileRemover()
  {
    std::error_code error;
    std::filesystem::remove(file_name_, error);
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

/// Whether `ok` holds on every rank. Collective: a fatal assertion on it is taken by every rank or
/// by none, so a rank that fails alone does not leave the test while the others go on into a
/// collective call.
bool
OnEveryRank(const bool ok)
{
  int every = ok ? 1 : 0;
  mpi_comm.all_reduce(every, mpi::op::min<int>());
  return every == 1;
}

/// Whether `text` is the same on every rank. Collective.
bool
SameOnEveryRank(const std::string& text)
{
  std::string first = text;
  int length = static_cast<int>(first.size());
  mpi_comm.broadcast(length, 0);
  first.resize(length);
  mpi_comm.broadcast(first.data(), length, 0);
  return OnEveryRank(first == text);
}

/// Reads the uncollided flux file on this rank into `data`. Returns on every rank whether every
/// rank read it, with this rank's error, if any, in `error`. Collective.
bool
ReadOnEveryRank(const DiscreteOrdinatesProblem& problem,
                const std::string& file_name,
                UncollidedFluxData& data,
                std::string& error)
{
  try
  {
    data = DiscreteOrdinatesProblemIO::ReadUncollidedFlux(problem, file_name);
  }
  catch (const std::exception& err)
  {
    error = err.what();
  }
  return OnEveryRank(error.empty());
}

const RatesByGroup kBothRates{kSourceByGroup, kOutflowByGroup};
const RatesByGroup kNoRates{};

/// The name of the file of rank `rank` for files named after `shared` (see SharedFileName), which
/// every rank can form for every rank.
std::string
RankFileName(const std::string& shared, const int rank)
{
  return shared.substr(0, shared.size() - 3) + "_r" + std::to_string(rank) + ".h5";
}

/// Adds to the file, on rank 0, a dataset `name` of one fixed-length string per value, which
/// cannot be read as doubles, and an attribute of the root group of the same name holding the
/// values as doubles. Returns on every rank whether rank 0 added both. Collective: rank 0 opens
/// the file only once every rank is done with it.
bool
AddUnreadableDatasetAndAttribute(const std::string& file_name,
                                 const std::string& name,
                                 const std::vector<double>& values)
{
  mpi_comm.barrier();
  int added = 0;
  if (mpi_comm.rank() == 0)
  {
    const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDWR, H5P_DEFAULT));
    const hsize_t size = values.size();
    constexpr size_t width = 32;
    std::vector<char> text(values.size() * width, '\0');
    bool formatted = true;
    for (size_t i = 0; i < values.size(); ++i)
    {
      // The same text as "%.17g"; the last character of each field stays '\0'.
      char* const first = text.data() + i * width;
      const auto result =
        std::to_chars(first, first + width - 1, values[i], std::chars_format::general, 17);
      formatted = formatted and result.ec == std::errc{};
    }
    const H5IdHandle space(H5Screate_simple(1, &size, nullptr), H5Sclose);
    const H5IdHandle string_type(H5Tcopy(H5T_C_S1), H5Tclose);
    if (formatted and file.Id() >= 0 and space.Id() >= 0 and string_type.Id() >= 0 and
        H5Tset_size(string_type.Id(), width) >= 0)
    {
      const H5IdHandle dataset(H5Dcreate2(file.Id(),
                                          name.c_str(),
                                          string_type.Id(),
                                          space.Id(),
                                          H5P_DEFAULT,
                                          H5P_DEFAULT,
                                          H5P_DEFAULT),
                               H5Dclose);
      const H5IdHandle attribute(
        H5Acreate2(
          file.Id(), name.c_str(), H5T_NATIVE_DOUBLE, space.Id(), H5P_DEFAULT, H5P_DEFAULT),
        H5Aclose);
      const bool written =
        dataset.Id() >= 0 and attribute.Id() >= 0 and
        H5Dwrite(dataset.Id(), string_type.Id(), H5S_ALL, H5S_ALL, H5P_DEFAULT, text.data()) >=
          0 and
        H5Awrite(attribute.Id(), H5T_NATIVE_DOUBLE, values.data()) >= 0;
      added = written ? 1 : 0;
    }
  }
  mpi_comm.broadcast(added, 0);
  return added == 1;
}

/// The rates of an uncollided flux file: the totals and the rates by group.
struct FileRates
{
  double production = 0.0;
  double outflow = 0.0;
  std::vector<double> production_by_group;
  std::vector<double> outflow_by_group;
};

/// Reads the rates of the file on this rank.
FileRates
ReadFileRates(const std::string& file_name)
{
  FileRates rates;
  const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
  EXPECT_GE(file.Id(), 0) << file_name;
  EXPECT_TRUE(H5ReadAttribute<double>(file.Id(), "production", rates.production));
  EXPECT_TRUE(H5ReadAttribute<double>(file.Id(), "out-flow", rates.outflow));
  EXPECT_TRUE(H5ReadDataset1D<double>(file.Id(), "production by group", rates.production_by_group));
  EXPECT_TRUE(H5ReadDataset1D<double>(file.Id(), "out-flow by group", rates.outflow_by_group));
  return rates;
}

/// The sum of the rates in group order, as a reader of the file sums them.
double
SumInGroupOrder(const std::vector<double>& rates)
{
  double sum = 0.0;
  for (const double rate : rates)
    sum += rate;
  return sum;
}

/// Writes the uncollided flux file of point sources at `location` with the given strengths by
/// group on the 3 x 3 x 3 box of MakeProblem with the cross sections `xs`, and returns what the
/// writer logged on this rank. Collective.
std::string
GenerateFile(const std::string& file_name,
             const std::shared_ptr<MultiGroupXS>& xs,
             const std::vector<std::vector<double>>& strengths,
             const std::vector<double>& location)
{
  const int num_groups = static_cast<int>(xs->GetNumGroups());
  auto grid = BuildBoxMesh(1.0, 3, 0.0);
  grid->SetUniformBlockID(0);

  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, num_groups - 1}));
  ParameterBlock groupsets("groupsets");
  groupsets.AddParameter(groupset);
  groupsets.ChangeToArray();

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter("xs", xs);
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(xs_entry);
  xs_map.ChangeToArray();

  std::vector<std::shared_ptr<PointSource>> sources;
  sources.reserve(strengths.size());
  for (const auto& strength : strengths)
  {
    ParameterBlock source;
    source.AddParameter(ParameterBlock("location", location));
    source.AddParameter(ParameterBlock("strength", strength));
    sources.push_back(PointSource::Create(source));
  }

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", num_groups);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(ParameterBlock("point_sources", sources));
  // Every cell ray traced with the material-hull ray tracer, which runs on any number of ranks.
  params.AddParameter("method", std::string("ray_trace"));
  params.AddParameter("ray_tracer", std::string("material_hull"));
  const auto problem = UncollidedProblem::Create(params);

  ParameterBlock solver_params;
  solver_params.AddParameter("problem", std::static_pointer_cast<Problem>(problem));
  solver_params.AddParameter("file_name", file_name);
  solver_params.AddParameter("progress_interval", 0);
  const auto solver = UncollidedSolver::Create(solver_params);
  testing::internal::CaptureStdout();
  try
  {
    solver->Initialize();
    solver->Execute();
  }
  catch (...)
  {
    testing::internal::GetCapturedStdout();
    throw;
  }
  // A rank can return from the collective close of the file before another has finished it, so
  // every rank waits for the others before the file is read.
  mpi_comm.barrier();
  return testing::internal::GetCapturedStdout();
}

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
    // The next problem is built collectively, so every rank must stop here or none.
    ASSERT_TRUE(OnEveryRank(table.species.size() == 2U))
      << "rank " << mpi_comm.rank() << ": " << table.species.size() << " species";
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
  ASSERT_TRUE(OnEveryRank(table.species.size() == 2U))
    << "rank " << mpi_comm.rank() << ": " << table.species.size() << " species";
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
      std::string error;
      ASSERT_TRUE(ReadOnEveryRank(*problem, file_name, data, error)) << error;
      EXPECT_EQ(data.source_rate, c.source_rate);
      EXPECT_EQ(data.outflow_rate, c.outflow_rate);
      EXPECT_EQ(std::optional(data.source_rate_by_group), c.by_group.source);
      EXPECT_EQ(std::optional(data.outflow_rate_by_group), c.by_group.outflow);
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

/// The checks of a file are made on every rank, and a failure on one rank is raised on every rank
/// before any continues into the collective setup of the problem: a rank's file with a rate that
/// is not finite, refused by a problem with or without particle types, and a rank's file without
/// rates by group, refused by a problem with particle types. Every rank raises
/// std::invalid_argument naming the file of the failing rank, which is the first rank or the last,
/// and once the file is replaced every rank builds the problem and its balance table.
TEST(UncollidedRatesByGroupTest, EveryRankRefusesTheFileOfOneRank)
{
  const auto cells = GatherCells(*MakeProblem(false));
  const auto shared = SharedFileName("rates_by_group_rank");
  const int rank = mpi_comm.rank();
  const int last = mpi_comm.size() - 1;
  const auto own_file = RankFileName(shared, rank);
  const LocalFileRemover own_remover(own_file);

  struct Case
  {
    std::string name;
    RatesByGroup rates;
    bool untyped_refuses;
    std::vector<std::string> fields; // besides the file
  };
  const std::vector<Case> cases = {
    {"not finite",
     {std::vector<double>{0.75, std::numeric_limits<double>::quiet_NaN()}, kOutflowByGroup},
     true,
     {"\"production by group\"", "group 1"}},
    {"no rates by group", kNoRates, false, {}},
  };
  // The first rank and the last, which on one rank are the same.
  const auto failing_ranks = last == 0 ? std::vector<int>{0} : std::vector<int>{0, last};
  for (const auto& c : cases)
    for (const int failing_rank : failing_ranks)
    {
      SCOPED_TRACE(c.name + ", rank " + std::to_string(failing_rank));
      ASSERT_TRUE(
        OnEveryRank(WriteLocalFile(own_file, cells, rank == failing_rank ? c.rates : kBothRates)));
      mpi_comm.barrier();
      for (const bool typed : {false, true})
      {
        if (not typed and not c.untyped_refuses)
        {
          EXPECT_NO_THROW(MakeProblem(false, own_file));
          continue;
        }
        const auto error = InvalidArgument([&] { MakeProblem(typed, own_file); });
        EXPECT_NE(error.find("\"" + RankFileName(shared, failing_rank) + "\""), std::string::npos)
          << "typed " << typed << ": \"" << error << "\"";
        for (const auto& field : c.fields)
          EXPECT_NE(error.find(field), std::string::npos) << field << ": \"" << error << "\"";
      }

      mpi_comm.barrier();
      ASSERT_TRUE(OnEveryRank(WriteLocalFile(own_file, cells, kBothRates)));
      mpi_comm.barrier();
      std::shared_ptr<DiscreteOrdinatesProblem> problem;
      ASSERT_NO_THROW(problem = MakeProblem(true, own_file));
      EXPECT_EQ(ComputeBalanceTable(*problem).production_rate, kSourceRate);
      mpi_comm.barrier();
    }
}

/// The rates by group are read from their datasets only: a dataset of the right size that cannot
/// be read as doubles is refused, though the root group holds an attribute of the same name with
/// rates that would pass every check, in either dataset, by a problem with or without particle
/// types.
TEST(UncollidedRatesByGroupTest, ReadsTheRatesByGroupFromTheirDatasetsOnly)
{
  const auto problem = MakeProblem(false);
  const auto cells = GatherCells(*problem);
  const auto file_name = SharedFileName("rates_by_group_unreadable");
  const SharedFileRemover remover(file_name);

  const std::vector<std::tuple<std::string, RatesByGroup, std::vector<double>>> cases = {
    {"production by group", {std::nullopt, kOutflowByGroup}, kSourceByGroup},
    {"out-flow by group", {kSourceByGroup, std::nullopt}, kOutflowByGroup},
  };
  for (const auto& [dataset, by_group, attribute] : cases)
  {
    SCOPED_TRACE(dataset);
    ASSERT_TRUE(WriteFile(file_name, cells, by_group));
    ASSERT_TRUE(AddUnreadableDatasetAndAttribute(file_name, dataset, attribute));
    const auto error =
      InvalidArgument([&] { DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name); });
    EXPECT_NE(error.find("\"" + file_name + "\""), std::string::npos) << "\"" << error << "\"";
    for (const bool typed : {false, true})
      EXPECT_THROW(MakeProblem(typed, file_name), std::invalid_argument) << "typed " << typed;
  }
}

/// The comparison of the rates by group with their totals does not overflow: rates whose sum or
/// sum of magnitudes exceeds the largest double are compared as rates of ordinary size. Refused:
/// [1e308, 1e308] against 0 and against 1e308, [1e308, -1e308] against 1e300 (1e-12 of the
/// magnitudes is 2e296), [1e-300, 0] against 1e308, and subnormal rates one subnormal step from
/// their total, 1.7e-12 of it. Accepted: [1e308, -1e308] against 0, and
/// [2^1022, 2^1022] against 2^1023, exactly. In either dataset.
TEST(UncollidedRatesByGroupTest, ComparesTheRatesByGroupWithoutOverflow)
{
  const auto problem = MakeProblem(false);
  const auto cells = GatherCells(*problem);
  const auto file_name = SharedFileName("rates_by_group_overflow");
  const SharedFileRemover remover(file_name);

  struct Case
  {
    std::string name;
    std::vector<double> rates;
    double total;
    bool accepted;
  };
  const double big = std::ldexp(1.0, 1022);
  // 6e11 and 6e11 + 1 times the smallest subnormal differ by 1/6e11 = 1.7e-12 of either, more
  // than 1e-12, so they are refused; unscaled, 1e-12 of them is 0.6 of the smallest subnormal,
  // which rounds up to it, and they would be accepted.
  const double subnormal = std::ldexp(6.0e11, -1074);
  const double subnormal_total = std::ldexp(6.0e11 + 1.0, -1074);
  const std::vector<Case> cases = {
    {"sum overflows, total 0", {1e308, 1e308}, 0.0, false},
    {"sum overflows, total 1e308", {1e308, 1e308}, 1e308, false},
    {"magnitudes overflow, total 1e300", {1e308, -1e308}, 1e300, false},
    {"tiny rates, total 1e308", {1e-300, 0.0}, 1e308, false},
    {"subnormal rates, total one step off", {subnormal, 0.0}, subnormal_total, false},
    {"magnitudes overflow, total 0", {1e308, -1e308}, 0.0, true},
    {"2^1022 twice, total 2^1023", {big, big}, 2.0 * big, true},
  };
  for (const bool outflow : {false, true})
    for (const auto& c : cases)
    {
      const std::string dataset = outflow ? "out-flow by group" : "production by group";
      SCOPED_TRACE(dataset + ": " + c.name);
      const RatesByGroup by_group{outflow ? kSourceByGroup : c.rates,
                                  outflow ? c.rates : kOutflowByGroup};
      ASSERT_TRUE(WriteFile(file_name,
                            cells,
                            by_group,
                            outflow ? kSourceRate : c.total,
                            outflow ? c.total : kOutflowRate));
      if (c.accepted)
      {
        UncollidedFluxData data;
        std::string error;
        ASSERT_TRUE(ReadOnEveryRank(*problem, file_name, data, error)) << error;
        EXPECT_EQ(outflow ? data.outflow_rate : data.source_rate, c.total);
        EXPECT_EQ(outflow ? data.outflow_rate_by_group : data.source_rate_by_group, c.rates);
        EXPECT_NO_THROW(MakeProblem(true, file_name));
      }
      else
      {
        const auto error = InvalidArgument(
          [&] { DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name); });
        EXPECT_NE(error.find("\"" + file_name + "\""), std::string::npos) << "\"" << error << "\"";
        EXPECT_NE(error.find("\"" + dataset + "\""), std::string::npos) << "\"" << error << "\"";
        for (const bool typed : {false, true})
          EXPECT_THROW(MakeProblem(typed, file_name), std::invalid_argument) << "typed " << typed;
      }
    }

  // The refusal reports the sum of the rates as they are, not as compared: [0.75, 0.5] against 1
  // sums to 1.25, and the same rates times 2^1000 against 2^1000 to 1.25 * 2^1000.
  for (const double scale : {1.0, std::ldexp(1.0, 1000)})
  {
    SCOPED_TRACE("scale " + std::to_string(scale));
    ASSERT_TRUE(WriteFile(file_name,
                          cells,
                          {std::vector<double>{0.75 * scale, 0.5 * scale}, kOutflowByGroup},
                          scale,
                          kOutflowRate));
    std::ostringstream sum;
    sum << std::setprecision(17) << 1.25 * scale;
    const auto error =
      InvalidArgument([&] { DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name); });
    // The number is not part of a longer one.
    const auto pos = error.find(sum.str());
    const auto end = pos + sum.str().size();
    const auto number = [](const char c)
    { return std::isdigit(static_cast<unsigned char>(c)) != 0 or c == 'e' or c == '.'; };
    EXPECT_TRUE(pos != std::string::npos and (pos == 0 or not number(error[pos - 1])) and
                (end == error.size() or not number(error[end]) or
                 (error[end] == '.' and (end + 1 == error.size() or error[end + 1] == ' '))))
      << sum.str() << ": \"" << error << "\"";
  }
}

/// The writer's totals are the sums of its rates by group in group order, as the reader sums them:
/// with a source of strengths (1, 0) and then two of (0, 2^-53), the photon production is 2^-52
/// and the total production 1 + 2^-52, while the strengths summed over the sources would give 1
/// (each 2^-53 rounds away). Both totals equal their sums by group exactly, a problem with
/// particle types reads the file, and, the sources lying inside the domain, the writer does not
/// report sources on reflecting boundaries. (With 16384 sources of (0, 2^-53) the difference would
/// be 2^-39 = 1.8e-12 and the reader would refuse the file: the long regression test
/// uncollided_rates_by_group_many_sources.py.)
TEST(UncollidedRatesByGroupTest, WriterTotalsAreTheSumsOfTheirRatesByGroup)
{
  const auto file_name = SharedFileName("rates_by_group_writer_sums");
  const SharedFileRemover remover(file_name);
  const double tiny = std::ldexp(1.0, -53);
  const auto log = GenerateFile(
    file_name, MakeTwoGroupXS(true), {{1.0, 0.0}, {0.0, tiny}, {0.0, tiny}}, {0.47, 0.52, 0.44});
  EXPECT_EQ(log.find("reflecting boundaries"), std::string::npos) << log;

  const auto rates = ReadFileRates(file_name);
  EXPECT_EQ(rates.production_by_group, (std::vector<double>{1.0, 2.0 * tiny}));
  EXPECT_EQ(rates.production, 1.0 + 2.0 * tiny);
  EXPECT_EQ(rates.production - SumInGroupOrder(rates.production_by_group), 0.0);
  EXPECT_EQ(rates.outflow - SumInGroupOrder(rates.outflow_by_group), 0.0);

  std::shared_ptr<DiscreteOrdinatesProblem> problem;
  ASSERT_NO_THROW(problem = MakeProblem(true, file_name));
  EXPECT_EQ(problem->GetUncollidedSourceRate(), rates.production);
  EXPECT_EQ(problem->GetUncollidedOutflowRate(), rates.outflow);
  EXPECT_EQ(problem->GetUncollidedSourceRateByGroup(), rates.production_by_group);
  EXPECT_EQ(problem->GetUncollidedOutflowRateByGroup(), rates.outflow_by_group);
}

/// The writer sums the groups in group order, after the rates by group are summed over the ranks:
/// with strengths (1, 2^-53, 2^-53) the production is 1, (1 + 2^-53) + 2^-53, where the reverse
/// order would give 1 + 2^-52; each total equals its sum by group in group order exactly, on any
/// number of ranks.
TEST(UncollidedRatesByGroupTest, WriterSumsTheGroupsInGroupOrder)
{
  const auto xs = LoadFromText("rates_by_group_three",
                               "NUM_GROUPS 3\nNUM_MOMENTS 1\n"
                               "SIGMA_T_BEGIN\n0 1.0\n1 0.3\n2 2.5\nSIGMA_T_END\n"
                               "SIGMA_A_BEGIN\n0 1.0\n1 0.3\n2 2.5\nSIGMA_A_END\n");

  const auto file_name = SharedFileName("rates_by_group_writer_order");
  const SharedFileRemover remover(file_name);
  const double tiny = std::ldexp(1.0, -53);
  GenerateFile(file_name, xs, {{1.0, tiny, tiny}}, {0.47, 0.52, 0.44});

  const auto rates = ReadFileRates(file_name);
  EXPECT_EQ(rates.production_by_group, (std::vector<double>{1.0, tiny, tiny}));
  EXPECT_EQ(rates.production, 1.0);
  EXPECT_EQ(rates.production - SumInGroupOrder(rates.production_by_group), 0.0);
  EXPECT_EQ(rates.outflow - SumInGroupOrder(rates.outflow_by_group), 0.0);
}

/// A problem whose groups have particle types sums the uncollided rates of each species over its
/// groups in group order, so it refuses a file whose rates are finite in every group, with finite
/// totals, but whose sum over the groups of one species is not: with neutron groups 0 and 2 and
/// photon groups 1 and 3, the rates (M, -M, M, -M) of M the largest double sum to 0 over all
/// groups and to +inf and -inf over the neutron and the photon groups, and (M, -M, M, 0) to M over
/// all groups and the photon groups and to +inf over the neutron groups. The error names the
/// dataset, the file and the first species in ParticleType order (photon before neutron) whose sum
/// is not finite, the same on every rank. A problem without particle types accepts each file, and
/// a typed problem accepts (M, -M, 0, 0), whose species sums are M and -M.
TEST(UncollidedRatesByGroupTest, TypedProblemRefusesSpeciesSumsThatAreNotFinite)
{
  constexpr unsigned int num_groups = 4;
  const double big = std::numeric_limits<double>::max();
  const auto cells = GatherCells(*MakeFourGroupProblem(false));
  const auto file_name = SharedFileName("rates_by_group_species_sums");
  const SharedFileRemover remover(file_name);
  const std::vector<double> quarters = {0.25, 0.25, 0.25, 0.25};
  const std::vector<double> eighths = {0.125, 0.125, 0.125, 0.125};

  struct Case
  {
    std::string name;
    RatesByGroup by_group;
    double source_rate;
    double outflow_rate;
    std::string dataset; // the dataset a typed problem refuses, or "" when it accepts
    std::string species;
  };
  const std::vector<Case> cases = {
    {"outflow (M, -M, M, -M)",
     {quarters, std::vector<double>{big, -big, big, -big}},
     1.0,
     0.0,
     "out-flow by group",
     "photon"},
    {"production (M, -M, M, -M)",
     {std::vector<double>{big, -big, big, -big}, eighths},
     0.0,
     0.5,
     "production by group",
     "photon"},
    {"outflow (M, -M, M, 0)",
     {quarters, std::vector<double>{big, -big, big, 0.0}},
     1.0,
     big,
     "out-flow by group",
     "neutron"},
    {"outflow (M, -M, 0, 0)",
     {quarters, std::vector<double>{big, -big, 0.0, 0.0}},
     1.0,
     0.0,
     "",
     ""},
  };
  for (const auto& c : cases)
  {
    SCOPED_TRACE(c.name);
    ASSERT_TRUE(WriteFile(file_name, cells, c.by_group, c.source_rate, c.outflow_rate, num_groups));

    // Without particle types the file is accepted with its rates by group as written.
    std::shared_ptr<DiscreteOrdinatesProblem> untyped;
    const auto untyped_error =
      InvalidArgument([&] { untyped = MakeFourGroupProblem(false, file_name); });
    ASSERT_TRUE(OnEveryRank(untyped_error.empty())) << untyped_error;
    EXPECT_EQ(std::optional(untyped->GetUncollidedSourceRateByGroup()), c.by_group.source);
    EXPECT_EQ(std::optional(untyped->GetUncollidedOutflowRateByGroup()), c.by_group.outflow);

    std::shared_ptr<DiscreteOrdinatesProblem> typed;
    const auto error = InvalidArgument([&] { typed = MakeFourGroupProblem(true, file_name); });
    EXPECT_TRUE(SameOnEveryRank(error)) << "rank " << mpi_comm.rank() << ": \"" << error << "\"";
    if (c.dataset.empty())
    {
      EXPECT_EQ(error, "");
      continue;
    }
    // A failure on any rank is reported with the error of the lowest failing rank; every rank
    // reads the same file, so that is rank 0.
    EXPECT_TRUE(error.starts_with("Rank 0: ")) << error;
    for (const auto& field : std::vector<std::string>{"\"" + c.dataset + "\"",
                                                      "\"" + file_name + "\"",
                                                      std::string("not finite"),
                                                      " " + c.species + " groups"})
      EXPECT_NE(error.find(field), std::string::npos) << field << ": \"" << error << "\"";
    const std::string other = c.species == "photon" ? " neutron groups" : " photon groups";
    EXPECT_EQ(error.find(other), std::string::npos) << error;
  }
}
