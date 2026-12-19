// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/steady_state_solver.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/hdf_utils.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <system_error>
#include <unistd.h>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

constexpr unsigned int kNumGroups = 2;

std::string
TempFileName(const std::string& stem, const std::string& extension)
{
  return (std::filesystem::temp_directory_path() /
          ("opensn_" + stem + "_" + std::to_string(getpid()) + "_r" +
           std::to_string(mpi_comm.rank()) + extension))
    .string();
}

/// The two-group cross sections of the problem, loaded from a file that each rank writes and
/// removes. Collective: a failure on any rank, such as a file that cannot be written, is raised on
/// every rank, so that no rank goes on alone into the collective construction of the problem.
std::shared_ptr<MultiGroupXS>
MakeTwoGroupXS()
{
  std::shared_ptr<MultiGroupXS> xs;
  RunWithCollectiveErrors(
    [&]
    {
      const auto path = TempFileName("uncollided_read_xs", ".xs");
      try
      {
        {
          std::ofstream out(path);
          out << "NUM_GROUPS 2\nNUM_MOMENTS 2\n"
                 "SIGMA_T_BEGIN\n0 1.0\n1 2.0\nSIGMA_T_END\n"
                 "TRANSFER_MOMENTS_BEGIN\n"
                 "M_GFROM_GTO_VAL 0 0 0 0.5\n"
                 "M_GFROM_GTO_VAL 0 0 1 0.25\n"
                 "M_GFROM_GTO_VAL 0 1 1 1.0\n"
                 "M_GFROM_GTO_VAL 1 0 0 0.375\n"
                 "M_GFROM_GTO_VAL 1 1 1 0.5\n"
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

/// The parameters of a 3D box of 4 x 4 x 4 hexahedra, two groups, P1 scattering (four moments),
/// vacuum boundaries, and the uncollided flux of `uncollided_file` when it is not empty.
ParameterBlock
ProblemParams(const std::string& uncollided_file)
{
  auto grid = BuildBoxMesh(1.0, 4, 0.0);
  grid->SetUniformBlockID(0);

  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 1}));
  groupset.AddParameter(
    "angular_quadrature",
    std::shared_ptr<AngularQuadrature>(std::make_shared<GLCProductQuadrature3DXYZ>(2, 4, 1)));
  ParameterBlock groupsets("groupsets");
  groupsets.AddParameter(groupset);
  groupsets.ChangeToArray();

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter("xs", MakeTwoGroupXS());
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
  return params;
}

/// The problem of ProblemParams.
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(const std::string& uncollided_file = "")
{
  return DiscreteOrdinatesProblem::Create(ProblemParams(uncollided_file));
}

/// Exact (dyadic) uncollided flux of a cell, node, moment and group.
double
FluxValue(std::uint64_t global_id, size_t node, size_t moment, size_t group)
{
  return static_cast<double>(global_id) + 0.25 * static_cast<double>(node) +
         0.0078125 * static_cast<double>(group) + 1024.0 * static_cast<double>(moment);
}

/// The datasets of an uncollided flux file, one entry per cell in file order.
struct FileCells
{
  std::vector<std::uint64_t> ids;
  std::vector<std::uint64_t> node_counts;
  std::vector<std::vector<double>> x, y, z;
  std::vector<std::vector<double>> sigma_t;
};

/// The cells of all ranks, gathered on every rank in rank order. Collective.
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
  std::vector<std::uint64_t> all_ids, all_counts;
  std::vector<double> all_x, all_y, all_z, all_sigma_t;
  mpi_comm.all_gather(ids, all_ids);
  mpi_comm.all_gather(counts, all_counts);
  mpi_comm.all_gather(x, all_x);
  mpi_comm.all_gather(y, all_y);
  mpi_comm.all_gather(z, all_z);
  mpi_comm.all_gather(sigma_t, all_sigma_t);

  FileCells cells;
  size_t node = 0;
  for (size_t c = 0; c < all_ids.size(); ++c)
  {
    cells.ids.push_back(all_ids[c]);
    cells.node_counts.push_back(all_counts[c]);
    std::vector<double> cell_x, cell_y, cell_z, cell_sigma_t;
    for (size_t i = 0; i < all_counts[c]; ++i, ++node)
    {
      cell_x.push_back(all_x[node]);
      cell_y.push_back(all_y[node]);
      cell_z.push_back(all_z[node]);
    }
    for (size_t g = 0; g < kNumGroups; ++g)
      cell_sigma_t.push_back(all_sigma_t[c * kNumGroups + g]);
    cells.x.push_back(cell_x);
    cells.y.push_back(cell_y);
    cells.z.push_back(cell_z);
    cells.sigma_t.push_back(cell_sigma_t);
  }
  return cells;
}

/// Puts the cells in an order in which no two cells of a rank are likely to be neighbours in the
/// file: even global ids first, then odd ones, each in decreasing order.
void
Interleave(FileCells& cells)
{
  std::vector<size_t> order(cells.ids.size());
  for (size_t c = 0; c < order.size(); ++c)
    order[c] = c;
  std::sort(order.begin(),
            order.end(),
            [&cells](size_t a, size_t b)
            {
              const auto ka = cells.ids[a] % 2;
              const auto kb = cells.ids[b] % 2;
              return ka != kb ? ka < kb : cells.ids[a] > cells.ids[b];
            });
  FileCells sorted;
  for (const auto c : order)
  {
    sorted.ids.push_back(cells.ids[c]);
    sorted.node_counts.push_back(cells.node_counts[c]);
    sorted.x.push_back(cells.x[c]);
    sorted.y.push_back(cells.y[c]);
    sorted.z.push_back(cells.z[c]);
    sorted.sigma_t.push_back(cells.sigma_t[c]);
  }
  cells = sorted;
}

/// Writes an uncollided flux file of the cells with the flux of FluxValue. Returns whether every
/// dataset and attribute was written. Not collective.
bool
WriteFileLocally(const std::string& file_name,
                 const FileCells& cells,
                 std::uint64_t global_cell_count,
                 std::uint64_t moment_size_change)
{
  const H5FileHandle file(H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  if (file.Id() < 0)
    return false;
  std::vector<double> x, y, z, sigma_t;
  for (size_t c = 0; c < cells.ids.size(); ++c)
  {
    x.insert(x.end(), cells.x[c].begin(), cells.x[c].end());
    y.insert(y.end(), cells.y[c].begin(), cells.y[c].end());
    z.insert(z.end(), cells.z[c].begin(), cells.z[c].end());
    sigma_t.insert(sigma_t.end(), cells.sigma_t[c].begin(), cells.sigma_t[c].end());
  }
  bool written =
    H5WriteDataset1D<std::uint64_t>(file.Id(), "cell ids", cells.ids) and
    H5WriteDataset1D<std::uint64_t>(file.Id(), "cell node counts", cells.node_counts) and
    H5WriteDataset1D<double>(file.Id(), "nodes x", x) and
    H5WriteDataset1D<double>(file.Id(), "nodes y", y) and
    H5WriteDataset1D<double>(file.Id(), "nodes z", z) and
    H5WriteDataset1D<double>(file.Id(), "cell sigma_t", sigma_t);
  const std::vector<std::string> moment_names = {"0,0", "1,-1", "1,0", "1,1"};
  for (size_t m = 0; m < moment_names.size() and written; ++m)
  {
    std::vector<double> values;
    for (size_t c = 0; c < cells.ids.size(); ++c)
      for (size_t i = 0; i < cells.node_counts[c]; ++i)
        for (size_t g = 0; g < kNumGroups; ++g)
          values.push_back(FluxValue(cells.ids[c], i, m, g));
    if (m == moment_names.size() - 1)
      values.resize(values.size() - moment_size_change);
    written = H5WriteDataset1D<double>(file.Id(), moment_names[m], values);
  }
  return written and H5CreateAttribute<unsigned int>(file.Id(), "num groups", kNumGroups) and
         H5CreateAttribute<unsigned int>(file.Id(), "max moment order", 1U) and
         H5CreateAttribute<std::uint64_t>(file.Id(), "global cell count", global_cell_count) and
         H5CreateAttribute<double>(file.Id(), "production", 1.0) and
         H5CreateAttribute<double>(file.Id(), "out-flow", 0.5) and
         H5CreateAttribute<std::uint64_t>(file.Id(), "reflecting boundary count", 0);
}

/// Writes the file on rank 0 and returns, on every rank, whether rank 0 wrote it. Collective.
bool
WriteFile(const std::string& file_name,
          const FileCells& cells,
          std::uint64_t global_cell_count,
          std::uint64_t moment_size_change = 0)
{
  int written = 0;
  if (mpi_comm.rank() == 0)
    written = WriteFileLocally(file_name, cells, global_cell_count, moment_size_change) ? 1 : 0;
  mpi_comm.broadcast(written, 0);
  return written == 1;
}

/// Removes a file on rank 0 when it goes out of scope, after all ranks are done with it. The
/// owner must reach the end of its scope on every rank.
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

/// The name of the file of rank `rank` among the files named after `shared` (see SharedFileName),
/// which every rank can form for every rank.
std::string
RankFileName(const std::string& shared, const int rank)
{
  return shared.substr(0, shared.size() - 3) + "_r" + std::to_string(rank) + ".h5";
}

/// Removes a file of this rank when it goes out of scope. Not collective.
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

/// The message of the exception that `f` throws, or "" when it throws none. The message of an
/// exception other than std::invalid_argument is marked as such. Not collective.
template <typename F>
std::string
ErrorOf(const F& f)
{
  try
  {
    f();
  }
  catch (const std::invalid_argument& error)
  {
    return error.what();
  }
  catch (const std::exception& error)
  {
    return std::string("not an invalid argument: ") + error.what();
  }
  return "";
}

/// Whether `ok` holds on every rank. Collective: a fatal assertion on it is taken by every rank or
/// by none.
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

/// How the uncollided flux file of a rank is made unusable.
enum class Spoiled
{
  /// The file is removed.
  Removed,
  /// The file holds text, which HDF5 cannot open.
  NotHDF5,
  /// The file opens but records one group more than the problem has, which is checked before the
  /// cell count.
  OtherGroupCount,
  /// The file opens but records one cell more than the mesh has, which is checked after the group
  /// count and the moment order.
  OtherCellCount
};

/// Makes the file unusable as `how` says. Returns whether it did. Not collective.
bool
Spoil(const std::string& file_name, const Spoiled how)
{
  switch (how)
  {
    case Spoiled::Removed:
    {
      std::error_code error;
      return std::filesystem::remove(file_name, error);
    }
    case Spoiled::NotHDF5:
    {
      std::ofstream out(file_name, std::ios::trunc);
      out << "not an HDF5 file\n";
      return static_cast<bool>(out);
    }
    case Spoiled::OtherGroupCount:
    {
      const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDWR, H5P_DEFAULT));
      return file.Id() >= 0 and H5Adelete(file.Id(), "num groups") >= 0 and
             H5CreateAttribute<unsigned int>(file.Id(), "num groups", kNumGroups + 1);
    }
    case Spoiled::OtherCellCount:
    {
      const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDWR, H5P_DEFAULT));
      std::uint64_t count = 0;
      return file.Id() >= 0 and
             H5ReadAttribute<std::uint64_t>(file.Id(), "global cell count", count) and
             H5Adelete(file.Id(), "global cell count") >= 0 and
             H5CreateAttribute<std::uint64_t>(file.Id(), "global cell count", count + 1);
    }
  }
  return false;
}

/// The error of a rank whose file `file_name` was made unusable as `how` says.
std::string
Refusal(const std::string& problem_name, const std::string& file_name, const Spoiled how)
{
  if (how == Spoiled::OtherGroupCount)
    return problem_name + ": uncollided flux group count does not match the collided problem.";
  if (how == Spoiled::OtherCellCount)
    return problem_name + ": uncollided flux mesh cell count does not match the collided mesh.";
  return problem_name + ": failed to open uncollided flux file \"" + file_name + "\".";
}

/// Builds the problem with an uncollided flux file of its own on each rank, first with every file
/// intact, which every rank accepts, and then with the files of `failing_ranks` made unusable as
/// `how` says. Each rank reads its file on its own: a failing rank stops at or before the
/// cell-count check of the file, while the other ranks read theirs to the end, so the read can make
/// no MPI calls. Every rank must then raise the same std::invalid_argument, the error of the lowest
/// failing rank, and reach the collective checks that follow. Collective.
void
ExpectEveryRankRefuses(const std::vector<int>& failing_ranks,
                       const Spoiled how,
                       const std::string& stem)
{
  const int rank = mpi_comm.rank();
  const bool failing =
    std::find(failing_ranks.begin(), failing_ranks.end(), rank) != failing_ranks.end();
  const int first_failing_rank = *std::min_element(failing_ranks.begin(), failing_ranks.end());
  const auto problem = MakeProblem();
  const auto cells = GatherCells(*problem);
  const auto global_cell_count = problem->GetGrid()->GetGlobalNumberOfCells();
  const auto shared = SharedFileName(stem);
  const auto own_file = RankFileName(shared, rank);
  const LocalFileRemover remover(own_file);
  ASSERT_TRUE(OnEveryRank(WriteFileLocally(own_file, cells, global_cell_count, 0)));
  const auto intact = ErrorOf([&] { MakeProblem(own_file); });
  ASSERT_TRUE(OnEveryRank(intact.empty())) << "rank " << rank << ": " << intact;

  ASSERT_TRUE(OnEveryRank(not failing or Spoil(own_file, how)));
  const auto error = ErrorOf([&] { MakeProblem(own_file); });
  EXPECT_TRUE(SameOnEveryRank(error)) << "rank " << rank << ": \"" << error << "\"";
  EXPECT_EQ(error,
            "Rank " + std::to_string(first_failing_rank) + ": " +
              Refusal(problem->GetName(), RankFileName(shared, first_failing_rank), how));
}

/**
 * A problem of ProblemParams whose source function can be wrapped, so that a test can act between
 * the reads of the uncollided flux file that a steady-state solve makes: the source function runs
 * only in the transport solve, after the read of the first-collision source and before the read
 * that adds the uncollided flux to the solution.
 */
class SolveHookProblem : public DiscreteOrdinatesProblem
{
public:
  static std::shared_ptr<SolveHookProblem> Create(const ParameterBlock& params)
  {
    return Build(std::shared_ptr<SolveHookProblem>(new SolveHookProblem(
      MakeInputParameters<DiscreteOrdinatesProblem>("DiscreteOrdinatesProblem", params))));
  }

  /// Runs `before` ahead of every call of the source function. Not collective.
  void RunBeforeEachSource(std::function<void()> before)
  {
    auto source = GetActiveSetSourceFunction();
    SetActiveSetSourceFunction(
      [source = std::move(source),
       before = std::move(before)](const LBSGroupset& groupset,
                                   const GroupsetBlockedSpan<double>& q,
                                   const GroupsetBlockedSpan<const double>& phi,
                                   const SourceFlags source_flags)
      {
        before();
        source(groupset, q, phi, source_flags);
      });
  }

private:
  explicit SolveHookProblem(const InputParameters& params) : DiscreteOrdinatesProblem(params) {}
};

/// The steady-state solver of the problem, initialized. Collective.
std::shared_ptr<SteadyStateSourceSolver>
MakeSolver(const std::shared_ptr<DiscreteOrdinatesProblem>& problem)
{
  ParameterBlock params;
  params.AddParameter("problem", std::shared_ptr<Problem>(problem));
  const auto solver = SteadyStateSourceSolver::Create(params);
  solver->Initialize();
  return solver;
}

/// The message of the std::runtime_error that a solve throws, or "" when it throws none. The
/// message of another exception is marked as such. Collective.
std::string
SolveError(SteadyStateSourceSolver& solver)
{
  try
  {
    solver.Execute();
  }
  catch (const std::runtime_error& error)
  {
    return error.what();
  }
  catch (const std::exception& error)
  {
    return std::string("not a runtime error: ") + error.what();
  }
  return "";
}

/// The read of a steady-state solve at which the uncollided flux file of the failing ranks is
/// first unusable.
enum class SolveRead
{
  /// The read of the first-collision source, before the transport solve. The file is spoiled
  /// before the solve.
  FirstCollisionSource,
  /// The read that adds the uncollided flux to the solution after the transport solve. The file
  /// is spoiled during the transport solve.
  AddedUncollidedFlux,
  /// The read of a second solve that removes the uncollided flux added by the first, before the
  /// first-collision source is read. The file is spoiled between the solves.
  RemovedUncollidedFlux
};

/// The file names of a test of the reads of a solve, of this rank and of the lowest failing rank.
struct SolveFiles
{
  std::string own;
  std::string first_failing;
};

/// Builds the problem with an uncollided flux file of its own on each rank, which every rank
/// accepts, and solves it, with the files of `failing_ranks` made unusable as `how` says so that
/// `read` is the first read that fails. Each rank reads its file on its own during the solve, and
/// the solver reports a failure of a read on every rank: every rank must raise the same
/// std::runtime_error, the error of the lowest failing rank, and reach the collective checks that
/// follow. The problem and its solver are returned for further solves. Collective.
void
ExpectEverySolveRefuses(const std::vector<int>& failing_ranks,
                        const Spoiled how,
                        const SolveRead read,
                        const std::string& stem,
                        std::shared_ptr<SolveHookProblem>& problem,
                        std::shared_ptr<SteadyStateSourceSolver>& solver,
                        SolveFiles& files)
{
  const int rank = mpi_comm.rank();
  const bool failing =
    std::find(failing_ranks.begin(), failing_ranks.end(), rank) != failing_ranks.end();
  const int first_failing_rank = *std::min_element(failing_ranks.begin(), failing_ranks.end());
  const auto cells = GatherCells(*MakeProblem());
  const auto shared = SharedFileName(stem);
  files.own = RankFileName(shared, rank);
  files.first_failing = RankFileName(shared, first_failing_rank);
  ASSERT_TRUE(OnEveryRank(WriteFileLocally(files.own, cells, cells.ids.size(), 0)));
  const auto built = ErrorOf([&] { problem = SolveHookProblem::Create(ProblemParams(files.own)); });
  ASSERT_TRUE(OnEveryRank(built.empty())) << "rank " << rank << ": " << built;
  solver = MakeSolver(problem);

  // The transport solve calls the source function on every rank, so a file spoiled at its first
  // call is intact at the read of the first-collision source and unusable at the read after it.
  unsigned int sources = 0;
  bool spoiled = false;
  problem->RunBeforeEachSource(
    [&]
    {
      ++sources;
      if (failing and read == SolveRead::AddedUncollidedFlux and not spoiled)
        spoiled = Spoil(files.own, how);
    });

  if (read == SolveRead::RemovedUncollidedFlux)
  {
    const auto first = SolveError(*solver);
    ASSERT_TRUE(OnEveryRank(first.empty())) << "rank " << rank << ": " << first;
    sources = 0;
  }
  if (read != SolveRead::AddedUncollidedFlux)
  {
    ASSERT_TRUE(OnEveryRank(not failing or Spoil(files.own, how)));
  }
  const auto error = SolveError(*solver);
  EXPECT_TRUE(SameOnEveryRank(error)) << "rank " << rank << ": \"" << error << "\"";
  EXPECT_EQ(error,
            "Rank " + std::to_string(first_failing_rank) + ": " +
              Refusal(problem->GetName(), files.first_failing, how));
  // A read before the transport solve is refused before it starts; the file of a failing rank
  // was spoiled during it otherwise.
  if (read == SolveRead::AddedUncollidedFlux)
    EXPECT_TRUE(OnEveryRank(sources > 0 and spoiled == failing)) << "rank " << rank;
  else
    EXPECT_TRUE(OnEveryRank(sources == 0)) << "rank " << rank << ": " << sources << " sources";
}

/// ExpectEverySolveRefuses with the files removed when the test ends.
void
ExpectEverySolveRefuses(const std::vector<int>& failing_ranks,
                        const Spoiled how,
                        const SolveRead read,
                        const std::string& stem)
{
  std::shared_ptr<SolveHookProblem> problem;
  std::shared_ptr<SteadyStateSourceSolver> solver;
  SolveFiles files;
  ExpectEverySolveRefuses(failing_ranks, how, read, stem, problem, solver, files);
  const LocalFileRemover remover(files.own);
}

} // namespace

/// Every rank reads its own cells, at the positions of the problem's unknowns, from a file whose
/// cells are in an order unrelated to the partition, so a rank's cells are scattered over the
/// file.
TEST(UncollidedFluxReadTest, ReadsLocalCellsInAnyFileOrder)
{
  const auto problem = MakeProblem();
  auto cells = GatherCells(*problem);
  Interleave(cells);
  const auto global_cell_count = problem->GetGrid()->GetGlobalNumberOfCells();
  const auto file_name = SharedFileName("uncollided_read");
  const SharedFileRemover remover(file_name);
  // Every rank has the same result, so all of them stop here together if the write failed.
  ASSERT_TRUE(WriteFile(file_name, cells, global_cell_count));

  // The read takes the cell count of the whole mesh, a reduction, before it opens the file, so
  // every rank must call it. A failure after that is recorded on its rank, and every rank still
  // reaches the barrier of the remover. The moments are passed one node at a time, and each node
  // and moment must be visited once.
  const auto& views = problem->GetCellTransportViews();
  std::vector<double> moments(problem->GetPhiNewLocal().Size(), 0.0);
  std::vector<unsigned int> visits(moments.size() / kNumGroups, 0);
  std::size_t wrong_group_counts = 0;
  const auto visit = [&](const unsigned int moment,
                         const std::uint64_t cell_local_id,
                         const unsigned int node,
                         const std::span<const double> groups)
  {
    if (groups.size() != kNumGroups)
    {
      ++wrong_group_counts;
      return;
    }
    const auto& view = views[cell_local_id];
    ++visits[view.MapDOF(node, moment, 0) / kNumGroups];
    for (unsigned int g = 0; g < kNumGroups; ++g)
      moments[view.MapDOF(node, moment, g)] = groups[g];
  };
  UncollidedFluxData data;
  try
  {
    data = DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name, visit);
  }
  catch (const std::exception& error)
  {
    ADD_FAILURE() << "rank " << mpi_comm.rank() << " failed to read the file: " << error.what();
    return;
  }
  EXPECT_EQ(data.num_groups, kNumGroups);
  EXPECT_EQ(data.max_moment_order, 1U);
  EXPECT_EQ(data.global_cell_count, global_cell_count);
  EXPECT_EQ(data.source_rate, 1.0);
  EXPECT_EQ(data.outflow_rate, 0.5);

  EXPECT_EQ(wrong_group_counts, 0U);
  EXPECT_EQ(std::count_if(visits.begin(), visits.end(), [](unsigned int n) { return n != 1; }), 0);
  const auto& discretization = problem->GetSpatialDiscretization();
  size_t mismatches = 0;
  for (const auto& cell : problem->GetGrid()->GetLocalCells())
    for (size_t i = 0; i < discretization.GetCellNumNodes(*cell); ++i)
      for (size_t m = 0; m < 4; ++m)
        for (size_t g = 0; g < kNumGroups; ++g)
          if (moments[views[cell->local_id].MapDOF(i, m, g)] != FluxValue(cell->global_id, i, m, g))
            ++mismatches;
  EXPECT_EQ(mismatches, 0U);
}

/// Files that do not describe the mesh are rejected: a missing cell, a cell listed twice, a moved
/// node, a cell with too many nodes, and a moment dataset of the wrong size. Each case changes one
/// thing in a file that is first shown to be accepted. Each check runs on the rank that owns the
/// cell, so these cases run on one rank.
TEST(UncollidedFluxReadTest, RejectsInconsistentFiles)
{
  if (mpi_comm.size() != 1)
    GTEST_SKIP() << "The rejections are rank-local, so they are tested on one rank.";

  const auto problem = MakeProblem();
  const auto cells = GatherCells(*problem);
  const auto global_cell_count = problem->GetGrid()->GetGlobalNumberOfCells();
  const auto file_name = TempFileName("uncollided_reject", ".h5");
  const SharedFileRemover remover(file_name);

  ASSERT_TRUE(WriteFile(file_name, cells, global_cell_count));
  ASSERT_NO_THROW(DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name));

  const auto expect_rejected = [&](const FileCells& file_cells, std::uint64_t moment_size_change)
  {
    ASSERT_TRUE(WriteFile(file_name, file_cells, global_cell_count, moment_size_change));
    EXPECT_THROW(DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, file_name),
                 std::invalid_argument);
  };

  // One cell fewer than the mesh.
  auto missing = cells;
  for (auto* entries : {&missing.x, &missing.y, &missing.z, &missing.sigma_t})
    entries->pop_back();
  missing.ids.pop_back();
  missing.node_counts.pop_back();
  expect_rejected(missing, 0);

  // The last cell replaced by a second copy of the first.
  auto duplicate = cells;
  duplicate.ids.back() = duplicate.ids.front();
  expect_rejected(duplicate, 0);

  // A node of one cell moved.
  auto moved = cells;
  moved.x[3][1] += 1.0e-6;
  expect_rejected(moved, 0);

  // A cell with one node more than the mesh gives it, with consistent coordinates and moments.
  auto extra_node = cells;
  ++extra_node.node_counts[3];
  for (auto* entries : {&extra_node.x, &extra_node.y, &extra_node.z})
    (*entries)[3].push_back(0.0);
  expect_rejected(extra_node, 0);

  // The last moment dataset one value short.
  expect_rejected(cells, 1);
}

/// A file missing on the first rank alone is refused on every rank with the error of that rank.
TEST(UncollidedFluxReadTest, EveryRankRefusesAFileMissingOnTheFirstRank)
{
  ExpectEveryRankRefuses({0}, Spoiled::Removed, "uncollided_read_missing_first");
}

/// A file missing on the last rank alone is refused on every rank with the error of that rank.
TEST(UncollidedFluxReadTest, EveryRankRefusesAFileMissingOnTheLastRank)
{
  ExpectEveryRankRefuses({mpi_comm.size() - 1}, Spoiled::Removed, "uncollided_read_missing_last");
}

/// A file missing on every rank is refused on every rank with the error of the first rank.
TEST(UncollidedFluxReadTest, EveryRankRefusesAFileMissingOnEveryRank)
{
  std::vector<int> every_rank(mpi_comm.size());
  std::iota(every_rank.begin(), every_rank.end(), 0);
  ExpectEveryRankRefuses(every_rank, Spoiled::Removed, "uncollided_read_missing_every");
}

/// A file that is not an HDF5 file on the last rank alone is refused on every rank with the error
/// of that rank.
TEST(UncollidedFluxReadTest, EveryRankRefusesAFileThatIsNotHDF5OnTheLastRank)
{
  ExpectEveryRankRefuses({mpi_comm.size() - 1}, Spoiled::NotHDF5, "uncollided_read_text_last");
}

/// A file of another group count on the first rank alone, which that rank opens and refuses before
/// it checks the cell count, is refused on every rank with the error of that rank.
TEST(UncollidedFluxReadTest, EveryRankRefusesAFileOfAnotherGroupCountOnTheFirstRank)
{
  ExpectEveryRankRefuses({0}, Spoiled::OtherGroupCount, "uncollided_read_groups_first");
}

/// A file that records one cell more than the mesh on every odd rank, which those ranks open and
/// refuse at the cell-count check, is refused on every rank with the error of the lowest of them:
/// of rank 1, where ranks 1 and 3 fail on four ranks. On one rank the file of rank 0 is spoiled.
TEST(UncollidedFluxReadTest, EveryRankRefusesAFileOfAnotherCellCountOnTheOddRanks)
{
  std::vector<int> odd_ranks;
  for (int rank = 1; rank < mpi_comm.size(); rank += 2)
    odd_ranks.push_back(rank);
  if (odd_ranks.empty())
    odd_ranks.push_back(0);
  ExpectEveryRankRefuses(odd_ranks, Spoiled::OtherCellCount, "uncollided_read_cells_odd");
}

/// The read given the cell count of the whole mesh checks the count of the file against the given
/// one and makes no MPI calls: each rank reads on its own, in turn, while the others wait at a
/// barrier. With the count of the mesh it reads what the collective read reads; it refuses the
/// file when given one cell more or one fewer, and refuses a file that records one cell more than
/// the mesh.
TEST(UncollidedFluxReadTest, ReadGivenTheGlobalCellCountChecksTheFileAgainstIt)
{
  const auto problem = MakeProblem();
  const auto cells = GatherCells(*problem);
  const auto global_cell_count = problem->GetGrid()->GetGlobalNumberOfCells();
  ASSERT_EQ(global_cell_count, 64U);
  const auto file_name = SharedFileName("uncollided_read_count");
  const auto other_file = SharedFileName("uncollided_read_count_other");
  const SharedFileRemover remover(file_name);
  const SharedFileRemover other_remover(other_file);
  ASSERT_TRUE(WriteFile(file_name, cells, global_cell_count));
  ASSERT_TRUE(WriteFile(other_file, cells, global_cell_count + 1));

  // The flux moments a read visits, at the positions of the problem's unknowns, and the number of
  // visits of each node and moment.
  struct Moments
  {
    std::vector<double> values;
    std::vector<unsigned int> visits;
  };
  const auto& views = problem->GetCellTransportViews();
  const auto num_unknowns = problem->GetPhiNewLocal().Size();
  const auto collect = [&views](Moments& moments)
  {
    return [&views, &moments](const unsigned int moment,
                              const std::uint64_t cell_local_id,
                              const unsigned int node,
                              const std::span<const double> groups)
    {
      const auto& view = views[cell_local_id];
      ++moments.visits.at(view.MapDOF(node, moment, 0) / kNumGroups);
      for (unsigned int g = 0; g < groups.size(); ++g)
        moments.values.at(view.MapDOF(node, moment, g)) = groups[g];
    };
  };
  const auto none_read = [num_unknowns]
  {
    return Moments{std::vector<double>(num_unknowns, 0.0),
                   std::vector<unsigned int>(num_unknowns / kNumGroups, 0)};
  };

  UncollidedFluxData collective;
  auto collective_moments = none_read();
  const auto collective_error = ErrorOf(
    [&]
    {
      collective = DiscreteOrdinatesProblemIO::ReadUncollidedFlux(
        *problem, file_name, collect(collective_moments));
    });
  ASSERT_TRUE(OnEveryRank(collective_error.empty())) << collective_error;
  EXPECT_EQ(std::count_if(collective_moments.visits.begin(),
                          collective_moments.visits.end(),
                          [](const unsigned int n) { return n != 1; }),
            0);

  const auto read = [&](const std::string& name, const size_t count, UncollidedFluxData& data)
  {
    return ErrorOf(
      [&] { data = DiscreteOrdinatesProblemIO::ReadUncollidedFlux(*problem, name, count); });
  };
  const auto refusal =
    problem->GetName() + ": uncollided flux mesh cell count does not match the collided mesh.";
  for (int r = 0; r < mpi_comm.size(); ++r)
  {
    if (mpi_comm.rank() == r)
    {
      UncollidedFluxData data;
      auto moments = none_read();
      EXPECT_EQ(ErrorOf(
                  [&]
                  {
                    data = DiscreteOrdinatesProblemIO::ReadUncollidedFlux(
                      *problem, file_name, global_cell_count, collect(moments));
                  }),
                "");
      EXPECT_EQ(data.global_cell_count, global_cell_count);
      EXPECT_TRUE(moments.visits == collective_moments.visits);
      EXPECT_TRUE(moments.values == collective_moments.values);
      for (const size_t count : {global_cell_count + 1, global_cell_count - 1})
      {
        UncollidedFluxData refused;
        EXPECT_EQ(read(file_name, count, refused), refusal) << "given " << count << " cells";
      }
      UncollidedFluxData other;
      EXPECT_EQ(read(other_file, global_cell_count, other), refusal);
    }
    mpi_comm.barrier();
  }
}

/// A first-collision source file missing on the last rank alone, which that rank cannot read at the
/// start of the solve, is refused on every rank with the error of that rank before the transport
/// solve.
TEST(UncollidedFluxReadTest, EverySolveRefusesAFirstCollisionSourceMissingOnTheLastRank)
{
  ExpectEverySolveRefuses({mpi_comm.size() - 1},
                          Spoiled::Removed,
                          SolveRead::FirstCollisionSource,
                          "uncollided_solve_source_missing_last");
}

/// A first-collision source file that records one cell more than the mesh on every odd rank is
/// refused on every rank with the error of the lowest of them, of rank 0 on one rank.
TEST(UncollidedFluxReadTest, EverySolveRefusesAFirstCollisionSourceOfAnotherCellCountOnTheOddRanks)
{
  std::vector<int> odd_ranks;
  for (int rank = 1; rank < mpi_comm.size(); rank += 2)
    odd_ranks.push_back(rank);
  if (odd_ranks.empty())
    odd_ranks.push_back(0);
  ExpectEverySolveRefuses(odd_ranks,
                          Spoiled::OtherCellCount,
                          SolveRead::FirstCollisionSource,
                          "uncollided_solve_source_cells_odd");
}

/// An uncollided flux file removed on the last rank during the transport solve, which that rank
/// then cannot read to add the uncollided flux to the solution, is refused on every rank with the
/// error of that rank.
TEST(UncollidedFluxReadTest, EverySolveRefusesAnUncollidedFluxMissingOnTheLastRankAfterTheSolve)
{
  ExpectEverySolveRefuses({mpi_comm.size() - 1},
                          Spoiled::Removed,
                          SolveRead::AddedUncollidedFlux,
                          "uncollided_solve_added_missing_last");
}

/// An uncollided flux file overwritten with text on the first rank during the transport solve is
/// refused on every rank with the error of that rank.
TEST(UncollidedFluxReadTest,
     EverySolveRefusesAnUncollidedFluxThatIsNotHDF5OnTheFirstRankAfterTheSolve)
{
  ExpectEverySolveRefuses(
    {0}, Spoiled::NotHDF5, SolveRead::AddedUncollidedFlux, "uncollided_solve_added_text_first");
}

/// After a solve that succeeds, an uncollided flux file of another group count on the last rank,
/// which that rank cannot read to remove the uncollided flux of the first solve from the solution,
/// is refused on every rank with the error of that rank.
TEST(UncollidedFluxReadTest,
     EverySecondSolveRefusesAnUncollidedFluxOfAnotherGroupCountOnTheLastRank)
{
  ExpectEverySolveRefuses({mpi_comm.size() - 1},
                          Spoiled::OtherGroupCount,
                          SolveRead::RemovedUncollidedFlux,
                          "uncollided_solve_removed_groups_last");
}

/// After a solve that succeeds, an uncollided flux file missing on the first rank is refused in
/// the next solve on every rank with the error of that rank.
TEST(UncollidedFluxReadTest, EverySecondSolveRefusesAnUncollidedFluxMissingOnTheFirstRank)
{
  ExpectEverySolveRefuses({0},
                          Spoiled::Removed,
                          SolveRead::RemovedUncollidedFlux,
                          "uncollided_solve_removed_missing_first");
}

/// A read that fails after the transport solve on the last rank leaves the flux moments of that
/// rank marked as not valid, while the other ranks added the uncollided flux. With the file
/// restored, the next solve is refused on every rank with the error of that rank, which names it,
/// before any rank goes on into the transport solve; the other ranks have removed the uncollided
/// flux again, which reads the file, by then.
TEST(UncollidedFluxReadTest, EverySolveAfterAFailedReadOnTheLastRankIsRefused)
{
  const int rank = mpi_comm.rank();
  const int last = mpi_comm.size() - 1;
  std::shared_ptr<SolveHookProblem> problem;
  std::shared_ptr<SteadyStateSourceSolver> solver;
  SolveFiles files;
  ExpectEverySolveRefuses({last},
                          Spoiled::Removed,
                          SolveRead::AddedUncollidedFlux,
                          "uncollided_solve_after_failure",
                          problem,
                          solver,
                          files);
  const LocalFileRemover remover(files.own);
  ASSERT_TRUE(OnEveryRank(problem != nullptr and solver != nullptr));

  const auto cells = GatherCells(*problem);
  ASSERT_TRUE(OnEveryRank(rank != last or WriteFileLocally(files.own, cells, cells.ids.size(), 0)));
  const auto error = SolveError(*solver);
  EXPECT_TRUE(SameOnEveryRank(error)) << "rank " << rank << ": \"" << error << "\"";
  const auto prefix = "Rank " + std::to_string(last) + ": " + problem->GetName() + ": ";
  EXPECT_TRUE(error.starts_with(prefix)) << error;
  EXPECT_NE(error.find("earlier read of the uncollided flux file failed"), std::string::npos)
    << error;
  EXPECT_NE(error.find(" on rank " + std::to_string(last) + ","), std::string::npos) << error;
}
