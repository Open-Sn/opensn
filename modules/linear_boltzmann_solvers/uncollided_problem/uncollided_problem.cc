// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/uncollided_problem/uncollided_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/point_source/point_source.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/math/spatial_discretization/cell_mappings/cell_mapping.h"
#include "framework/math/spatial_weight_function.h"
#include "framework/math/quadratures/quadrature_order.h"
#include "framework/math/quadratures/gausslegendre_quadrature.h"
#include "framework/math/quadratures/angular/legendre_poly/legendrepoly.h"
#include "framework/data_types/allowable_range.h"
#include "framework/logging/log.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/error.h"
#include "framework/utils/timer.h"
#include "framework/utils/utils.h"
#include "framework/utils/hdf_utils.h"
#include "framework/parameters/input_parameters.h"
#include "framework/runtime.h"
#include "caliper/cali.h"
#include <boost/graph/topological_sort.hpp>
#include <cctype>
#include <chrono>
#include <iomanip>
#include <numeric>
#include <optional>
#include <queue>
#include <span>
#include <sstream>
#include <utility>
#include <unordered_map>
#include <unordered_set>
#include <cmath>
#include <exception>
#include <algorithm>
#include <filesystem>
#include <array>
#include <limits>
#include <thread>
#include <vector>

namespace opensn
{
namespace
{

/**
 * Returns true when every vertex of a face lies within relative_tolerance * scale(vertex) of the
 * plane through point normal to the face, scale(vertex) being the larger of min_scale and the
 * distance from point to the vertex. The plane of a planar face is then the plane of the point.
 * The distances are measured from the vertices and not from the face centroid: the centroid, an
 * average of coordinates, rounds off the plane by up to one unit in the last place of the
 * coordinates, which far from the origin is more than the tolerance (1.5e-11 at z = 1e5), while
 * a vertex is exact.
 */
bool
PointInFacePlane(const Mesh& grid,
                 const CellFace& face,
                 const Vector3& point,
                 const double relative_tolerance,
                 const double min_scale)
{
  const Vector3 normal = face.normal.Normalized();
  for (const auto vertex_id : face.vertex_ids)
  {
    const Vector3 to_vertex = grid.GlobalVertex(vertex_id) - point;
    if (std::abs(normal.Dot(to_vertex)) >
        relative_tolerance * std::max(min_scale, to_vertex.Norm()))
      return false;
  }
  return true;
}

/// Shortest edge of a face.
double
ShortestFaceEdge(const Mesh& grid, const CellFace& face)
{
  double min_edge = std::numeric_limits<double>::max();
  const size_t num_vertices = face.vertex_ids.size();
  for (size_t v = 0; v < num_vertices; ++v)
    min_edge = std::min(min_edge,
                        (grid.GlobalVertex(face.vertex_ids[(v + 1) % num_vertices]) -
                         grid.GlobalVertex(face.vertex_ids[v]))
                          .Norm());
  return min_edge;
}

std::string
FormatDuration(const double seconds)
{
  const auto total_seconds = static_cast<uint64_t>(std::max(0.0, seconds));
  const auto hours = total_seconds / 3600;
  const auto minutes = (total_seconds % 3600) / 60;
  const auto remaining_seconds = total_seconds % 60;

  std::ostringstream output;
  output << std::setfill('0') << std::setw(2) << hours << ':' << std::setw(2) << minutes << ':'
         << std::setw(2) << remaining_seconds;
  return output.str();
}

/**
 * Rank zero reports its own projection work. Workers and ranks can finish at different
 * times, so counting a visit must not require a collective.
 */
class ProjectionProgress
{
public:
  ProjectionProgress(const unsigned int interval,
                     const size_t total,
                     const char* phase,
                     const char* unit)
    : interval_(total > 0 and opensn::mpi_comm.rank() == 0 ? interval : 0),
      total_(total),
      phase_(phase),
      unit_(unit),
      next_percent_(interval_)
  {
  }

  void CompleteVisit()
  {
    if (interval_ == 0)
      return;

    const auto completed = completed_.fetch_add(1, std::memory_order_relaxed) + 1;
    const auto percent = static_cast<unsigned int>(100 * completed / total_);
    if (percent < next_percent_.load(std::memory_order_relaxed))
      return;

    // Serialize only reports. A faster worker may have reported a later visit already.
    std::scoped_lock lock(report_mutex_);
    if (percent < next_percent_.load(std::memory_order_relaxed))
      return;

    // A single visit can cross several thresholds. Always report the final visit,
    // even when the interval does not divide 100.
    const auto next = percent == 100 ? 101U : std::min(100U, (percent / interval_ + 1) * interval_);
    next_percent_.store(next, std::memory_order_relaxed);
    const double elapsed = timer_.GetTime() / 1000.0;
    const double remaining =
      elapsed * static_cast<double>(total_ - completed) / static_cast<double>(completed);
    log.Log() << phase_ << " projection progress: " << completed << " / " << total_ << " local "
              << unit_ << " (" << percent << "%), elapsed " << FormatDuration(elapsed) << ", ETA "
              << FormatDuration(remaining);
  }

private:
  const unsigned int interval_;
  const size_t total_;
  const char* phase_;
  const char* unit_;
  std::atomic<size_t> completed_ = 0;
  std::atomic<unsigned int> next_percent_;
  std::mutex report_mutex_;
  Timer timer_;
};

/// Concatenates the values of every rank, in rank order, on rank 0. The other ranks get an empty
/// vector. Collective.
template <typename T>
std::vector<T>
GatherOnRoot(const std::vector<T>& local_values)
{
  if (opensn::mpi_comm.size() == 1)
    return local_values;

  constexpr auto max_count = static_cast<size_t>(std::numeric_limits<int>::max());
  const int num_ranks = opensn::mpi_comm.size();
  // A count that does not fit is reported as -1 so that every rank learns of it.
  const int local_size =
    local_values.size() > max_count ? -1 : static_cast<int>(local_values.size());
  std::vector<int> sizes(num_ranks, 0);
  opensn::mpi_comm.all_gather(local_size, sizes);

  std::vector<int> counts(num_ranks, 0);
  std::vector<int> offsets(num_ranks, 0);
  size_t total_size = 0;
  bool too_large = false;
  for (int rank = 0; rank < num_ranks; ++rank)
  {
    too_large = too_large or sizes[rank] < 0 or total_size > max_count;
    if (too_large)
      break;
    offsets[rank] = static_cast<int>(total_size);
    total_size += static_cast<size_t>(sizes[rank]);
  }
  OpenSnLogicalErrorIf(too_large or total_size > max_count,
                       "The uncollided data of all ranks is too large to gather on one rank.");
  if (opensn::mpi_comm.rank() == 0)
    counts = sizes;

  std::vector<T> global_values;
  opensn::mpi_comm.gather(local_values, global_values, counts, offsets, 0);
  return global_values;
}

/// As above, for a vector the caller no longer needs: on one rank it is returned without a copy,
/// and on several ranks its storage is released once it has been sent. Collective.
template <typename T>
std::vector<T>
GatherOnRoot(std::vector<T>&& local_values)
{
  if (opensn::mpi_comm.size() == 1)
  {
    std::vector<T> values = std::move(local_values);
    return values;
  }
  auto global_values = GatherOnRoot(static_cast<const std::vector<T>&>(local_values));
  std::vector<T>().swap(local_values);
  return global_values;
}

/// Runs work on rank 0. If it throws, every rank throws, so that no rank waits for a rank that
/// has stopped. Collective.
template <typename Work>
void
RunOnRoot(const Work& work)
{
  int failed = 0;
  std::exception_ptr failure;
  if (opensn::mpi_comm.rank() == 0)
  {
    try
    {
      work();
    }
    catch (...)
    {
      failed = 1;
      failure = std::current_exception();
    }
  }
  opensn::mpi_comm.broadcast(failed, 0);
  if (failure)
    std::rethrow_exception(failure);
  OpenSnLogicalErrorIf(failed != 0, "Uncollided generation failed on rank 0.");
}

/**
 * True when every rank writes its own part of the uncollided flux file with MPI-IO: HDF5 is built
 * with it and there are several ranks. Otherwise rank 0 writes the file, with the data of the
 * other ranks gathered there. The file is the same either way.
 */
bool
WritesFileInParallel()
{
#ifdef H5_HAVE_PARALLEL
  return opensn::mpi_comm.size() > 1;
#else
  return false;
#endif
}

/// Raises @p error_message on every rank when @p ok is false on any rank. Collective.
void
RequireOnEveryRank(const bool ok, const std::string& error_message)
{
  int all_ok = ok ? 1 : 0;
  opensn::mpi_comm.all_reduce(all_ok, mpi::op::min<int>());
  OpenSnLogicalErrorIf(all_ok == 0, error_message);
}

/**
 * Creates the uncollided flux file: on every rank, with MPI-IO, when WritesFileInParallel, and
 * otherwise on rank 0 only, the other ranks getting a handle that holds no file. Collective.
 */
H5FileHandle
CreateUncollidedFile(const std::string& file_name, const std::string& error_message)
{
  H5FileHandle file_handle;
#ifdef H5_HAVE_PARALLEL
  if (WritesFileInParallel())
  {
    const H5IdHandle access(H5Pcreate(H5P_FILE_ACCESS), H5Pclose);
    // H5Pset_fapl_mpio duplicates the communicator and H5Fcreate is collective with MPI-IO:
    // the ranks agree before each, so that every rank calls it, or none does.
    RequireOnEveryRank(access.Id() >= 0, error_message);
    RequireOnEveryRank(H5Pset_fapl_mpio(access.Id(), opensn::mpi_comm, MPI_INFO_NULL) >= 0,
                       error_message);
    const hid_t raw_file = H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, access.Id());
    if (raw_file >= 0)
      file_handle = H5FileHandle(raw_file);
    int all_created = raw_file >= 0 ? 1 : 0;
    opensn::mpi_comm.all_reduce(all_created, mpi::op::min<int>());
    OpenSnInvalidArgumentIf(all_created == 0, error_message);
    return file_handle;
  }
#endif
  RunOnRoot(
    [&file_name, &error_message, &file_handle]()
    {
      const auto raw_file = H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
      OpenSnInvalidArgumentIf(raw_file < 0, error_message);
      file_handle = H5FileHandle(raw_file);
    });
  return file_handle;
}

#ifdef H5_HAVE_PARALLEL
/**
 * Writes the values of every rank, in rank order, as the one-dimensional dataset @p name, each
 * rank writing its own part with collective MPI-IO. Returns false on this rank if a step failed.
 * Collective.
 */
template <typename T>
bool
H5WriteRankParts1D(const hid_t file, const std::string& name, std::span<const T> local_values)
{
  const auto local_count = static_cast<std::uint64_t>(local_values.size());
  std::vector<std::uint64_t> counts;
  opensn::mpi_comm.all_gather(local_count, counts);
  const auto rank = static_cast<size_t>(opensn::mpi_comm.rank());
  const std::uint64_t offset = std::accumulate(
    counts.begin(), counts.begin() + static_cast<std::ptrdiff_t>(rank), std::uint64_t{0});
  const std::uint64_t total = std::accumulate(counts.begin(), counts.end(), std::uint64_t{0});

  const hsize_t file_dims[1] = {static_cast<hsize_t>(total)};
  const H5IdHandle file_space(H5Screate_simple(1, file_dims, nullptr), H5Sclose);
  // A rank without values selects nothing but still takes part in the collective write.
  const hsize_t memory_dims[1] = {static_cast<hsize_t>(std::max<std::uint64_t>(local_count, 1))};
  const H5IdHandle memory_space(H5Screate_simple(1, memory_dims, nullptr), H5Sclose);
  const H5IdHandle transfer(H5Pcreate(H5P_DATASET_XFER), H5Pclose);
  // The creation and the write are collective, so the ranks agree before each of them: a rank
  // that failed a local step must not leave the others waiting in the call it skips.
  const auto AllRanksOk = [](const bool local_ok)
  {
    int all_ok = local_ok ? 1 : 0;
    opensn::mpi_comm.all_reduce(all_ok, mpi::op::min<int>());
    return all_ok != 0;
  };
  bool ok = AllRanksOk(file_space.Id() >= 0 and memory_space.Id() >= 0 and transfer.Id() >= 0 and
                       H5Pset_dxpl_mpio(transfer.Id(), H5FD_MPIO_COLLECTIVE) >= 0);
  const H5IdHandle dataset(ok ? H5Dcreate2(file,
                                           name.c_str(),
                                           get_datatype<T>(),
                                           file_space.Id(),
                                           H5P_DEFAULT,
                                           H5P_DEFAULT,
                                           H5P_DEFAULT)
                              : H5I_INVALID_HID,
                           H5Dclose);
  ok = ok and dataset.Id() >= 0;
  if (ok and local_count > 0)
  {
    const hsize_t start[1] = {static_cast<hsize_t>(offset)};
    const hsize_t count[1] = {static_cast<hsize_t>(local_count)};
    ok = H5Sselect_hyperslab(file_space.Id(), H5S_SELECT_SET, start, nullptr, count, nullptr) >= 0;
  }
  else if (ok)
    ok = H5Sselect_none(file_space.Id()) >= 0 and H5Sselect_none(memory_space.Id()) >= 0;
  const T placeholder{};
  const T* buffer = local_values.empty() ? &placeholder : local_values.data();
  if (AllRanksOk(ok))
    ok = H5Dwrite(dataset.Id(),
                  get_datatype<T>(),
                  memory_space.Id(),
                  file_space.Id(),
                  transfer.Id(),
                  buffer) >= 0;
  return ok;
}
#endif

/**
 * Writes the values of every rank, in rank order, as the one-dimensional dataset @p name of the
 * uncollided flux file (see WritesFileInParallel). On one rank the values are written as they
 * are; with rank 0 writing, it gathers them. Raises @p error_message on every rank on failure.
 * Collective.
 */
template <typename T>
void
WriteRankData(const hid_t file,
              const std::string& name,
              const std::vector<T>& local_values,
              const std::string& error_message)
{
  if (opensn::mpi_comm.size() == 1)
  {
    OpenSnLogicalErrorIf(not H5WriteDataset1D<T>(file, name, local_values), error_message);
    return;
  }
#ifdef H5_HAVE_PARALLEL
  if (WritesFileInParallel())
  {
    RequireOnEveryRank(H5WriteRankParts1D<T>(file, name, local_values), error_message);
    return;
  }
#endif
  const auto gathered = GatherOnRoot(local_values);
  RunOnRoot(
    [file, &name, &gathered, &error_message]()
    { OpenSnLogicalErrorIf(not H5WriteDataset1D<T>(file, name, gathered), error_message); });
}

/// As above, for values the caller no longer needs: their storage is released once written, or
/// once sent to rank 0.
template <typename T>
void
WriteRankData(const hid_t file,
              const std::string& name,
              std::vector<T>&& local_values,
              const std::string& error_message)
{
  if (opensn::mpi_comm.size() == 1 or WritesFileInParallel())
  {
    WriteRankData(file, name, static_cast<const std::vector<T>&>(local_values), error_message);
    std::vector<T>().swap(local_values);
    return;
  }
  const auto gathered = GatherOnRoot(std::move(local_values));
  RunOnRoot(
    [file, &name, &gathered, &error_message]()
    { OpenSnLogicalErrorIf(not H5WriteDataset1D<T>(file, name, gathered), error_message); });
}

/// As above, for values held in a span, such as a block of a flux-moment vector. On one rank and
/// with every rank writing its part they are written without a copy; when rank 0 writes the file,
/// each rank copies its part to send it.
template <typename T>
void
WriteRankData(const hid_t file,
              const std::string& name,
              std::span<const T> local_values,
              const std::string& error_message)
{
  if (opensn::mpi_comm.size() == 1)
  {
    hsize_t dims[1] = {static_cast<hsize_t>(local_values.size())};
    const H5IdHandle space(H5Screate_simple(1, dims, nullptr), H5Sclose);
    const H5IdHandle dataset(space.Id() >= 0 ? H5Dcreate2(file,
                                                          name.c_str(),
                                                          get_datatype<T>(),
                                                          space.Id(),
                                                          H5P_DEFAULT,
                                                          H5P_DEFAULT,
                                                          H5P_DEFAULT)
                                             : H5I_INVALID_HID,
                             H5Dclose);
    OpenSnLogicalErrorIf(
      dataset.Id() < 0 or
        (not local_values.empty() and
         H5Dwrite(
           dataset.Id(), get_datatype<T>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, local_values.data()) <
           0),
      error_message);
    return;
  }
#ifdef H5_HAVE_PARALLEL
  if (WritesFileInParallel())
  {
    RequireOnEveryRank(H5WriteRankParts1D<T>(file, name, local_values), error_message);
    return;
  }
#endif
  WriteRankData(
    file, name, std::vector<T>(local_values.begin(), local_values.end()), error_message);
}

/**
 * Writes the scalar attribute @p name of the uncollided flux file. @p value must be the same on
 * every rank. Raises @p error_message on every rank on failure. Collective.
 */
template <typename T>
void
WriteFileAttribute(const hid_t file,
                   const std::string& name,
                   const T& value,
                   const std::string& error_message)
{
  if (WritesFileInParallel())
  {
    RequireOnEveryRank(H5CreateAttribute<T>(file, name, value), error_message);
    return;
  }
  RunOnRoot([file, &name, &value, &error_message]()
            { OpenSnLogicalErrorIf(not H5CreateAttribute<T>(file, name, value), error_message); });
}

/**
 * Writes the one-dimensional dataset @p name of the uncollided flux file. @p values must be the
 * same on every rank: rank 0 writes them. Raises @p error_message on every rank on failure.
 * Collective.
 */
template <typename T>
void
WriteFileDataset(const hid_t file,
                 const std::string& name,
                 const std::vector<T>& values,
                 const std::string& error_message)
{
  if (WritesFileInParallel())
  {
    const std::vector<T> none;
    WriteRankData(file, name, opensn::mpi_comm.rank() == 0 ? values : none, error_message);
    return;
  }
  RunOnRoot([file, &name, &values, &error_message]()
            { OpenSnLogicalErrorIf(not H5WriteDataset1D<T>(file, name, values), error_message); });
}

/**
 * Runs rank-local work, which makes no MPI call. On several ranks, a failure on one rank is raised
 * on every rank (see RunWithCollectiveErrors), so that no rank waits for it in the next
 * collective. On one rank the work runs as it is and its exception keeps its type. Collective.
 */
template <typename Work>
void
RunOnEveryRank(const Work& work)
{
  if (opensn::mpi_comm.size() == 1)
    work();
  else
    RunWithCollectiveErrors(work);
}

/**
 * Worker threads that are joined when the object goes out of scope. If launching a later thread
 * throws, the threads already launched are joined before the exception propagates, rather than
 * destroyed while joinable, which would terminate the program.
 */
class WorkerThreads
{
public:
  explicit WorkerThreads(const size_t capacity) { threads_.reserve(capacity); }
  ~WorkerThreads() { JoinAll(); }
  WorkerThreads(const WorkerThreads&) = delete;
  WorkerThreads& operator=(const WorkerThreads&) = delete;

  template <typename Function>
  void Launch(Function&& function, const size_t thread_id)
  {
    threads_.emplace_back(std::forward<Function>(function), thread_id);
  }

  void JoinAll()
  {
    for (auto& thread : threads_)
      if (thread.joinable())
        thread.join();
  }

private:
  std::vector<std::thread> threads_;
};

/**
 * Runs work(thread_id) for thread_id = 0, ..., count - 1, with the calling thread as thread 0, and
 * rethrows the first exception of any thread after all of them have joined.
 */
template <typename Work>
void
RunOnThreads(const size_t count, const Work& work)
{
  std::exception_ptr worker_exception;
  std::mutex exception_mutex;
  const auto guarded = [&](const size_t thread_id)
  {
    try
    {
      work(thread_id);
    }
    catch (...)
    {
      std::scoped_lock lock(exception_mutex);
      if (not worker_exception)
        worker_exception = std::current_exception();
    }
  };
  {
    WorkerThreads workers(count > 0 ? count - 1 : 0);
    for (size_t thread_id = 1; thread_id < count; ++thread_id)
      workers.Launch(guarded, thread_id);
    guarded(0);
    workers.JoinAll();
  }
  if (worker_exception)
    std::rethrow_exception(worker_exception);
}

/// Bulk cells per chunk of the bulk sweep, which bounds the stored integrals (see SweepBulkRegion).
constexpr size_t bulk_sweep_chunk_cells = 16384;

/// Outflow faces per chunk of the balance outflow sum, which bounds the stored surface data.
constexpr size_t outflow_chunk_faces = 16384;

} // namespace

InputParameters
UncollidedProblem::GetInputParameters()
{
  InputParameters params = LBSProblem::GetInputParameters();

  params.ChangeExistingParamToOptional("name", "UncollidedProblem");

  params.AddOptionalParameterArray(
    "boundary_conditions",
    {},
    "Vacuum or reflecting boundary conditions. Reflecting boundaries must be planar, mutually "
    "orthogonal symmetry planes without an opposing reflecting plane.");
  // Each "boundary_conditions" entry follows the "BoundaryOptionsBlock" parameter-block schema.

  params.AddOptionalParameterArray(
    "near_source", {}, "List of near-source logical volumes, one for each point source.");

  params.AddOptionalParameter(
    "scattering_order", 0, "The scattering order of the collided flux problem.");

  params.AddOptionalParameter(
    "exact_near_source_leakage",
    false,
    "Integrate the face leakages and volume integrals of the near-source cells that share a "
    "vertex with a point source's cell exactly over direction, instead of with spatial "
    "quadrature. This improves accuracy when a source lies close to an edge or vertex of its "
    "cell, at the cost of additional ray tracing.");

  params.AddOptionalParameterArray(
    "volumetric_source_directions",
    std::vector<unsigned int>{32, 64, 16, 32},
    "Numbers of directions of the angular quadrature of the volumetric sources, as [polar, "
    "azimuthal] near or inside the bounding sphere of the emitting cells (the whole sphere of "
    "directions), then [polar, azimuthal] farther away (the cone that holds the bounding "
    "sphere). The polar numbers are between 1 and 1024 and the azimuthal numbers between 1 and "
    "4096.");

  params.AddOptionalParameter(
    "ray_tracer",
    "cell_walk",
    "How the optical depth between a point and a source is computed. \"cell_walk\" follows the "
    "path from cell to cell. \"material_hull\" intersects the path only with the faces across "
    "which the material changes and with the domain boundary, so its cost does not grow with "
    "the number of cells along the path. Both give the same optical depth to round-off.");
  params.ConstrainParameterRange("ray_tracer",
                                 AllowableRangeList::New({"cell_walk", "material_hull"}));

  params.AddOptionalParameter(
    "method",
    "sweep",
    "How the cells outside the near-source regions are treated. \"sweep\" solves the "
    "advection-removal equation of the uncollided flux in them with a sweep from the source "
    "outward. \"ray_trace\" has no such cells: every cell is ray traced and corrected for "
    "conservation, as the near-source cells are, and \"near_source\" is not used.");
  params.ConstrainParameterRange("method", AllowableRangeList::New({"sweep", "ray_trace"}));

  params.AddOptionalParameter(
    "conservation_correction",
    true,
    "Scale the flux and the outgoing leakage of each ray-traced cell so that the cell balances "
    "what enters it, from the source outward (Woodsford et al., 2026, Eqs. 24-25). When false, "
    "which requires method = \"ray_trace\", each cell keeps the flux projected from its ray-"
    "traced values: no balance is enforced, the reported balance does not close, and no cell is "
    "affected by the leakage of the cells upwind of it.");

  params.AddOptionalParameter(
    "hull_tracer_backend",
    "bvh",
    "Implementation of the material-hull ray tracer. \"bvh\" uses a bounding volume hierarchy. "
    "\"brute_force\" tests every triangle of the hull and is meant for verification.");
  params.ConstrainParameterRange("hull_tracer_backend",
                                 AllowableRangeList::New({"bvh", "brute_force"}));

  params.AddOptionalParameter(
    "hull_tracer_leaf_size",
    4,
    "Largest number of triangles in a leaf of the bounding volume hierarchy of "
    "hull_tracer_backend = \"bvh\". Smaller leaves trade segment-triangle tests for "
    "segment-box tests.");
  params.ConstrainParameterRange("hull_tracer_leaf_size", AllowableRangeLowHighLimit::New(1, 64));

  params.AddOptionalParameter(
    "hull_tracer_search",
    "auto",
    "How the material-hull ray tracer finds the triangles a path can cross. \"segment\" searches "
    "the hull for every path. \"cell_shaft\" searches it once for all the paths from a cell to "
    "a source and tests each path against the triangles found. \"source_directions\" bins "
    "the triangles by direction seen from each source, and a path tests the triangles of its "
    "direction. \"auto\" is \"source_directions\" with method = \"ray_trace\", where every cell "
    "is ray traced, and \"segment\" with method = \"sweep\", where the near-source cells can be "
    "too few to repay the table of directions of each source. The crossings are the same, and "
    "so are the results, to round-off with the images of several sources. The paths to the "
    "images of a source in reflecting boundaries are traced from every cell with either "
    "method, so with \"auto\" they use \"source_directions\"; with \"cell_shaft\" they use "
    "\"segment\".");
  params.ConstrainParameterRange(
    "hull_tracer_search",
    AllowableRangeList::New({"auto", "segment", "cell_shaft", "source_directions"}));

  params.AddOptionalParameter(
    "hull_tracer_direction_bins",
    128,
    "Number of bins along each side of the six faces of the direction grid of "
    "hull_tracer_search = \"source_directions\".");
  params.ConstrainParameterRange("hull_tracer_direction_bins",
                                 AllowableRangeLowHighLimit::New(1, 4096));

  params.AddOptionalParameter(
    "hull_tracer_statistics",
    false,
    "Report the work of the material-hull ray tracer: the number of paths, of segment-box and "
    "segment-triangle tests and of crossings, and the time spent searching the hull. The "
    "timing adds two clock readings per path.");

  return params;
}

std::shared_ptr<UncollidedProblem>
UncollidedProblem::Create(const ParameterBlock& params)
{
  return Build(std::shared_ptr<UncollidedProblem>(
    new UncollidedProblem(MakeInputParameters<UncollidedProblem>("UncollidedProblem", params))));
}

void
UncollidedProblem::CheckConfigurationErrors(std::vector<std::string>& errors) const
{
  LBSProblem::CheckConfigurationErrors(errors);

  const bool supports_several_ranks =
    ray_trace_all_cells_ and ray_tracer_type_ == RayTracerType::MATERIAL_HULL;
  if (opensn::mpi_comm.size() != 1 and not supports_several_ranks)
    errors.emplace_back("uncollided flux generation must run with exactly one MPI rank, unless "
                        "every cell is ray traced with the material-hull ray tracer (method = "
                        "\"ray_trace\" and ray_tracer = \"material_hull\").");
  if (grid_->GetDimension() != 3)
    errors.emplace_back("only three-dimensional meshes are supported.");
  if (grid_->GetCoordinateSystem() != CoordinateSystemType::CARTESIAN)
    errors.emplace_back("only Cartesian meshes are supported.");
  // A volumetric source is ray traced from every quadrature point, through the hull, so that its
  // emission changes only where a ray crosses a hull triangle: it must be given by blocks.
  if (not GetVolumetricSources().empty() and
      (not ray_trace_all_cells_ or ray_tracer_type_ != RayTracerType::MATERIAL_HULL))
    errors.emplace_back("volumetric sources require method = \"ray_trace\" and ray_tracer = "
                        "\"material_hull\".");
  for (size_t i = 0; i < GetVolumetricSources().size(); ++i)
  {
    const auto& source = GetVolumetricSources()[i];
    // Uncollided generation is steady, so a source that is on only part of the time has no
    // single emission to ray trace.
    if (source->GetLogicalVolume() or source->GetBlockIDs().empty() or source->HasFunction() or
        source->GetStrength().empty() or source->HasTimeWindow())
      errors.emplace_back("volumetric source " + std::to_string(i) +
                          " must be given by block_ids and group_strength only, without a "
                          "logical volume, a function, or a start or end time.");
  }
  // The same holds for a point source: the generator traces its group strengths, which a source
  // given by a strength function does not have.
  for (size_t i = 0; i < GetPointSources().size(); ++i)
  {
    const auto& source = GetPointSources()[i];
    if (source->GetStrength().empty() or source->HasTimeWindow())
      errors.emplace_back("point source " + std::to_string(i) +
                          " must be given by strength only, without a strength_function or a "
                          "start or end time: uncollided generation is steady.");
  }
  if (GetPointSources().empty() and GetVolumetricSources().empty())
    errors.emplace_back("at least one point source or volumetric source is required.");
  // The near-source list is indexed one-to-one with the point-source list.
  const auto planes = ComputeReflectionPlanes(errors);
  // A source on a reflecting plane coincides with its image across that plane: it has no image
  // there and emits half of its strength into the domain. A source a little off the plane is
  // located on the boundary face by the mesh, which would count the half emitted across the
  // face as leakage, while its image would be traced as well: the result would jump by a factor
  // of 2 across this band, so the band is rejected. Its width is the tolerance of
  // Mesh::CheckPointInsideCellFace.
  constexpr double point_in_face_tolerance = 1.0e-6;
  for (size_t i = 0; i < GetPointSources().size(); ++i)
    for (const auto& plane : planes)
    {
      const Vector3& location = GetPointSources()[i]->GetLocation();
      const double distance = std::abs(PlaneDistance(plane, location));
      if (not IsOnPlane(plane, location) and distance <= point_in_face_tolerance)
      {
        std::ostringstream message;
        message << "point source " << i << " lies " << std::scientific << std::setprecision(3)
                << distance << " from the reflecting boundary with id " << plane.boundary_id
                << ": place it on the plane, or farther than " << point_in_face_tolerance
                << " from it.";
        errors.emplace_back(message.str());
      }
    }
  // The bulk sweep takes the corrected leakage of the near-source cells as its inflow and
  // balances every swept cell against it; it has no uncorrected counterpart.
  if (not conservation_correction_ and not ray_trace_all_cells_)
    errors.emplace_back("conservation_correction = false requires method = \"ray_trace\": with "
                        "method = \"sweep\" the corrected leakage of the near-source cells is "
                        "the inflow of the swept cells.");
  if (ray_trace_all_cells_)
  {
    // Every cell is ray traced, so no region is needed.
    if (not near_source_logvols_.empty())
      errors.emplace_back("near-source logical volumes are not used with method = "
                          "\"ray_trace\", which ray traces every cell.");
  }
  else if (near_source_logvols_.size() != GetPointSources().size())
    errors.emplace_back(
      "the number of near-source logical volumes must match the number of point sources.");
  else
    for (size_t i = 0; i < near_source_logvols_.size(); ++i)
      if (near_source_logvols_[i] and
          not near_source_logvols_[i]->Inside(GetPointSources()[i]->GetLocation()))
        errors.emplace_back("point source " + std::to_string(i) +
                            " lies outside its near-source logical volume.");

  // Point sources are located in the mesh when the problem is built. A source that belongs to
  // several cells is supported on the domain boundary, where each cell receives the part of
  // the source emitted into the solid angle it subtends and the rest leaves the domain.
  if (discretization_)
    for (const auto& point_source : GetPointSources())
      if (point_source->GetNumGlobalSubscribers() != 1 and not IsOnDomainBoundary(*point_source))
      {
        errors.emplace_back("point sources on a face, edge, or vertex shared by more than one "
                            "cell are not currently supported for uncollided generation, "
                            "except on the domain boundary.");
        break;
      }
}

bool
UncollidedProblem::IsOnDomainBoundary(const PointSource& point_source) const
{
  // The source is on the boundary when it lies on a boundary face of one of its cells, which
  // can be on any rank. CheckPointInsideCellFace accepts points up to 1e-6 off the face, which
  // would admit a source shared by cells inside the domain near the boundary, so the source must
  // also lie in the plane of the face to round-off, measured from its vertices as
  // SubtendedAngleFraction measures it (PointInFacePlane).
  const Vector3& location = point_source.GetLocation();
  int on_boundary = 0;
  for (const auto& subscriber : point_source.GetSubscribers())
  {
    const Cell& cell = grid_->GetLocalCell(subscriber.cell_local_id);
    for (size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      if (face.has_neighbor or not grid_->CheckPointInsideCellFace(cell, f, location))
        continue;
      if (PointInFacePlane(*grid_, face, location, 1.0e-12, ShortestFaceEdge(*grid_, face)))
        on_boundary = 1;
    }
  }
  opensn::mpi_comm.all_reduce(on_boundary, mpi::op::max<int>());
  return on_boundary != 0;
}

UncollidedProblem::HullSearch
UncollidedProblem::ResolveHullSearch(const std::string& search, const std::string& method)
{
  if (search == "segment")
    return HullSearch::SEGMENT;
  if (search == "cell_shaft")
    return HullSearch::CELL_SHAFT;
  if (search == "source_directions")
    return HullSearch::SOURCE_DIRECTIONS;
  // "auto": the table of directions of a source is repaid when every cell is traced to it.
  return method == "ray_trace" ? HullSearch::SOURCE_DIRECTIONS : HullSearch::SEGMENT;
}

UncollidedProblem::UncollidedProblem(const InputParameters& params)
  : LBSProblem(params),
    ray_tracer_type_(params.GetParamValue<std::string>("ray_tracer") == "material_hull"
                       ? RayTracerType::MATERIAL_HULL
                       : RayTracerType::CELL_WALK),
    hull_tracer_backend_(params.GetParamValue<std::string>("hull_tracer_backend")),
    ray_trace_all_cells_(params.GetParamValue<std::string>("method") == "ray_trace"),
    hull_search_(ResolveHullSearch(params.GetParamValue<std::string>("hull_tracer_search"),
                                   params.GetParamValue<std::string>("method"))),
    hull_image_search_(
      ResolveHullSearch(params.GetParamValue<std::string>("hull_tracer_search"), "ray_trace")),
    hull_direction_bins_(params.GetParamValue<unsigned int>("hull_tracer_direction_bins")),
    hull_leaf_size_(params.GetParamValue<unsigned int>("hull_tracer_leaf_size")),
    hull_tracer_statistics_(params.GetParamValue<bool>("hull_tracer_statistics")),
    ell_max_(params.GetParamValue<size_t>("scattering_order")),
    exact_near_source_leakage_(params.GetParamValue<bool>("exact_near_source_leakage")),
    conservation_correction_(params.GetParamValue<bool>("conservation_correction"))
{
  num_moments_ = 1;

  // The candidates of a cell are collected in the hull, not in the hull unfolded across the
  // reflecting planes, so the paths to image sources use "segment" instead of "cell_shaft".
  if (hull_image_search_ == HullSearch::CELL_SHAFT)
    hull_image_search_ = HullSearch::SEGMENT;

  // The roots of the Gauss-Legendre polar quadrature are searched on a grid that becomes ten
  // times finer above 768 and again above 2056 points: past 1024 points the search takes
  // seconds, and minutes at 4096, on every rank.
  const auto directions = params.GetParamVectorValue<unsigned int>("volumetric_source_directions");
  OpenSnInvalidArgumentIf(directions.size() != 4 or directions[0] == 0 or directions[0] > 1024 or
                            directions[1] == 0 or directions[1] > 4096 or directions[2] == 0 or
                            directions[2] > 1024 or directions[3] == 0 or directions[3] > 4096,
                          GetName() + ": volumetric_source_directions must hold four numbers, "
                                      "[polar, azimuthal, polar, azimuthal], with polar numbers "
                                      "between 1 and 1024 and azimuthal numbers between 1 and "
                                      "4096.");
  volumetric_near_directions_ = {directions[0], directions[1]};
  volumetric_far_directions_ = {directions[2], directions[3]};

  const auto& near_source_param = params.GetParam("near_source");
  near_source_param.RequireBlockTypeIs(ParameterBlockType::ARRAY);
  for (const auto& log_vol : near_source_param)
    near_source_logvols_.push_back(log_vol.GetValue<std::shared_ptr<LogicalVolume>>());

  // ComputeReflectionPlanes() interprets the boundary conditions.
  const auto& boundary_conditions = params.GetParam("boundary_conditions");
  boundary_conditions.RequireBlockTypeIs(ParameterBlockType::ARRAY);
  for (const auto& boundary : boundary_conditions)
    boundary_conditions_.emplace_back(boundary.GetParamValue<std::string>("name"),
                                      boundary.GetParamValue<std::string>("type"));
}

void
UncollidedProblem::InitializeSpatialDiscretization()
{
  CALI_CXX_MARK_SCOPE("InitializeSpatialDiscretization");

  log.Log() << "Initializing spatial discretization\n";
  discretization_ = PieceWiseLinearDiscontinuous::New(grid_, QuadratureOrder::FOURTH);

  ComputeUnitIntegrals();

  // Per-cell bounding-box diagonals, which scale geometric tolerances.
  cell_sizes_.resize(grid_->GetLocalCellCount());
  for (const auto& cell : grid_->GetLocalCells())
  {
    const auto& v0 = grid_->GlobalVertex(cell->vertex_ids.front());
    double xmin = v0.x, xmax = v0.x;
    double ymin = v0.y, ymax = v0.y;
    double zmin = v0.z, zmax = v0.z;
    for (const auto vid : cell->vertex_ids)
    {
      const auto& v = grid_->GlobalVertex(vid);
      xmin = std::min(xmin, v.x);
      xmax = std::max(xmax, v.x);
      ymin = std::min(ymin, v.y);
      ymax = std::max(ymax, v.y);
      zmin = std::min(zmin, v.z);
      zmax = std::max(zmax, v.z);
    }
    cell_sizes_[cell->local_id] =
      std::max((Vector3(xmax, ymax, zmax) - Vector3(xmin, ymin, zmin)).Norm(), 1.0);
  }

  // Detect non-convex cells so the correct TraceRay path is selected.
  // For each face (outward normal n), every off-face vertex v of a convex cell satisfies
  // dot(n, v - v0) <= 0. Standard hex/tet meshes are fully convex.
  const auto& local_cells = grid_->GetLocalCells();
  all_cells_convex_ = std::all_of(
    local_cells.begin(), local_cells.end(), [this](const auto& cell) { return IsConvex(*cell); });
  if (not all_cells_convex_)
    log.Log() << "Non-convex cells detected; concavity checks enabled globally";

  // Only the cell walk traces paths from cell to cell. The material-hull ray tracer never asks
  // which cell a path is in, so it neither builds this tracer nor depends on the cells it accepts.
  if (ray_tracer_type_ == RayTracerType::CELL_WALK)
    mesh_segment_tracer_ = std::make_unique<MeshSegmentTracer>(*grid_);
}

std::vector<UncollidedProblem::ReflectionPlane>
UncollidedProblem::ComputeReflectionPlanes(std::vector<std::string>& errors) const
{
  constexpr double tolerance = 1.0e-12;
  std::vector<ReflectionPlane> planes;
  for (const auto& [name, type] : boundary_conditions_)
  {
    if (type != "vacuum" and type != "reflecting")
    {
      errors.emplace_back("uncollided transport supports only vacuum and reflecting boundary "
                          "conditions.");
      continue;
    }
    if (type == "vacuum")
      continue;

    const auto boundary_it = grid_->GetBoundaryNameMap().find(name);
    if (boundary_it == grid_->GetBoundaryNameMap().end())
    {
      errors.emplace_back("boundary name \"" + name + "\" was not found.");
      continue;
    }
    const auto boundary_id = boundary_it->second;

    bool found_face = false;
    bool planar = true;
    Vector3 normal;
    double offset = 0.0;
    double min_edge = std::numeric_limits<double>::max();
    for (const auto& cell : grid_->GetLocalCells())
      for (const auto& face : cell->faces)
        if (not face.has_neighbor and face.neighbor_id == boundary_id)
        {
          const size_t num_vertices = face.vertex_ids.size();
          for (size_t v = 0; v < num_vertices; ++v)
            min_edge = std::min(min_edge,
                                (grid_->GlobalVertex(face.vertex_ids[(v + 1) % num_vertices]) -
                                 grid_->GlobalVertex(face.vertex_ids[v]))
                                  .Norm());
          if (not found_face)
          {
            normal = face.normal.Normalized();
            offset = normal.Dot(face.centroid);
            found_face = true;
          }
          else if (std::abs(normal.Dot(face.normal.Normalized()) - 1.0) > tolerance or
                   std::abs(normal.Dot(face.centroid) - offset) > tolerance)
            planar = false;
        }

    if (opensn::mpi_comm.size() > 1)
    {
      // The faces of a boundary can be on any rank. The first rank that has some sets the
      // plane, and the planes of the other ranks are compared with it.
      const int num_ranks = opensn::mpi_comm.size();
      constexpr int num_values = 7;
      const std::vector<double> local_plane = {
        found_face ? 1.0 : 0.0, planar ? 1.0 : 0.0, normal.x, normal.y, normal.z, offset, min_edge};
      std::vector<int> counts(num_ranks, num_values);
      std::vector<int> offsets(num_ranks, 0);
      for (int rank = 0; rank < num_ranks; ++rank)
        offsets[rank] = rank * num_values;
      std::vector<double> planes_of_ranks(static_cast<size_t>(num_ranks) * num_values);
      opensn::mpi_comm.all_gather(local_plane, planes_of_ranks, counts, offsets);

      found_face = false;
      planar = true;
      for (int rank = 0; rank < num_ranks; ++rank)
      {
        const double* plane = &planes_of_ranks[static_cast<size_t>(rank) * num_values];
        if (plane[0] == 0.0)
          continue;
        min_edge = std::min(min_edge, plane[6]);
        const Vector3 rank_normal(plane[2], plane[3], plane[4]);
        if (not found_face)
        {
          normal = rank_normal;
          offset = plane[5];
          found_face = true;
        }
        else if (std::abs(normal.Dot(rank_normal) - 1.0) > tolerance or
                 std::abs(plane[5] - offset) > tolerance)
          planar = false;
        if (plane[1] == 0.0)
          planar = false;
      }
    }

    if (not found_face)
    {
      errors.emplace_back("reflecting boundary \"" + name + "\" has no faces.");
      continue;
    }
    if (not planar)
    {
      errors.emplace_back("reflecting boundary \"" + name + "\" is not planar.");
      continue;
    }

    // The images and the folded paths assume that the plane bounds the whole mesh: a path that
    // crosses the plane is folded back to the domain side, so a cell beyond the plane would be
    // traced with the materials of its mirror image. The mesh must lie on the domain side of
    // the plane, as on a face of its bounding box. The distances are measured from the
    // outermost vertex of the boundary, which then becomes the offset of the plane, rather than
    // from the offset taken above from a face centroid: an average of coordinates far from the
    // origin can round off the plane by more than the tolerance, while a vertex of the plane
    // gives the same value as the others to round-off of its own coordinates, exactly so on a
    // plane normal to an axis. The vertex offset also places a source given on the plane
    // exactly on it.
    constexpr double lowest = std::numeric_limits<double>::lowest();
    std::array<double, 2> extremes = {lowest, lowest}; // boundary vertices, all vertices
    for (const auto& cell : grid_->GetLocalCells())
    {
      for (const auto vertex_id : cell->vertex_ids)
        extremes[1] = std::max(extremes[1], normal.Dot(grid_->GlobalVertex(vertex_id)));
      for (const auto& face : cell->faces)
        if (not face.has_neighbor and face.neighbor_id == boundary_id)
          for (const auto vertex_id : face.vertex_ids)
            extremes[0] = std::max(extremes[0], normal.Dot(grid_->GlobalVertex(vertex_id)));
    }
    if (opensn::mpi_comm.size() > 1)
    {
      std::array<double, 2> local_extremes = extremes;
      opensn::mpi_comm.all_reduce(
        local_extremes.data(), 2, extremes.data(), mpi::op::max<double>());
    }
    const double extent_tolerance = std::max(tolerance, 1.0e-8 * min_edge);
    const double beyond = extremes[1] - extremes[0];
    if (beyond > extent_tolerance)
    {
      std::ostringstream message;
      message << "reflecting boundary \"" << name << "\" is not a symmetry plane: the mesh "
              << "extends " << std::scientific << std::setprecision(3) << beyond
              << " beyond its plane. A reflecting boundary must bound the whole mesh.";
      errors.emplace_back(message.str());
      continue;
    }

    // The image across the plane reflects the whole plane, so every boundary face in it must be
    // reflecting: a face of another boundary in the plane, vacuum for instance, would receive
    // the flux of the image.
    int other_faces_in_plane = 0;
    for (const auto& cell : grid_->GetLocalCells())
      for (const auto& face : cell->faces)
        if (not face.has_neighbor and face.neighbor_id != boundary_id and
            std::all_of(face.vertex_ids.begin(),
                        face.vertex_ids.end(),
                        [&](const auto vertex_id)
                        {
                          return std::abs(normal.Dot(grid_->GlobalVertex(vertex_id)) -
                                          extremes[0]) <= extent_tolerance;
                        }))
          other_faces_in_plane = 1;
    if (opensn::mpi_comm.size() > 1)
      opensn::mpi_comm.all_reduce(other_faces_in_plane, mpi::op::max<int>());
    if (other_faces_in_plane != 0)
    {
      errors.emplace_back("reflecting boundary \"" + name +
                          "\" does not cover its plane: boundary faces of another boundary lie "
                          "in it. The image across a reflecting plane requires the whole plane "
                          "to be reflecting.");
      continue;
    }
    planes.push_back({boundary_id, normal, extremes[0], min_edge});
  }

  for (size_t i = 0; i < planes.size(); ++i)
    for (size_t j = i + 1; j < planes.size(); ++j)
      if (std::abs(planes[i].normal.Dot(planes[j].normal)) > tolerance)
        errors.emplace_back(
          "reflecting boundaries must be mutually orthogonal symmetry planes. Opposing or oblique "
          "reflecting planes require an unbounded image-source series and are not supported.");
  return planes;
}

void
UncollidedProblem::BuildRuntimeData()
{
  LBSProblem::BuildRuntimeData();
  std::vector<std::string> errors;
  reflection_planes_ = ComputeReflectionPlanes(errors);
  for (const auto& plane : reflection_planes_)
    reflecting_boundary_ids_.insert(plane.boundary_id);
}

void
UncollidedProblem::BuildSourcePoints()
{
  source_points_.clear();
  reflected_source_points_.clear();

  for (size_t source_index = 0; source_index < point_sources_.size(); ++source_index)
  {
    const auto& point_source = point_sources_[source_index];
    SourcePoint source_point{point_source->GetLocation(),
                             point_source->GetStrength(),
                             {},
                             ray_trace_all_cells_ ? nullptr : near_source_logvols_[source_index],
                             {}};
    for (const auto& subscriber : point_source->GetSubscribers())
      source_point.subscribers.push_back({subscriber.cell_local_id, subscriber.volume_weight});
    source_point.physical_source_index = source_index;

    // A source on the domain boundary can belong to several cells, on several ranks.
    std::uint64_t num_source_cells = source_point.subscribers.size();
    std::uint64_t num_source_ranks = num_source_cells > 0 ? 1 : 0;
    if (opensn::mpi_comm.size() > 1)
    {
      opensn::mpi_comm.all_reduce(num_source_cells, mpi::op::sum<std::uint64_t>());
      opensn::mpi_comm.all_reduce(num_source_ranks, mpi::op::sum<std::uint64_t>());
    }
    if (num_source_cells > 1)
      log.Log() << "Point source " << source_index << " belongs to " << num_source_cells
                << " cells on " << num_source_ranks << " ranks";

    // The reflecting planes through the source.
    unsigned int num_source_planes = 0;
    for (size_t p = 0; p < reflection_planes_.size(); ++p)
      if (IsOnPlane(reflection_planes_[p], source_point.location))
      {
        source_point.on_plane_mask |= std::uint32_t{1} << p;
        source_point.domain_fraction *= 0.5;
        ++num_source_planes;
      }
    if (num_source_planes > 0)
      log.Log() << "Point source " << source_index << " at " << source_point.location.PrintStr()
                << " lies on " << num_source_planes
                << " reflecting boundaries: its strength is that of the whole source, of which "
                << "a fraction " << source_point.domain_fraction
                << " is emitted into the domain; the uncollided flux in the domain is that of "
                   "the whole source";
    source_points_.push_back(std::move(source_point));

    // A source near a cell face can be poorly resolved by spatial quadrature. A boundary face
    // that contains the source is where the source is meant to be. The test uses the number of
    // source cells over all ranks, so that it does not depend on the partition: a source shared
    // by cells on two ranks lies on a face and is not warned about.
    const auto& subscribers = source_points_.back().subscribers;
    if (num_source_cells == 1 and subscribers.size() == 1)
    {
      const Cell& source_cell = grid_->GetLocalCell(subscribers.front().cell_local_id);
      const Vector3& loc = source_points_.back().location;

      double min_face_dist = std::numeric_limits<double>::max();
      double centroid_clearance = std::numeric_limits<double>::max();
      for (const auto& face : source_cell.faces)
      {
        const double face_dist = std::abs(face.normal.Dot(loc - face.centroid));
        const double face_tolerance =
          1.0e-12 * std::max(1.0, std::abs(face.normal.Dot(face.centroid)));
        if (not face.has_neighbor and face_dist <= face_tolerance)
          continue;
        min_face_dist = std::min(min_face_dist, face_dist);
        centroid_clearance = std::min(
          centroid_clearance, std::abs(face.normal.Dot(source_cell.centroid - face.centroid)));
      }

      constexpr double min_relative_face_distance = 0.1;
      if (centroid_clearance > 0.0 and
          min_face_dist < min_relative_face_distance * centroid_clearance)
        // Only the rank that owns the source cell gets here.
        log.LogAllWarning()
          << GetName() << ": point source " << source_index << " at " << loc.PrintStr()
          << " lies only " << min_face_dist << " from a face of its containing cell (global id "
          << source_cell.global_id << ", centroid " << source_cell.centroid.PrintStr()
          << ", centroid clearance " << centroid_clearance
          << "). The near-source ray-traced flux evaluation is likely to be poorly resolved "
             "there; consider refining the mesh near this source, or moving it closer to its "
             "containing cell's centroid, so it sits more centrally within its cell.";
    }
  }
}

void
UncollidedProblem::AddReflectedSourcePoints()
{
  if (reflection_planes_.empty() or source_points_.empty())
    return;

  const size_t physical_source_count = source_points_.size();
  const size_t num_image_combinations = (size_t{1} << reflection_planes_.size()) - 1;
  reflected_source_points_.reserve(physical_source_count * num_image_combinations);

  size_t num_skipped_images = 0;
  for (size_t source_index = 0; source_index < physical_source_count; ++source_index)
  {
    const auto& physical_source = source_points_[source_index];
    for (size_t mask = 1; mask <= num_image_combinations; ++mask)
    {
      // An image across a plane that contains the source coincides with an image already made,
      // or with the source: the whole strength of the source already accounts for it.
      if ((mask & physical_source.on_plane_mask) != 0)
      {
        ++num_skipped_images;
        continue;
      }
      auto image_location = physical_source.location;
      std::vector<ReflectionPlane> image_planes;
      for (size_t p = 0; p < reflection_planes_.size(); ++p)
        if ((mask & (size_t{1} << p)) != 0)
        {
          const auto& plane = reflection_planes_[p];
          image_location -= 2.0 * (plane.normal.Dot(image_location) - plane.offset) * plane.normal;
          image_planes.push_back(plane);
        }

      // The folded path of an image ends at its physical source, so the image shares its cells.
      SourcePoint image{image_location,
                        physical_source.strength,
                        physical_source.subscribers,
                        nullptr,
                        std::move(image_planes)};
      image.on_plane_mask = physical_source.on_plane_mask;
      image.domain_fraction = physical_source.domain_fraction;
      image.physical_source_index = source_index;
      reflected_source_points_.push_back(std::move(image));
    }
  }

  log.Log() << "Added " << reflected_source_points_.size() << " reflected image sources for "
            << physical_source_count << " physical sources "
            << "and " << reflection_planes_.size() << " symmetry planes";
  if (num_skipped_images > 0)
    log.Log() << "Skipped " << num_skipped_images
              << " image sources across reflecting planes that contain their source";
}

UncollidedProblem::~UncollidedProblem() = default;

void
UncollidedProblem::PrintSimHeader()
{
  if (opensn::mpi_comm.rank() == 0)
  {
    std::stringstream outstr;
    outstr << "\nInitializing " << GetName() << "\n";
    log.Log() << outstr.str() << '\n';
  }
}

void
UncollidedProblem::BuildSweepOrdering(const SourcePoint& source_point)
{
  CALI_CXX_MARK_SCOPE("BuildSweepOrdering");

  constexpr double tolerance = 1.0e-16;

  constexpr auto FOPARALLEL = FaceOrientation::PARALLEL;
  constexpr auto FOINCOMING = FaceOrientation::INCOMING;
  constexpr auto FOOUTGOING = FaceOrientation::OUTGOING;

  const size_t num_local_cells = grid_->GetLocalCellCount();
  cell_face_orientations_.assign(num_local_cells, {});
  for (const auto& cell : grid_->GetLocalCells())
    cell_face_orientations_[cell->local_id].assign(cell->faces.size(), FOPARALLEL);

  for (const auto& cell : grid_->GetLocalCells())
  {
    size_t f = 0;
    for (auto& face : cell->faces)
    {
      // Determine if the face is incident. A face whose plane contains the source carries no
      // current. It is recognized by the distances of its vertices to the plane of the source and
      // not by the sign of mu, which is then round-off: the centroid of a face in the plane
      // z = 0.7 is not exactly in it.
      const auto ContainsSource = [this, &source_point](const CellFace& candidate)
      {
        return PointInFacePlane(
          *grid_, candidate, source_point.location, 1.0e-12, std::sqrt(candidate.area));
      };
      FaceOrientation orientation = FOPARALLEL;
      Vector3 omega = ComputeOmega(source_point.location, face.centroid);
      const double mu = omega.Dot(face.normal);

      bool owns_face = true;
      if (face.has_neighbor and cell->global_id > face.neighbor_id)
        owns_face = false;

      if (owns_face)
      {
        if (ContainsSource(face))
          orientation = FOPARALLEL;
        else if (mu > tolerance)
          orientation = FOOUTGOING;
        else if (mu < -tolerance)
          orientation = FOINCOMING;

        cell_face_orientations_[cell->local_id][f] = orientation;

        if (face.has_neighbor and face.IsNeighborLocal(grid_.get()))
        {
          const auto& adj_cell = grid_->GetGlobalCell(face.neighbor_id);
          const auto adj_face_idx = face.GetNeighborAdjacentFaceIndex(grid_.get());
          auto& adj_face_ori = cell_face_orientations_[adj_cell.local_id][adj_face_idx];

          switch (orientation)
          {
            case FOPARALLEL:
              adj_face_ori = FOPARALLEL;
              break;
            case FOINCOMING:
              adj_face_ori = FOOUTGOING;
              break;
            case FOOUTGOING:
              adj_face_ori = FOINCOMING;
              break;
          }
        }
      }
      else if (not face.IsNeighborLocal(grid_.get()))
      {
        // The cell that owns the face is on another rank. Decide as that rank does, from its
        // copy of the face, which this rank holds in a ghost cell.
        const auto& adj_cell = grid_->GetGlobalCell(face.neighbor_id);
        const auto& adj_face = adj_cell.faces[face.GetNeighborAdjacentFaceIndex(grid_.get())];
        const double adj_mu =
          ComputeOmega(source_point.location, adj_face.centroid).Dot(adj_face.normal);
        if (ContainsSource(adj_face))
          orientation = FOPARALLEL;
        else if (adj_mu > tolerance)
          orientation = FOINCOMING;
        else if (adj_mu < -tolerance)
          orientation = FOOUTGOING;
        cell_face_orientations_[cell->local_id][f] = orientation;
      }

      ++f;
    } // for face
  }

  Graph local_cell_graph(num_local_cells);
  for (const auto& cell : grid_->GetLocalCells())
  {
    for (size_t f = 0; f < cell->faces.size(); ++f)
      if (cell_face_orientations_[cell->local_id][f] == FOOUTGOING and
          cell->faces[f].has_neighbor and cell->faces[f].IsNeighborLocal(grid_.get()))
        boost::add_edge(
          cell->local_id, cell->faces[f].GetNeighborLocalID(grid_.get()), 0.0, local_cell_graph);
  }

  std::vector<size_t> sweep_order;
  try
  {
    boost::topological_sort(local_cell_graph, std::back_inserter(sweep_order));
  }
  catch (const boost::not_a_dag&)
  {
    // With method = "ray_trace" a cell is traced without waiting for any other, and only the
    // conservation correction needs the cells upwind first. CorrectRayTracedCells orders the
    // cells of the whole mesh and reports a cycle there, on any number of ranks, whereas a rank
    // sees here only the faces between its own cells. Without the correction no order is
    // needed, so the cells are taken in the order of their local ids.
    OpenSnLogicalErrorIf(not ray_trace_all_cells_,
                         GetName() +
                           ": the cells cannot be ordered outward from the point source "
                           "at " +
                           source_point.location.PrintStr() +
                           " because their face orientations form a cycle.");
    sweep_order.resize(num_local_cells);
    std::iota(sweep_order.rbegin(), sweep_order.rend(), size_t{0});
  }
  std::reverse(sweep_order.begin(), sweep_order.end());

  // Near-source region cells plus their incoming dependencies.
  //
  // A raytraced cell can depend on incoming leakage from an upwind cell.
  // Ensure the near-source region includes all incoming dependencies so
  // it is self-contained.
  std::vector<bool> is_near_source(num_local_cells, false);
  for (const size_t cell_id : sweep_order)
  {
    const auto& cell = grid_->GetLocalCell(cell_id);
    if (ray_trace_all_cells_ or (source_point.near_source_logvol and
                                 source_point.near_source_logvol->Inside(cell.centroid)))
      is_near_source[cell_id] = true;
  }

  // A source may lie on a face or vertex and have multiple subscriber cells.
  // Subscriber cells must always be raytraced, even when their centroids are
  // outside the near-source region, because the source contribution is defined
  // directly in those cells.
  for (const auto& subscriber : source_point.subscribers)
    is_near_source[subscriber.cell_local_id] = true;

  bool added_dependency = true;
  while (added_dependency)
  {
    added_dependency = false;
    for (const size_t cell_id : sweep_order)
    {
      if (not is_near_source[cell_id])
        continue;

      const auto& cell = grid_->GetLocalCell(cell_id);
      const size_t cell_num_faces = cell.faces.size();

      for (size_t f = 0; f < cell_num_faces; ++f)
      {
        const auto& face = cell.faces[f];
        if (not face.has_neighbor or not face.IsNeighborLocal(grid_.get()) or
            cell_face_orientations_[cell_id][f] != FaceOrientation::INCOMING)
          continue;

        const size_t neigh_id = face.GetNeighborLocalID(grid_.get());
        if (not is_near_source[neigh_id])
        {
          is_near_source[neigh_id] = true;
          added_dependency = true;
        }
      }
    }
  }

  near_spls_.clear();
  bulk_spls_.clear();
  cell_regions_.assign(num_local_cells, CellRegion::BULK);
  for (const size_t cell_id : sweep_order)
  {
    if (is_near_source[cell_id])
    {
      near_spls_.push_back(cell_id);
      cell_regions_[cell_id] = CellRegion::NEAR_SOURCE;
    }
    else
      bulk_spls_.push_back(cell_id);
  }
}

// NOLINTBEGIN(clang-analyzer-security.ArrayBound)
// False positive: the analyzer traces Execute() -> BuildSweepOrdering() ->
// boost::topological_sort() into Boost's shared_array_property_map DFS color
// map and cannot prove the vertex index is non-negative through the BGL visitor
// chain. The suppression must cover Execute() because the analyzer anchors the
// diagnostic to the first note it emits in user code, which is here.
void
UncollidedProblem::Execute(const std::string& file_name,
                           const unsigned int progress_interval,
                           const std::string& diagnostics_file_name)
{
  CALI_CXX_MARK_SCOPE("GenerateUncollidedFlux");

  phi_new_local_.Fill(0.0);
  production_ = 0.0;
  source_strength_ = 0.0;
  physical_removal_ = 0.0;
  reflected_removal_ = 0.0;
  out_flow_ = 0.0;
  production_by_group_.assign(num_groups_, 0.0);
  out_flow_by_group_.assign(num_groups_, 0.0);

  rays_left_mesh_ = 0;
  max_direction_grid_bytes_ = 0;
  volumetric_retraced_rays_ = 0;
  volumetric_dropped_rays_ = 0;
  hull_statistics_ = HullStatistics();
  ThreadHullStatistics() = HullStatistics();
  timings_ = PhaseTimings();
  write_diagnostics_ = not diagnostics_file_name.empty();
  source_diagnostics_.clear();
  const bool keep_cell_statistics = hull_tracer_statistics_ and write_diagnostics_ and
                                    ray_tracer_type_ == RayTracerType::MATERIAL_HULL;
  hull_cell_statistics_.assign(keep_cell_statistics ? grid_->GetLocalCellCount() : 0,
                               HullStatistics());
  hull_cell_ids_.clear();
  hull_cell_values_.clear();
  Timer phase_timer;
  if (ray_tracer_type_ == RayTracerType::MATERIAL_HULL)
    BuildMaterialHull();
  // The emission of the volumetric sources of a previous Execute must not outlive them.
  hull_source_.clear();
  if (not GetVolumetricSources().empty())
    BuildVolumetricSources();
  timings_.material_hull = phase_timer.GetTime() / 1000.0;

  // Create the h5 file. Every rank writes its part of it with MPI-IO when HDF5 supports it;
  // otherwise rank 0 writes it, with the data of the other ranks gathered there.
  RunOnRoot(
    [this, &file_name, &diagnostics_file_name]()
    {
      // The diagnostics file is written while the flux file is open, so the two must differ,
      // whatever the spelling of their paths.
      if (not diagnostics_file_name.empty())
      {
        namespace fs = std::filesystem;
        const auto Resolved = [](const std::string& path)
        {
          std::error_code error;
          auto resolved = fs::weakly_canonical(fs::absolute(path, error), error);
          return error ? fs::absolute(path).lexically_normal() : resolved;
        };
        std::error_code error;
        const bool same_file =
          Resolved(file_name) == Resolved(diagnostics_file_name) or
          (fs::exists(file_name, error) and fs::exists(diagnostics_file_name, error) and
           fs::equivalent(file_name, diagnostics_file_name, error));
        OpenSnInvalidArgumentIf(same_file,
                                GetName() + ": the diagnostics file \"" + diagnostics_file_name +
                                  "\" is the uncollided flux file \"" + file_name + "\".");
      }
    });
  auto file_handle = CreateUncollidedFile(
    file_name, GetName() + ": failed to create uncollided flux file \"" + file_name + "\".");
  const hid_t file = file_handle.Id();

  const auto& sdm = *discretization_;

  const size_t num_loc_cells = grid_->GetLocalCellCount();
  const size_t num_loc_nodes = sdm.GetNumLocalNodes();
  OpenSnLogicalErrorIf(
    opensn::mpi_comm.size() == 1 and (num_loc_cells == 0 or num_loc_nodes == 0),
    GetName() + ": uncollided flux generation requires a nonempty local mesh on the serial rank.");
  const size_t num_loc_unknowns = num_loc_nodes * num_groups_;
  moments_.clear();
  moment_names_.clear();
  accumulated_moments_.clear();
  for (unsigned int ell = 1; ell <= ell_max_; ++ell)
  {
    const auto signed_ell = static_cast<int>(ell);
    for (int m = -signed_ell; m <= signed_ell; ++m)
    {
      moments_.push_back({ell, m});
      moment_names_.push_back(std::to_string(ell) + "," + std::to_string(m));
      accumulated_moments_.emplace_back(num_loc_unknowns, 0.0);
    }
  }

  // Without parallel HDF5, rank 0 gathers each dataset of all ranks to write it, and a gather
  // counts its values with an int. The largest gathers, the flux with each of its moments and
  // the per-cell statistics of the hull tracer, are checked here, before anything is traced,
  // rather than when they are written at the end.
  if (opensn::mpi_comm.size() > 1 and not WritesFileInParallel())
  {
    std::array<std::uint64_t, 2> num_values = {num_loc_unknowns,
                                               hull_tracer_statistics_ and write_diagnostics_
                                                 ? num_loc_cells * HullStatistics().Entries().size()
                                                 : 0};
    std::array<std::uint64_t, 2> local_values = num_values;
    opensn::mpi_comm.all_reduce(
      local_values.data(), 2, num_values.data(), mpi::op::sum<std::uint64_t>());
    constexpr auto max_count = static_cast<std::uint64_t>(std::numeric_limits<int>::max());
    OpenSnLogicalErrorIf(num_values[0] > max_count or num_values[1] > max_count,
                         GetName() + ": the uncollided flux of all ranks, " +
                           std::to_string(num_values[0]) +
                           " values per moment, is too large for rank 0 to gather and write "
                           "with an HDF5 built without MPI-IO. Use an HDF5 with parallel I/O.");
  }

  // The serial file stores one contiguous nodal segment per cell. Persist the
  // cell sizes so a later parallel solve can reconstruct offsets without
  // requiring access to nonlocal cells.
  std::vector<uint64_t> global_ids(num_loc_cells);
  std::vector<uint64_t> cell_node_counts(num_loc_cells);
  std::vector<double> nodes_x;
  std::vector<double> nodes_y;
  std::vector<double> nodes_z;
  std::vector<double> cell_sigma_t(num_loc_cells * num_groups_);
  nodes_x.reserve(num_loc_nodes);
  nodes_y.reserve(num_loc_nodes);
  nodes_z.reserve(num_loc_nodes);
  for (const auto& cell : grid_->GetLocalCells())
  {
    global_ids[cell->local_id] = cell->global_id;
    cell_node_counts[cell->local_id] = sdm.GetCellNumNodes(*cell);
    for (const auto vertex_id : cell->vertex_ids)
    {
      const auto& vertex = grid_->GlobalVertex(vertex_id);
      nodes_x.push_back(vertex.x);
      nodes_y.push_back(vertex.y);
      nodes_z.push_back(vertex.z);
    }

    const auto& sigma_t = cell_transport_views_[cell->local_id].GetXS().GetSigmaTotal();
    for (size_t g = 0; g < num_groups_; ++g)
      cell_sigma_t[static_cast<size_t>(cell->local_id) * num_groups_ + g] = sigma_t[g];
  }
  // The file stores the cells of all ranks, rank after rank.
  WriteRankData(file, "cell ids", std::move(global_ids), GetName() + ": failed to write cell ids.");
  WriteRankData(file,
                "cell node counts",
                std::move(cell_node_counts),
                GetName() + ": failed to write cell node counts.");
  WriteRankData(
    file, "nodes x", std::move(nodes_x), GetName() + ": failed to write node x coordinates.");
  WriteRankData(
    file, "nodes y", std::move(nodes_y), GetName() + ": failed to write node y coordinates.");
  WriteRankData(
    file, "nodes z", std::move(nodes_z), GetName() + ": failed to write node z coordinates.");
  WriteRankData(file,
                "cell sigma_t",
                std::move(cell_sigma_t),
                GetName() + ": failed to write total cross sections.");
  const uint64_t global_cell_count = grid_->GetGlobalNumberOfCells();
  WriteFileAttribute<unsigned int>(
    file, "num groups", num_groups_, GetName() + ": failed to write group count.");
  WriteFileAttribute<unsigned int>(
    file, "max moment order", ell_max_, GetName() + ": failed to write maximum moment order.");
  // The uncollided flux of a point source depends only on sigma_t, which is the same in both
  // modes. The mode is recorded so a collided problem pairs a forward source with a forward
  // solve and an adjoint (detector) source with an adjoint solve.
  WriteFileAttribute<unsigned int>(file,
                                   "adjoint",
                                   options_.adjoint ? 1U : 0U,
                                   GetName() + ": failed to write the transport mode.");
  WriteFileAttribute<uint64_t>(file,
                               "global cell count",
                               global_cell_count,
                               GetName() + ": failed to write global cell count.");
  WriteFileAttribute<uint64_t>(file,
                               "reflecting boundary count",
                               static_cast<uint64_t>(reflecting_boundary_ids_.size()),
                               GetName() + ": failed to write reflecting boundary count.");
  if (not reflecting_boundary_ids_.empty())
  {
    const std::vector<uint64_t> reflecting_boundary_ids(reflecting_boundary_ids_.begin(),
                                                        reflecting_boundary_ids_.end());
    WriteFileDataset(file,
                     "reflecting boundary ids",
                     reflecting_boundary_ids,
                     GetName() + ": failed to write reflecting boundary ids.");
  }

  const size_t num_source_points = source_points_.size();
  Timer progress_timer;
  unsigned int next_progress_percent = progress_interval;
  if (progress_interval > 0 and num_source_points > 0)
    log.Log() << "Starting uncollided transport for " << num_source_points
              << " physical source points. Progress will be reported every " << progress_interval
              << "%.";

  // Physical sources use the near-source ray trace and bulk sweep.
  for (size_t source_index = 0; source_index < num_source_points; ++source_index)
  {
    const auto& source_point = source_points_[source_index];
    if (progress_interval > 0 and source_index == 0 and num_source_points > 1)
      log.Log() << "Uncollided progress: processing source point 1 / " << num_source_points;

    const auto& pt_loc = source_point.location;

    // Initialize uncollided flux and moment vector
    destination_phi_.assign(num_loc_unknowns, 0.);
    phase_timer.Reset();
    BuildSweepOrdering(source_point);
    timings_.sweep_ordering += phase_timer.GetTime() / 1000.0;

    RaytraceNearSourceRegion(source_point);
    phase_timer.Reset();
    if (not bulk_spls_.empty())
      SweepBulkRegion(source_point);
    timings_.bulk_sweep += phase_timer.GetTime() / 1000.0;

    // Update phi_new_local_
    const auto phi_new = phi_new_local_.Data();
    for (const auto& cell : grid_->GetLocalCells())
    {
      const auto& cell_mapping = sdm.GetCellMapping(*cell);
      const size_t cell_num_nodes = cell_mapping.GetNumNodes();

      const auto& transport_view = cell_transport_views_[cell->local_id];
      for (size_t i = 0; i < cell_num_nodes; ++i)
      {
        const auto ir = sdm.MapDOFLocal(*cell, i);

        for (unsigned int g = 0; g < num_groups_; ++g)
        {
          phi_new[transport_view.MapDOF(i, 0, g)] += destination_phi_[ir * num_groups_ + g];
        }
      }
    }
    phase_timer.Reset();
    UpdateBalance(source_point);

    // A source at a volume quadrature point of a cell stops generation on every rank.
    RunOnEveryRank([this, &pt_loc]() { AccumulateMoments(pt_loc); });
    timings_.moments += phase_timer.GetTime() / 1000.0;

    if (progress_interval > 0)
    {
      const size_t completed = source_index + 1;
      const double completed_percent =
        100.0 * static_cast<double>(completed) / static_cast<double>(num_source_points);
      if (completed == num_source_points or completed_percent >= next_progress_percent)
      {
        const double elapsed_seconds = progress_timer.GetTime() / 1000.0;
        const double remaining_seconds = elapsed_seconds *
                                         static_cast<double>(num_source_points - completed) /
                                         static_cast<double>(completed);
        log.Log() << std::fixed << std::setprecision(1) << "Uncollided progress: " << completed
                  << " / " << num_source_points << " source points (" << completed_percent
                  << "%), elapsed " << FormatDuration(elapsed_seconds) << ", ETA "
                  << FormatDuration(remaining_seconds);

        while (next_progress_percent <= completed_percent and next_progress_percent < 100)
          next_progress_percent = std::min(100U, next_progress_percent + progress_interval);
      }
    }
  }

  phase_timer.Reset();
  if (not reflected_source_points_.empty())
    // A failure on one rank, inconsistent material crossings for instance, stops generation on
    // every rank, not only on the rank that traces it.
    RunOnEveryRank([this, progress_interval]()
                   { ProjectReflectedImageSources(progress_interval); });
  timings_.image_sources = phase_timer.GetTime() / 1000.0;

  phase_timer.Reset();
  if (not hull_source_.empty())
    // A failure on one rank stops generation on every rank.
    RunOnEveryRank([this, progress_interval]() { ProjectVolumetricSources(progress_interval); });
  timings_.volumetric_sources = phase_timer.GetTime() / 1000.0;
  if (not hull_source_.empty())
  {
    std::uint64_t retraced = volumetric_retraced_rays_.load();
    std::uint64_t dropped = volumetric_dropped_rays_.load();
    if (opensn::mpi_comm.size() > 1)
    {
      opensn::mpi_comm.all_reduce(retraced, mpi::op::sum<std::uint64_t>());
      opensn::mpi_comm.all_reduce(dropped, mpi::op::sum<std::uint64_t>());
    }
    log.Log() << "Volumetric sources: " << retraced
              << " rays traced again from a displaced start point, " << dropped
              << " rays left out because their hull crossings were inconsistent";
    if (dropped > 0)
      log.Log0Warning() << GetName() << ": " << dropped
                        << " rays of the volumetric sources were left out because their hull "
                           "crossings stayed inconsistent from every displaced start point";
  }

  if (ray_tracer_type_ == RayTracerType::MATERIAL_HULL)
  {
    std::uint64_t retraced_segments = hull_retraced_segments_.load();
    if (opensn::mpi_comm.size() > 1)
      opensn::mpi_comm.all_reduce(retraced_segments, mpi::op::sum<std::uint64_t>());
    log.Log() << "Material-hull ray tracing: " << retraced_segments
              << " paths were traced again from a displaced start point";
    // Every rank holds the whole hull, its search structure and the direction grid of the
    // source being traced.
    constexpr double bytes_per_megabyte = 1024.0 * 1024.0;
    log.Log() << "Material hull memory on each rank (MB): hull " << std::fixed
              << std::setprecision(1)
              << static_cast<double>(hull_->GetMemoryBytes()) / bytes_per_megabyte << ", tracer "
              << static_cast<double>(hull_tracer_->GetMemoryBytes()) / bytes_per_megabyte
              << ", largest direction grid "
              << static_cast<double>(max_direction_grid_bytes_) / bytes_per_megabyte;
    if (unfolded_hull_)
      log.Log() << "Unfolded material hull memory on each rank (MB): hull " << std::fixed
                << std::setprecision(1)
                << static_cast<double>(unfolded_hull_->GetMemoryBytes()) / bytes_per_megabyte
                << ", tracer "
                << static_cast<double>(unfolded_tracer_->GetMemoryBytes()) / bytes_per_megabyte;
    if (hull_tracer_statistics_)
      ReportHullStatistics();
  }
  std::uint64_t rays_left_mesh = rays_left_mesh_.load();
  if (opensn::mpi_comm.size() > 1)
    opensn::mpi_comm.all_reduce(rays_left_mesh, mpi::op::sum<std::uint64_t>());
  if (rays_left_mesh > 0)
    log.Log0Warning() << GetName() << ": " << rays_left_mesh
                      << " rays from quadrature points to point sources left the mesh before "
                         "reaching the source, so the source contributes no uncollided flux at "
                         "those points. This happens only in a non-convex domain.";

  phase_timer.Reset();
  WriteFluxMoments(file);

  // Finalize balance calculation
  FinalizeBalance(file);
  if (write_diagnostics_)
    WriteDiagnostics(diagnostics_file_name);
  // Closing the file writes what HDF5 still holds, which is part of the output.
  file_handle.Close();
  timings_.output = phase_timer.GetTime() / 1000.0;
  // No rank returns before every rank holding the file has closed it, so that the file is
  // complete when any rank reads it: when rank 0 writes the file alone, the others hold no handle
  // and would otherwise return while rank 0 still holds the file open.
  opensn::mpi_comm.barrier();

  // Wall time of rank 0 in each phase. The phases are collective, so the other ranks spend
  // about the same time in them, part of it waiting.
  log.Log() << std::fixed << std::setprecision(3) << "Uncollided generation time by phase (s):\n"
            << " Material hull            = " << timings_.material_hull << "\n"
            << " Cell ordering            = " << timings_.sweep_ordering << "\n"
            << " Ray tracing              = " << timings_.ray_tracing << "\n"
            << " Conservation correction  = " << timings_.conservation << "\n"
            << " Bulk sweep               = " << timings_.bulk_sweep << "\n"
            << " Image sources            = " << timings_.image_sources << "\n"
            << " Volumetric sources       = " << timings_.volumetric_sources << "\n"
            << " Balance and moments      = " << timings_.moments << "\n"
            << " Output                   = " << timings_.output << "\n";
}
// NOLINTEND(clang-analyzer-security.ArrayBound)

void
UncollidedProblem::RaytraceLineInto(const Cell& cell,
                                    const Vector3& qp_xyz,
                                    const SourcePoint& source_point,
                                    std::vector<double>& phi_out,
                                    std::vector<std::pair<size_t, double>>& scratch_segs,
                                    std::vector<double>& scratch_bp,
                                    std::vector<double>& scratch_mfp,
                                    const int face_index,
                                    const double tolerance)
{
  const auto& pt_loc = source_point.location;
  const auto& strength = source_point.strength;

  const double total_length = (pt_loc - qp_xyz).Norm();
  OpenSnLogicalErrorIf(total_length < 1.0e-15,
                       GetName() + ": point source lies at cell quadrature point.");

  scratch_bp.clear();
  scratch_bp.push_back(0.0);
  scratch_bp.push_back(1.0);
  const auto unfolded_direction = pt_loc - qp_xyz;
  for (const auto& plane : source_point.reflection_planes)
  {
    const double denominator = plane.normal.Dot(unfolded_direction);
    OpenSnLogicalErrorIf(std::abs(denominator) <= tolerance,
                         GetName() + ": image-source ray is parallel to its reflecting plane.");
    const double t = (plane.offset - plane.normal.Dot(qp_xyz)) / denominator;
    OpenSnLogicalErrorIf(t < -tolerance or t > 1.0 + tolerance,
                         GetName() + ": image-source ray does not intersect its reflecting plane.");
    if (t > tolerance and t < 1.0 - tolerance)
      scratch_bp.push_back(t);
  }
  std::sort(scratch_bp.begin(), scratch_bp.end());

  if (ray_tracer_type_ == RayTracerType::MATERIAL_HULL)
    ComputeHullOpticalDepth(cell, qp_xyz, source_point, face_index, scratch_mfp);
  else
    ComputeCellWalkOpticalDepth(
      cell, qp_xyz, source_point, scratch_segs, scratch_bp, scratch_mfp, tolerance);

  for (size_t g = 0; g < num_groups_; ++g)
    phi_out[g] =
      strength[g] / (4.0 * M_PI * total_length * total_length) * std::exp(-scratch_mfp[g]);
}

Vector3
UncollidedProblem::DisplaceStartPoint(const Vector3& point,
                                      const Vector3& to_centroid,
                                      const size_t attempt)
{
  // The point moves into its cell, towards the centroid, and slightly sideways so that it also
  // leaves any plane of symmetry it shares with the centroid.
  static const std::array<Vector3, num_start_displacements> sideways = {
    Vector3(0.618, 0.382, 0.687),
    Vector3(-0.451, 0.774, 0.444),
    Vector3(0.577, -0.613, 0.540),
    Vector3(-0.734, -0.291, 0.613)};
  return point + static_cast<double>(attempt) * 1.0e-10 * to_centroid +
         1.0e-11 * to_centroid.Norm() * sideways.at(attempt - 1);
}

Vector3
UncollidedProblem::MirrorPoint(const Vector3& point, const std::vector<ReflectionPlane>& planes)
{
  Vector3 mirrored = point;
  for (const auto& plane : planes)
    mirrored -= 2.0 * (plane.normal.Dot(mirrored) - plane.offset) * plane.normal;
  return mirrored;
}

std::pair<Vector3, Vector3>
UncollidedProblem::FoldSegment(const Vector3& point,
                               const Vector3& unfolded_direction,
                               const double begin,
                               const double end,
                               const std::vector<ReflectionPlane>& planes)
{
  auto ReflectPoint = [](const Vector3& point, const ReflectionPlane& plane)
  { return point - 2.0 * (plane.normal.Dot(point) - plane.offset) * plane.normal; };

  Vector3 segment_start = point + begin * unfolded_direction;
  Vector3 segment_end = point + end * unfolded_direction;
  const Vector3 midpoint = 0.5 * (segment_start + segment_end);
  for (const auto& plane : planes)
    if (plane.normal.Dot(midpoint) > plane.offset)
    {
      segment_start = ReflectPoint(segment_start, plane);
      segment_end = ReflectPoint(segment_end, plane);
    }
  return {segment_start, segment_end};
}

void
UncollidedProblem::ComputeCellWalkOpticalDepth(const Cell& cell,
                                               const Vector3& qp_xyz,
                                               const SourcePoint& source_point,
                                               std::vector<std::pair<size_t, double>>& scratch_segs,
                                               const std::vector<double>& breakpoints,
                                               std::vector<double>& optical_depth,
                                               const double tolerance)
{
  const auto& pt_loc = source_point.location;
  const auto unfolded_direction = pt_loc - qp_xyz;

  scratch_segs.clear();
  thread_local std::vector<MeshSegmentTracer::Segment> traced;
  auto cell_id = static_cast<std::uint32_t>(cell.local_id);
  for (size_t interval = 0; interval + 1 < breakpoints.size(); ++interval)
  {
    const auto [segment_start, segment_end] = FoldSegment(qp_xyz,
                                                          unfolded_direction,
                                                          breakpoints[interval],
                                                          breakpoints[interval + 1],
                                                          source_point.reflection_planes);

    if ((segment_end - segment_start).Norm() <= tolerance)
      continue;

    // After a fold, the segment begins on a boundary face of the cell where the previous segment
    // ended, which may be where that face meets an internal face or edge. Trace begins the walk in
    // the cell that the segment continues in.
    traced.clear();
    if (not mesh_segment_tracer_->Trace(cell_id, segment_start, segment_end, traced))
    {
      // The line to the source, or a piece of the folded path to an image source, leaves a
      // non-convex domain. It leaves through a vacuum boundary: the reflecting planes bound the
      // whole mesh and are crossed only at the ends of the pieces. The source then contributes
      // no uncollided flux at this point.
      ++rays_left_mesh_;
      optical_depth.assign(num_groups_, std::numeric_limits<double>::infinity());
      return;
    }
    for (const auto& segment : traced)
      scratch_segs.emplace_back(segment.cell_local_id, segment.length);
    if (not traced.empty())
      cell_id = traced.back().cell_local_id;
  }

  optical_depth.assign(num_groups_, 0.0);
  for (const auto& segment : scratch_segs)
  {
    const auto& sigma_t = cell_transport_views_[segment.first].GetXS().GetSigmaTotal();
    for (size_t g = 0; g < num_groups_; ++g)
      optical_depth[g] += sigma_t[g] * segment.second;
  }
}

void
UncollidedProblem::BuildMaterialHull()
{
  CALI_CXX_MARK_SCOPE("BuildMaterialHull");

  Timer timer;
  hull_ = MaterialHull::Extract(*grid_);
  hull_tracer_ = HullSegmentTracer::Create(hull_tracer_backend_, hull_, hull_leaf_size_);
  static std::atomic<std::uint64_t> num_hulls_built = 0;
  hull_generation_ = ++num_hulls_built;

  // Total cross section of each hull material; the exterior, the last material, is a void.
  const std::uint32_t num_materials = hull_->GetNumMaterials();
  hull_sigma_t_.assign(static_cast<size_t>(num_materials) + 1, std::vector<double>(num_groups_));
  for (std::uint32_t m = 0; m < num_materials; ++m)
    hull_sigma_t_[m] = GetBlockID2XSMap().at(hull_->GetBlockIDs()[m])->GetSigmaTotal();

  cell_hull_materials_.resize(grid_->GetLocalCellCount());
  for (const auto& cell : grid_->GetLocalCells())
    cell_hull_materials_[cell->local_id] = hull_->GetMaterialIndex(cell->block_id);

  // A path that is folded at a reflecting boundary touches that boundary but does not cross it.
  std::vector<std::uint32_t> reflecting_triangles;
  const auto& triangles = hull_->GetTriangles();
  for (size_t t = 0; t < triangles.size(); ++t)
    if (triangles[t].front_material == hull_->GetExteriorIndex() and
        IsReflectingBoundary(triangles[t].boundary_id))
      reflecting_triangles.push_back(static_cast<std::uint32_t>(t));
  hull_reflecting_triangles_ = reflecting_triangles;
  // The tracer does not check the exclusions of every path: each list is checked once here.
  HullSegmentTracer::CheckExcludedTriangles(hull_reflecting_triangles_);

  // The unfolded hull: the hull mirrored across every combination of the reflecting planes,
  // which are mutually orthogonal, without the triangles on the planes, whose two sides are then
  // the same material. Every rank builds the same one.
  // Only point-source images need this hull. Volumetric rays fold into the original hull.
  unfolded_hull_.reset();
  unfolded_tracer_.reset();
  if (not reflected_source_points_.empty())
  {
    const size_t num_masks = size_t{1} << reflection_planes_.size();
    std::vector<HullTriangle> unfolded;
    unfolded.reserve(num_masks * (triangles.size() - reflecting_triangles.size()));
    std::vector<ReflectionPlane> planes;
    for (size_t mask = 0; mask < num_masks; ++mask)
    {
      planes.clear();
      for (size_t p = 0; p < reflection_planes_.size(); ++p)
        if ((mask & (size_t{1} << p)) != 0)
          planes.push_back(reflection_planes_[p]);
      for (size_t t = 0; t < triangles.size(); ++t)
      {
        if (std::binary_search(reflecting_triangles.begin(),
                               reflecting_triangles.end(),
                               static_cast<std::uint32_t>(t)))
          continue;
        HullTriangle mirrored = triangles[t];
        for (auto& vertex : mirrored.vertices)
          vertex = MirrorPoint(vertex, planes);
        // An odd number of reflections reverses the orientation of the vertices. Swapping two
        // keeps the normal pointing from the back material to the front material.
        if (planes.size() % 2 == 1)
          std::swap(mirrored.vertices[1], mirrored.vertices[2]);
        unfolded.push_back(mirrored);
      }
    }
    unfolded_hull_ =
      std::make_shared<const MaterialHull>(std::move(unfolded), hull_->GetBlockIDs());
    unfolded_tracer_ =
      HullSegmentTracer::Create(hull_tracer_backend_, unfolded_hull_, hull_leaf_size_);
  }

  for (size_t i = 0; i < source_points_.size(); ++i)
  {
    auto& source_point = source_points_[i];
    try
    {
      source_point.hull_excluded_triangles = hull_->FindEndPointExclusions(source_point.location);
      if (unfolded_hull_)
        source_point.unfolded_excluded_triangles =
          unfolded_hull_->FindEndPointExclusions(source_point.location);
    }
    catch (const std::invalid_argument&)
    {
      OpenSnInvalidArgument(GetName() + ": point source " + std::to_string(i) + " at " +
                            source_point.location.PrintStr() +
                            " lies on an interface between two materials, which the "
                            "material-hull ray tracer does not support.");
    }
    // Checked after the catch above, which would report an unsorted list as a misplaced source.
    HullSegmentTracer::CheckExcludedTriangles(source_point.hull_excluded_triangles);
    HullSegmentTracer::CheckExcludedTriangles(source_point.unfolded_excluded_triangles);

    // The cells of a source can be on any rank. They must all be of one material.
    unsigned int lowest_material = std::numeric_limits<unsigned int>::max();
    unsigned int highest_material = 0;
    for (const auto& subscriber : source_point.subscribers)
    {
      lowest_material = std::min(lowest_material, cell_hull_materials_[subscriber.cell_local_id]);
      highest_material = std::max(highest_material, cell_hull_materials_[subscriber.cell_local_id]);
    }
    if (opensn::mpi_comm.size() > 1)
    {
      opensn::mpi_comm.all_reduce(lowest_material, mpi::op::min<unsigned int>());
      opensn::mpi_comm.all_reduce(highest_material, mpi::op::max<unsigned int>());
    }
    OpenSnLogicalErrorIf(lowest_material > highest_material,
                         GetName() + ": point source " + std::to_string(i) + " has no cell.");
    // The mesh places a source within 1e-6 of a face on that face (Mesh::CheckPointInsideCellFace),
    // so a source that close to an interface belongs to cells of both materials.
    OpenSnInvalidArgumentIf(lowest_material != highest_material,
                            GetName() + ": point source " + std::to_string(i) + " at " +
                              source_point.location.PrintStr() +
                              " lies on, or within 1e-6 of, an interface between two materials, "
                              "which the material-hull ray tracer does not support.");
    source_point.hull_material = lowest_material;
  }

  // The path of an image source is traced in the unfolded hull, where it ends at its physical
  // source. A source on a reflecting plane has fewer images than the others.
  for (auto& image_source : reflected_source_points_)
  {
    const auto& physical_source = source_points_.at(image_source.physical_source_index);
    image_source.hull_material = physical_source.hull_material;
    image_source.hull_excluded_triangles.clear();
    image_source.unfolded_excluded_triangles = physical_source.unfolded_excluded_triangles;
  }

  hull_retraced_segments_ = 0;
  log.Log() << "Material hull: " << triangles.size() << " triangles between " << num_materials
            << " materials and the exterior, " << hull_tracer_backend_ << " tracer, built in "
            << std::fixed << std::setprecision(3) << timer.GetTime() / 1000.0 << " s";
  if (unfolded_hull_)
    log.Log() << "Material hull: unfolded across " << reflection_planes_.size()
              << " reflecting planes for the image sources, "
              << unfolded_hull_->GetTriangles().size() << " triangles";
  std::string search = "\"segment\"";
  if (hull_search_ == HullSearch::CELL_SHAFT)
    search = "\"cell_shaft\"";
  else if (hull_search_ == HullSearch::SOURCE_DIRECTIONS)
    search = "\"source_directions\" with " + std::to_string(hull_direction_bins_) + " bins";
  log.Log() << "Material hull: search " << search;
  if (unfolded_hull_ and hull_image_search_ != hull_search_)
    log.Log() << "Material hull: search of the paths to image sources \""
              << (hull_image_search_ == HullSearch::SOURCE_DIRECTIONS ? "source_directions"
                                                                      : "segment")
              << "\"";
}

void
UncollidedProblem::ComputeHullOpticalDepth(const Cell& cell,
                                           const Vector3& qp_xyz,
                                           const SourcePoint& source_point,
                                           const int face_index,
                                           std::vector<double>& optical_depth)
{
  thread_local std::vector<HullSegment> pieces;
  thread_local HullCrossings crossings;
  thread_local std::vector<double> lengths;
  thread_local std::vector<double> piece_lengths;

  const std::uint32_t exterior = hull_->GetExteriorIndex();
  const std::uint32_t num_materials = exterior + 1;
  const std::uint32_t cell_material = cell_hull_materials_[cell.local_id];
  const Vector3 to_centroid = cell.centroid - qp_xyz;
  // The path to an image source ends at its physical source in the unfolded hull.
  const bool unfolded = not source_point.reflection_planes.empty();
  OpenSnLogicalErrorIf(unfolded and unfolded_tracer_ == nullptr,
                       GetName() + ": an image source has no unfolded material hull.");
  const Vector3& apex =
    unfolded ? source_points_[source_point.physical_source_index].location : source_point.location;
  HullStatistics& statistics = ThreadHullStatistics();
  ++statistics.paths;
  const auto Now = [this]()
  {
    return hull_tracer_statistics_ ? std::chrono::steady_clock::now()
                                   : std::chrono::steady_clock::time_point();
  };
  const auto Elapsed = [this](const std::chrono::steady_clock::time_point start) -> std::uint64_t
  {
    if (not hull_tracer_statistics_)
      return 0;
    return std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() -
                                                                start)
      .count();
  };

  // An unfolded path runs from the cell to the source, so the candidates of the cell hold
  // every triangle it can cross.
  const HullCandidateCache* candidates = nullptr;
  if (hull_search_ == HullSearch::CELL_SHAFT and source_point.reflection_planes.empty())
  {
    const auto start = Now();
    candidates = &GetHullCandidates(cell, source_point);
    const std::uint64_t elapsed = Elapsed(start);
    statistics.search_time += elapsed;
    statistics.collection_time += elapsed;
  }

  // The path must start in the material of the cell. A point on a face of the cell may also be
  // found on the far side of that face.
  const auto StartsInCell = [&](const std::uint32_t material)
  {
    if (material == cell_material)
      return true;
    if (material == HullSegmentTracer::INVALID_MATERIAL or face_index < 0)
      return false;
    const auto& face = cell.faces[face_index];
    const std::uint32_t far_material =
      face.has_neighbor ? hull_->GetMaterialIndex(grid_->GetGlobalCell(face.neighbor_id).block_id)
                        : exterior;
    return material == far_material;
  };

  bool consistent = false;
  double total_length = 0.0;
  for (size_t attempt = 0; attempt <= num_start_displacements and not consistent; ++attempt)
  {
    // The path to a physical source is one segment. The path to an image source is traced in
    // the unfolded hull, as the straight segment from the mirrored point to the physical source.
    const Vector3 path_start =
      attempt > 0 ? DisplaceStartPoint(qp_xyz, to_centroid, attempt) : qp_xyz;
    pieces.clear();
    if (unfolded)
      pieces.push_back({MirrorPoint(path_start, source_point.reflection_planes), apex});
    else
      pieces.push_back({path_start, path_start + (source_point.location - path_start)});
    if (attempt > 0)
      ++hull_retraced_segments_;

    const auto start = Now();
    // The direction grid is that of one physical source, in the hull or in the unfolded hull.
    const DirectionGridTracer* direction_grid =
      unfolded ? unfolded_direction_grid_.get() : hull_direction_grid_.get();
    if (direction_grid != nullptr and
        (direction_grid->GetApex().x != apex.x or direction_grid->GetApex().y != apex.y or
         direction_grid->GetApex().z != apex.z))
      direction_grid = nullptr;
    // The candidates are those of the paths that start in the box of the cell and end at the
    // source. Any other path searches the hull itself.
    bool in_shaft = candidates != nullptr and pieces.size() == 1;
    if (in_shaft)
    {
      const Vector3& piece_start = pieces.front().start;
      const Vector3 end_offset = pieces.front().end - candidates->apex;
      in_shaft = piece_start.x >= candidates->lower.x and piece_start.x <= candidates->upper.x and
                 piece_start.y >= candidates->lower.y and piece_start.y <= candidates->upper.y and
                 piece_start.z >= candidates->lower.z and piece_start.z <= candidates->upper.z and
                 end_offset.Norm() <= 1.0e-12 * hull_->GetSize();
    }
    if (direction_grid != nullptr)
      direction_grid->Trace(pieces, crossings, statistics.counters);
    else if (in_shaft)
      hull_tracer_->TraceCandidates(pieces, candidates->candidates, crossings, statistics.counters);
    else if (unfolded)
      unfolded_tracer_->Trace(
        pieces, source_point.unfolded_excluded_triangles, crossings, statistics.counters);
    else
      hull_tracer_->Trace(
        pieces, source_point.hull_excluded_triangles, crossings, statistics.counters);
    statistics.search_time += Elapsed(start);

    // The material at the end of the last piece is that of the source. The material at the
    // start of a piece is the material at the end of the piece before it.
    lengths.assign(num_materials, 0.0);
    piece_lengths.resize(num_materials);
    std::uint32_t material = source_point.hull_material;
    total_length = 0.0;
    for (size_t p = pieces.size(); p-- > 0 and material != HullSegmentTracer::INVALID_MATERIAL;)
    {
      const double length = (pieces[p].end - pieces[p].start).Norm();
      material = ComputeMaterialLengths(crossings.Begin(p),
                                        crossings.End(p),
                                        length,
                                        material,
                                        num_materials,
                                        piece_lengths.data());
      for (std::uint32_t m = 0; m < num_materials; ++m)
        lengths[m] += piece_lengths[m];
      total_length += length;
    }

    consistent = StartsInCell(material);
  }
  // In a non-convex domain, a path can reach a source on a vacuum boundary from the exterior. It
  // crosses an excluded boundary triangle at the source, so the material just before the source
  // is the exterior, not the material of the source, and every attempt above fails. Its
  // crossings are consistent with the exterior as end material, and its length in the exterior
  // then gives zero flux below.
  if (not consistent and source_point.reflection_planes.empty() and pieces.size() == 1 and
      not source_point.hull_excluded_triangles.empty())
  {
    total_length = (pieces.front().end - pieces.front().start).Norm();
    consistent = StartsInCell(ComputeMaterialLengths(
      crossings.Begin(0), crossings.End(0), total_length, exterior, num_materials, lengths.data()));
  }
  OpenSnLogicalErrorIf(not consistent,
                       GetName() +
                         ": the material-hull ray tracer found inconsistent material "
                         "crossings between the point " +
                         qp_xyz.PrintStr() + " of cell " + std::to_string(cell.global_id) +
                         " and the source at " + source_point.location.PrintStr() + ".");
  if (lengths[exterior] > 1.0e-9 * total_length)
  {
    // The path to the source, folded at the reflecting planes for an image source, leaves a
    // non-convex domain. Through a vacuum boundary, the source contributes no uncollided flux at
    // this point, as with the cell walk.
    ++rays_left_mesh_;
    optical_depth.assign(num_groups_, std::numeric_limits<double>::infinity());
    return;
  }

  optical_depth.assign(num_groups_, 0.0);
  for (std::uint32_t m = 0; m < exterior; ++m)
    if (lengths[m] != 0.0)
      for (size_t g = 0; g < num_groups_; ++g)
        optical_depth[g] += hull_sigma_t_[m][g] * lengths[m];
}

const UncollidedProblem::HullCandidateCache&
UncollidedProblem::GetHullCandidates(const Cell& cell, const SourcePoint& source_point)
{
  thread_local HullCandidateCache cache;
  const Vector3& apex = source_point.location;
  if (cache.hull_generation == hull_generation_ and cache.cell_local_id == cell.local_id and
      cache.apex.x == apex.x and cache.apex.y == apex.y and cache.apex.z == apex.z)
    return cache;

  // The box of the vertices of the cell holds its quadrature points. It is enlarged so that a
  // start point displaced by DisplaceStartPoint stays in it.
  constexpr double max_value = std::numeric_limits<double>::max();
  Vector3 lower(max_value, max_value, max_value);
  Vector3 upper(-max_value, -max_value, -max_value);
  for (const auto vertex_id : cell.vertex_ids)
  {
    const Vector3& vertex = grid_->GlobalVertex(vertex_id);
    lower = Vector3(
      std::min(lower.x, vertex.x), std::min(lower.y, vertex.y), std::min(lower.z, vertex.z));
    upper = Vector3(
      std::max(upper.x, vertex.x), std::max(upper.y, vertex.y), std::max(upper.z, vertex.z));
  }
  const double padding = 1.0e-8 * (upper - lower).Norm();
  cache.lower = lower - Vector3(padding, padding, padding);
  cache.upper = upper + Vector3(padding, padding, padding);
  cache.hull_generation = hull_generation_;
  cache.cell_local_id = cell.local_id;
  cache.apex = apex;
  hull_tracer_->CollectCandidates(cache.lower,
                                  cache.upper,
                                  apex,
                                  source_point.hull_excluded_triangles,
                                  cache.candidates,
                                  ThreadHullStatistics().counters);
  return cache;
}

void
UncollidedProblem::BuildHullDirectionGrid(const SourcePoint& source_point, const bool unfolded)
{
  const auto start = std::chrono::steady_clock::now();
  auto& grid = unfolded ? unfolded_direction_grid_ : hull_direction_grid_;
  try
  {
    grid = std::make_unique<const DirectionGridTracer>(
      unfolded ? unfolded_tracer_ : hull_tracer_,
      source_point.location,
      unfolded ? source_point.unfolded_excluded_triangles : source_point.hull_excluded_triangles,
      hull_direction_bins_);
  }
  catch (const DirectionGridTracer::TooLarge& error)
  {
    // Every rank builds the same grid from the same hull, so every rank falls back. The message
    // of the exception holds one sentence or more, so the warning has several.
    grid.reset();
    log.Log0Warning() << GetName() << ": " << error.what() << " The "
                      << (unfolded ? "images of the source" : "source") << " at "
                      << source_point.location.PrintStr()
                      << (unfolded ? " are" : " is")
                      // terminal-output-ok: several sentences, the first from the exception
                      << " traced with the \"segment\" search instead.";
    return;
  }
  const std::scoped_lock lock(hull_statistics_mutex_);
  max_direction_grid_bytes_ = std::max(max_direction_grid_bytes_, grid->GetMemoryBytes());
  ++hull_statistics_.counters.candidate_sets;
  hull_statistics_.counters.candidate_triangles += grid->GetNumEntries();
  if (hull_tracer_statistics_)
  {
    const auto elapsed = static_cast<std::uint64_t>(
      std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - start)
        .count());
    hull_statistics_.search_time += elapsed;
    hull_statistics_.collection_time += elapsed;
  }
}

UncollidedProblem::HullStatistics&
UncollidedProblem::ThreadHullStatistics()
{
  thread_local HullStatistics statistics;
  return statistics;
}

void
UncollidedProblem::FlushHullThreadStatistics()
{
  HullStatistics& statistics = ThreadHullStatistics();
  const std::scoped_lock lock(hull_statistics_mutex_);
  hull_statistics_ += statistics;
  statistics = HullStatistics();
}

void
UncollidedProblem::AddHullCellStatistics(const size_t cell_local_id, HullStatistics before)
{
  if (hull_cell_statistics_.empty())
    return;
  const auto now = ThreadHullStatistics().Entries();
  const auto then = before.Entries();
  const auto of_cell = hull_cell_statistics_[cell_local_id].Entries();
  for (size_t entry = 0; entry < now.size(); ++entry)
    *of_cell[entry].second += *now[entry].second - *then[entry].second;
}

void
UncollidedProblem::ReportHullStatistics()
{
  std::ostringstream report;
  report << "Material-hull tracer statistics, summed over the ranks and threads:\n";
  for (const auto& [name, value] : hull_statistics_.Entries())
  {
    if (opensn::mpi_comm.size() > 1)
      opensn::mpi_comm.all_reduce(*value, mpi::op::sum<std::uint64_t>());
    std::string label(name);
    label[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(label[0])));
    const bool is_time = label.ends_with("time");
    if (is_time)
      label += " (s)";
    report << " " << std::left << std::setw(25) << label << "= ";
    if (is_time)
      report << std::fixed << std::setprecision(3) << 1.0e-9 * static_cast<double>(*value);
    else
      report << *value;
    report << "\n";
  }
  log.Log() << report.str();
  if (not write_diagnostics_)
    return;

  // The statistics of the cells of all ranks, gathered rank after rank and then put in the
  // order of the global cell ids, which does not depend on the partitioning.
  const size_t num_entries = hull_statistics_.Entries().size();
  std::vector<std::uint64_t> local_ids;
  std::vector<std::uint64_t> local_values;
  local_ids.reserve(hull_cell_statistics_.size());
  local_values.reserve(hull_cell_statistics_.size() * num_entries);
  for (const auto& cell : grid_->GetLocalCells())
  {
    local_ids.push_back(cell->global_id);
    for (const auto& [name, value] : hull_cell_statistics_[cell->local_id].Entries())
      local_values.push_back(*value);
  }
  const auto ids = GatherOnRoot(local_ids);
  const auto values = GatherOnRoot(local_values);
  if (opensn::mpi_comm.rank() != 0)
    return;

  std::vector<size_t> order(ids.size());
  std::iota(order.begin(), order.end(), size_t{0});
  std::sort(
    order.begin(), order.end(), [&ids](const size_t a, const size_t b) { return ids[a] < ids[b]; });
  hull_cell_ids_.resize(ids.size());
  hull_cell_values_.resize(values.size());
  // Summary of what the file receives.
  std::uint64_t num_traced_cells = 0;
  std::uint64_t num_paths = 0;
  std::uint64_t most_crossings = 0;
  for (size_t n = 0; n < order.size(); ++n)
  {
    hull_cell_ids_[n] = ids[order[n]];
    HullStatistics of_cell;
    const auto entries = of_cell.Entries();
    for (size_t entry = 0; entry < num_entries; ++entry)
    {
      *entries[entry].second = values[order[n] * num_entries + entry];
      hull_cell_values_[n * num_entries + entry] = *entries[entry].second;
    }
    num_traced_cells += of_cell.paths > 0 ? 1 : 0;
    num_paths += of_cell.paths;
    most_crossings = std::max(most_crossings, of_cell.counters.crossings);
  }
  log.Log() << "Material-hull tracer statistics of the cells, written to the diagnostics file:\n"
            << " " << std::left << std::setw(25) << "Cells with paths"
            << "= " << num_traced_cells << "\n"
            << " " << std::setw(25) << "Paths of the cells"
            << "= " << num_paths << "\n"
            << " " << std::setw(25) << "Most crossings in a cell"
            << "= " << most_crossings << "\n";
}

void
UncollidedProblem::ProjectReflectedImageSources(const unsigned int progress_interval)
{
  CALI_CXX_MARK_SCOPE("ProjectReflectedImageSources");

  const auto& sdm = *discretization_;
  const size_t num_cells = grid_->GetLocalCellCount();
  const size_t num_threads =
    std::min<size_t>(std::max(1U, opensn_num_threads), std::max<size_t>(1, num_cells));
  const size_t num_moments = accumulated_moments_.size();
  std::vector<double> thread_removals(num_threads, 0.0);
  std::vector<double> thread_outflows(num_threads, 0.0);
  std::vector<std::vector<double>> thread_outflows_by_group(num_threads,
                                                            std::vector<double>(num_groups_, 0.0));
  std::exception_ptr worker_exception;
  std::mutex exception_mutex;
  // Set by a failing thread so that the others stop at their next cell. The cells are split
  // statically between the threads, which keeps the order of the thread sums fixed.
  std::atomic<bool> stop_workers = false;

  // With the "source_directions" search, the images of one physical source at a time are
  // traced with the direction grid of that source in the unfolded hull, whose paths all end at
  // the physical source. Otherwise the cells are taken once, with all the images.
  const bool by_physical_source = ray_tracer_type_ == RayTracerType::MATERIAL_HULL and
                                  hull_image_search_ == HullSearch::SOURCE_DIRECTIONS;
  std::vector<std::pair<size_t, size_t>> image_ranges;
  for (size_t i = 0; i < reflected_source_points_.size(); ++i)
    if (image_ranges.empty() or
        (by_physical_source and reflected_source_points_[i].physical_source_index !=
                                  reflected_source_points_[i - 1].physical_source_index))
      image_ranges.emplace_back(i, i + 1);
    else
      image_ranges.back().second = i + 1;
  ProjectionProgress progress(
    progress_interval, image_ranges.size() * num_cells, "Reflected", "cell visits");

  log.Log() << "Directly projecting " << reflected_source_points_.size()
            << " reflected image sources over " << num_cells << " local cells with " << num_threads
            << (num_threads == 1 ? " thread" : " threads")
            << (by_physical_source ? ", one physical source at a time in the unfolded hull" : "");

  size_t images_begin = 0;
  size_t images_end = 0;
  auto ProjectCells = [&](const size_t thread_id)
  {
    try
    {
      double local_removal = 0.0;
      double local_outflow = 0.0;
      std::vector<double> local_outflow_by_group(num_groups_, 0.0);
      // Pre-allocate scratch buffers once per thread to avoid heap allocation in the hot loop.
      std::vector<double> phi_qp(num_groups_, 0.0);
      std::vector<std::pair<size_t, double>> scratch_segs;
      std::vector<double> scratch_bp;
      std::vector<double> scratch_mfp(num_groups_, 0.0);
      scratch_segs.reserve(64);
      scratch_bp.reserve(8);
      for (size_t cell_index = thread_id;
           cell_index < num_cells and not stop_workers.load(std::memory_order_relaxed);
           cell_index += num_threads)
      {
        const auto& cell = grid_->GetLocalCell(cell_index);
        const HullStatistics statistics_before = ThreadHullStatistics();
        const auto& cell_mapping = sdm.GetCellMapping(cell);
        const size_t cell_num_nodes = cell_mapping.GetNumNodes();
        const auto fe_vol_data = cell_mapping.MakeVolumetricFiniteElementData();
        const auto& unit_matrices = unit_cell_matrices_[cell.local_id];
        const auto& intV_shapeI = unit_matrices.intV_shapeI;
        const auto& sigma_t = cell_transport_views_[cell.local_id].GetXS().GetSigmaTotal();
        std::vector<Vector<double>> cell_phi(num_groups_, Vector<double>(cell_num_nodes, 0.0));
        std::vector<std::vector<Vector<double>>> moment_rhs(
          num_moments,
          std::vector<Vector<double>>(num_groups_, Vector<double>(cell_num_nodes, 0.0)));

        for (size_t image = images_begin; image < images_end; ++image)
        {
          const auto& source_point = reflected_source_points_[image];
          std::vector<Vector<double>> image_phi(num_groups_, Vector<double>(cell_num_nodes, 0.0));
          for (const auto& qp : fe_vol_data.GetQuadraturePointIndices())
          {
            const auto& qp_xyz = fe_vol_data.QPointXYZ(qp);
            RaytraceLineInto(
              cell, qp_xyz, source_point, phi_qp, scratch_segs, scratch_bp, scratch_mfp);
            for (size_t i = 0; i < cell_num_nodes; ++i)
            {
              const double integrand = fe_vol_data.ShapeValue(i, qp) * fe_vol_data.JxW(qp);
              for (size_t g = 0; g < num_groups_; ++g)
                image_phi[g](i) += phi_qp[g] * integrand;
            }
          }

          for (size_t g = 0; g < num_groups_; ++g)
          {
            auto mass_matrix = unit_matrices.intV_shapeI_shapeJ;
            GaussElimination(mass_matrix, image_phi[g], static_cast<int>(cell_num_nodes));

            double projected_integral = 0.0;
            for (size_t i = 0; i < cell_num_nodes; ++i)
              projected_integral += intV_shapeI(i) * image_phi[g](i);
            local_removal += sigma_t[g] * projected_integral;

            for (size_t i = 0; i < cell_num_nodes; ++i)
              cell_phi[g](i) += image_phi[g](i);
          }

          for (const auto& qp : fe_vol_data.GetQuadraturePointIndices())
          {
            const auto& qp_xyz = fe_vol_data.QPointXYZ(qp);
            const auto omega = ComputeOmega(source_point.location, qp_xyz);
            OpenSnLogicalErrorIf(
              omega.Norm() == 0.0,
              GetName() + ": reflected image source coincides with a volume quadrature point.");
            const double theta = std::acos(std::clamp(omega.z, -1.0, 1.0));
            const double varphi = std::atan2(omega.y, omega.x);
            std::fill(phi_qp.begin(), phi_qp.end(), 0.0);
            for (size_t j = 0; j < cell_num_nodes; ++j)
            {
              const double shape = fe_vol_data.ShapeValue(j, qp);
              for (size_t g = 0; g < num_groups_; ++g)
                phi_qp[g] += shape * image_phi[g](j);
            }

            for (size_t moment_index = 0; moment_index < moments_.size(); ++moment_index)
            {
              const auto& moment = moments_[moment_index];
              const double harmonic = Ylm(moment.ell, moment.m, varphi, theta);
              for (size_t i = 0; i < cell_num_nodes; ++i)
              {
                const double weight =
                  fe_vol_data.ShapeValue(i, qp) * harmonic * fe_vol_data.JxW(qp);
                for (size_t g = 0; g < num_groups_; ++g)
                  moment_rhs[moment_index][g](i) += phi_qp[g] * weight;
              }
            }
          }

          for (size_t f = 0; f < cell.faces.size(); ++f)
          {
            const auto& face = cell.faces[f];
            if (face.has_neighbor or IsReflectingBoundary(face.neighbor_id))
              continue;

            const auto face_omega = ComputeOmega(source_point.location, face.centroid);
            if (face_omega.Dot(face.normal) <= 1.0e-16)
              continue;

            const auto fe_srf_data = cell_mapping.MakeSurfaceFiniteElementData(f);
            for (const auto& qp : fe_srf_data.GetQuadraturePointIndices())
            {
              const auto& qp_xyz = fe_srf_data.QPointXYZ(qp);
              const auto omega = ComputeOmega(source_point.location, qp_xyz);
              const double integrand = omega.Dot(face.normal) * fe_srf_data.JxW(qp);
              RaytraceLineInto(cell,
                               qp_xyz,
                               source_point,
                               phi_qp,
                               scratch_segs,
                               scratch_bp,
                               scratch_mfp,
                               static_cast<int>(f));
              for (size_t g = 0; g < num_groups_; ++g)
              {
                local_outflow += phi_qp[g] * integrand;
                local_outflow_by_group[g] += phi_qp[g] * integrand;
              }
            }
          }
        }

        const auto& transport_view = cell_transport_views_[cell.local_id];
        for (size_t i = 0; i < cell_num_nodes; ++i)
          for (unsigned int g = 0; g < num_groups_; ++g)
            phi_new_local_.Data()[transport_view.MapDOF(i, 0, g)] += cell_phi[g](i);

        for (size_t moment_index = 0; moment_index < num_moments; ++moment_index)
          for (size_t g = 0; g < num_groups_; ++g)
          {
            auto mass_matrix = unit_matrices.intV_shapeI_shapeJ;
            GaussElimination(
              mass_matrix, moment_rhs[moment_index][g], static_cast<int>(cell_num_nodes));
            for (size_t i = 0; i < cell_num_nodes; ++i)
            {
              const auto ir = sdm.MapDOFLocal(cell, i);
              accumulated_moments_[moment_index][ir * num_groups_ + g] +=
                moment_rhs[moment_index][g](i);
            }
          }

        AddHullCellStatistics(cell.local_id, statistics_before);
        progress.CompleteVisit();
      }
      thread_removals[thread_id] += local_removal;
      thread_outflows[thread_id] += local_outflow;
      for (size_t g = 0; g < num_groups_; ++g)
        thread_outflows_by_group[thread_id][g] += local_outflow_by_group[g];
      FlushHullThreadStatistics();
    }
    catch (...)
    {
      // Let the other threads stop at their next cell.
      stop_workers.store(true, std::memory_order_relaxed);
      std::scoped_lock lock(exception_mutex);
      if (not worker_exception)
        worker_exception = std::current_exception();
    }
  };

  for (const auto& [begin, end] : image_ranges)
  {
    images_begin = begin;
    images_end = end;
    if (by_physical_source)
      BuildHullDirectionGrid(
        source_points_.at(reflected_source_points_[begin].physical_source_index), true);
    WorkerThreads workers(num_threads > 0 ? num_threads - 1 : 0);
    for (size_t thread_id = 1; thread_id < num_threads; ++thread_id)
      workers.Launch(ProjectCells, thread_id);
    ProjectCells(0);
    workers.JoinAll();
    unfolded_direction_grid_.reset();
    if (worker_exception)
      std::rethrow_exception(worker_exception);
  }

  reflected_removal_ += std::accumulate(thread_removals.begin(), thread_removals.end(), 0.0);
  out_flow_ += std::accumulate(thread_outflows.begin(), thread_outflows.end(), 0.0);
  for (size_t g = 0; g < num_groups_; ++g)
  {
    double group_outflow = 0.0;
    for (const auto& outflows : thread_outflows_by_group)
      group_outflow += outflows[g];
    out_flow_by_group_[g] += group_outflow;
  }
}

void
UncollidedProblem::BuildVolumetricSources()
{
  CALI_CXX_MARK_SCOPE("BuildVolumetricSources");

  const std::uint32_t exterior = hull_->GetExteriorIndex();
  hull_source_.assign(static_cast<size_t>(exterior) + 1, std::vector<double>(num_groups_, 0.0));
  for (const auto& source : GetVolumetricSources())
  {
    // A block listed twice is one block of the source, as for the collided problem.
    std::vector<unsigned int> source_blocks = source->GetBlockIDs();
    std::sort(source_blocks.begin(), source_blocks.end());
    source_blocks.erase(std::unique(source_blocks.begin(), source_blocks.end()),
                        source_blocks.end());
    for (const auto block_id : source_blocks)
    {
      const auto& block_ids = hull_->GetBlockIDs();
      OpenSnInvalidArgumentIf(not std::binary_search(block_ids.begin(), block_ids.end(), block_id),
                              GetName() + ": volumetric source block " + std::to_string(block_id) +
                                " is not a block of the mesh.");
      const std::uint32_t material = hull_->GetMaterialIndex(block_id);
      const auto& strength = source->GetStrength();
      for (size_t g = 0; g < num_groups_; ++g)
        hull_source_[material][g] += strength[g];
    }
  }

  // Bounding box of the emitting cells of all ranks.
  constexpr double big = std::numeric_limits<double>::max();
  std::array<double, 3> lower = {big, big, big};
  std::array<double, 3> upper = {-big, -big, -big};
  for (const auto& cell : grid_->GetLocalCells())
  {
    const auto& source = hull_source_[cell_hull_materials_[cell->local_id]];
    if (std::all_of(source.begin(), source.end(), [](const double q) { return q == 0.0; }))
      continue;
    for (const auto vertex_id : cell->vertex_ids)
    {
      const auto& vertex = grid_->GlobalVertex(vertex_id);
      const std::array<double, 3> xyz = {vertex.x, vertex.y, vertex.z};
      for (size_t d = 0; d < 3; ++d)
      {
        lower[d] = std::min(lower[d], xyz[d]);
        upper[d] = std::max(upper[d], xyz[d]);
      }
    }
  }
  if (opensn::mpi_comm.size() > 1)
    for (size_t d = 0; d < 3; ++d)
    {
      opensn::mpi_comm.all_reduce(lower[d], mpi::op::min<double>());
      opensn::mpi_comm.all_reduce(upper[d], mpi::op::max<double>());
    }
  // Every block of a source is a block of the mesh, so no cell emits only when the strengths
  // are zero in every group.
  OpenSnInvalidArgumentIf(lower[0] > upper[0],
                          GetName() + ": the volumetric sources have zero strength in every "
                                      "group of every block they name.");

  // The images of the box across every combination of the reflecting planes: the rays are
  // folded at the planes, so the emitting region they see is the box with its images.
  auto image_lower = lower;
  auto image_upper = upper;
  const size_t num_planes = reflection_planes_.size();
  for (size_t mask = 1; mask < (size_t{1} << num_planes); ++mask)
    for (size_t corner = 0; corner < 8; ++corner)
    {
      Vector3 point((corner & 1) != 0 ? upper[0] : lower[0],
                    (corner & 2) != 0 ? upper[1] : lower[1],
                    (corner & 4) != 0 ? upper[2] : lower[2]);
      for (size_t p = 0; p < num_planes; ++p)
        if ((mask & (size_t{1} << p)) != 0)
        {
          const auto& plane = reflection_planes_[p];
          point = point - 2.0 * (plane.normal.Dot(point) - plane.offset) * plane.normal;
        }
      const std::array<double, 3> xyz = {point.x, point.y, point.z};
      for (size_t d = 0; d < 3; ++d)
      {
        image_lower[d] = std::min(image_lower[d], xyz[d]);
        image_upper[d] = std::max(image_upper[d], xyz[d]);
      }
    }
  const Vector3 box_lower(image_lower[0], image_lower[1], image_lower[2]);
  const Vector3 box_upper(image_upper[0], image_upper[1], image_upper[2]);
  volumetric_source_center_ = 0.5 * (box_lower + box_upper);
  // A little larger, so that a ray that grazes the box still reaches its far side.
  volumetric_source_radius_ = 0.5 * (box_upper - box_lower).Norm() * (1.0 + 1.0e-9);

  for (size_t k = 0; k < 2; ++k)
  {
    const GaussLegendreQuadrature polar(k == 0 ? volumetric_near_directions_[0]
                                               : volumetric_far_directions_[0]);
    volumetric_polar_points_[k].clear();
    for (const auto& point : polar.qpoints)
      volumetric_polar_points_[k].push_back(point.x);
    volumetric_polar_weights_[k] = polar.weights;
  }

  size_t num_emitting_materials = 0;
  for (const auto& source : hull_source_)
    if (std::any_of(source.begin(), source.end(), [](const double q) { return q != 0.0; }))
      ++num_emitting_materials;
  log.Log() << "Volumetric sources: " << num_emitting_materials
            << " emitting materials, bounding sphere of radius " << std::setprecision(6)
            << volumetric_source_radius_ << " centred at " << volumetric_source_center_.PrintStr()
            << " (with the images across " << num_planes << " reflecting planes); "
            << volumetric_near_directions_[0] << " x " << volumetric_near_directions_[1]
            << " directions near it, " << volumetric_far_directions_[0] << " x "
            << volumetric_far_directions_[1] << " in the cone that holds it farther away";
}

void
UncollidedProblem::VolumetricDirections(const Vector3& point,
                                        std::vector<Vector3>& directions,
                                        std::vector<double>& weights,
                                        std::vector<double>& lengths) const
{
  directions.clear();
  weights.clear();
  lengths.clear();
  const Vector3 to_center = volumetric_source_center_ - point;
  const double distance = to_center.Norm();
  const double radius = volumetric_source_radius_;
  // Within this multiple of the radius the cone of the bounding sphere is too wide to pay.
  constexpr double near_factor = 1.25;
  const bool near = distance <= near_factor * radius;

  // Axis and frame of the polar angle: the z axis near the sources, the direction to the centre
  // of the bounding sphere farther away. The polar cosine runs over [lowest_cosine, 1], whose
  // width 1 - lowest_cosine is computed as s^2 / (1 + cos) with s = radius / distance: as
  // 1 - sqrt(1 - s^2) it would lose all precision far from the sources, and be zero below
  // s = 1e-8.
  Vector3 axis(0.0, 0.0, 1.0);
  double lowest_cosine = -1.0;
  double cosine_width = 2.0;
  if (not near)
  {
    axis = to_center / distance;
    const double sine = radius / distance;
    lowest_cosine = std::sqrt(std::max(0.0, 1.0 - sine * sine));
    cosine_width = sine * sine / (1.0 + lowest_cosine);
  }
  const Vector3 helper = std::abs(axis.x) < 0.9 ? Vector3(1.0, 0.0, 0.0) : Vector3(0.0, 1.0, 0.0);
  const Vector3 e1 = axis.Cross(helper).Normalized();
  const Vector3 e2 = axis.Cross(e1);

  const auto& polar_points = volumetric_polar_points_[near ? 0 : 1];
  const auto& polar_weights = volumetric_polar_weights_[near ? 0 : 1];
  const unsigned int num_azimuthal =
    near ? volumetric_near_directions_[1] : volumetric_far_directions_[1];
  const double half_width = 0.5 * cosine_width;
  const double azimuthal_weight = 2.0 * M_PI / static_cast<double>(num_azimuthal);
  for (size_t i = 0; i < polar_points.size(); ++i)
  {
    const double mu = lowest_cosine + half_width * (polar_points[i] + 1.0);
    // 1 - mu, from the width, so that the sine keeps its precision near the axis.
    const double one_minus_mu = half_width * (1.0 - polar_points[i]);
    const double sine = std::sqrt(std::max(0.0, one_minus_mu * (1.0 + mu)));
    for (unsigned int j = 0; j < num_azimuthal; ++j)
    {
      const double angle = (static_cast<double>(j) + 0.5) * azimuthal_weight;
      // The ray runs towards the sources; the particles travel the other way.
      const Vector3 toward = mu * axis + sine * (std::cos(angle) * e1 + std::sin(angle) * e2);
      // Distance to the far side of the bounding sphere along the ray, if the ray meets it. The
      // squared distance from the centre to the ray is |to_center x toward|^2, rather than
      // distance^2 - along^2, which cancels far from the sources.
      const double along = toward.Dot(to_center);
      const double discriminant = radius * radius - to_center.Cross(toward).NormSquare();
      if (discriminant <= 0.0)
        continue;
      const double length = along + std::sqrt(discriminant);
      if (length <= 0.0)
        continue;
      directions.push_back(-1.0 * toward);
      weights.push_back(polar_weights[i] * half_width * azimuthal_weight);
      lengths.push_back(length);
    }
  }
}

bool
UncollidedProblem::TraceVolumetricRay(const Cell& cell,
                                      const Vector3& point,
                                      const Vector3& toward_source,
                                      const double length,
                                      const std::uint32_t start_material,
                                      const std::vector<std::uint32_t>& start_triangles,
                                      std::vector<double>& psi)
{
  thread_local std::vector<double> breakpoints;
  thread_local std::vector<HullSegment> pieces;
  thread_local HullCrossings crossings;
  thread_local std::vector<int> net;
  thread_local std::vector<double> optical_depth;

  const std::uint32_t exterior = hull_->GetExteriorIndex();
  const std::uint32_t num_materials = exterior + 1;
  const Vector3 unfolded = length * toward_source;
  const Vector3 to_centroid = cell.centroid - point;
  constexpr double tolerance = 1.0e-12;
  HullStatistics& statistics = ThreadHullStatistics();

  for (size_t attempt = 0; attempt <= num_start_displacements; ++attempt)
  {
    // The pieces of the ray between the reflecting planes, each folded back into the domain. A
    // displaced start point moves the whole unfolded ray, its end excepted, and with it the
    // points where the ray meets the reflecting planes: one of them can lie on the edge where a
    // material interface meets a reflecting plane.
    const Vector3 ray_start = attempt > 0 ? DisplaceStartPoint(point, to_centroid, attempt) : point;
    const Vector3 ray = attempt > 0 ? (point + unfolded) - ray_start : unfolded;
    breakpoints.assign({0.0, 1.0});
    for (const auto& plane : reflection_planes_)
    {
      const double denominator = plane.normal.Dot(ray);
      if (std::abs(denominator) <= tolerance * length)
        continue;
      const double t = (plane.offset - plane.normal.Dot(ray_start)) / denominator;
      if (t > tolerance and t < 1.0 - tolerance)
        breakpoints.push_back(t);
    }
    std::sort(breakpoints.begin(), breakpoints.end());

    pieces.clear();
    for (size_t interval = 0; interval + 1 < breakpoints.size(); ++interval)
    {
      const auto [piece_start, piece_end] = FoldSegment(
        ray_start, ray, breakpoints[interval], breakpoints[interval + 1], reflection_planes_);
      pieces.push_back({piece_start, piece_end});
    }
    ++statistics.paths;
    const auto search_start = hull_tracer_statistics_ ? std::chrono::steady_clock::now()
                                                      : std::chrono::steady_clock::time_point();
    hull_tracer_->Trace(pieces, hull_reflecting_triangles_, crossings, statistics.counters);
    if (hull_tracer_statistics_)
      statistics.search_time +=
        static_cast<std::uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(
                                     std::chrono::steady_clock::now() - search_start)
                                     .count());
    // The boundary triangles at a start point on the boundary are crossed at the start of the
    // first piece, if at all: a straight piece from a point of a flat triangle cannot cross it
    // again. A later piece, folded back at a reflecting plane, can, and that crossing is where
    // the ray leaves the domain, so it is kept.
    if (not start_triangles.empty() and crossings.GetNumSegments() > 0)
    {
      auto& all = crossings.crossings;
      const auto first_end = static_cast<std::ptrdiff_t>(crossings.offsets[1]);
      const auto kept_end = std::remove_if(all.begin(),
                                           all.begin() + first_end,
                                           [&start_triangles](const HullCrossing& crossing)
                                           {
                                             return std::binary_search(start_triangles.begin(),
                                                                       start_triangles.end(),
                                                                       crossing.triangle);
                                           });
      const auto removed = static_cast<std::size_t>(all.begin() + first_end - kept_end);
      if (removed > 0)
      {
        all.erase(kept_end, all.begin() + first_end);
        for (std::size_t p = 1; p < crossings.offsets.size(); ++p)
          crossings.offsets[p] -= removed;
      }
    }

    // Walk the ray from the point. The crossings at one position (an edge or a vertex of the
    // hull) are taken together: the material after them is the one that the walk enters once,
    // net, which does not depend on their order.
    psi.assign(num_groups_, 0.0);
    optical_depth.assign(num_groups_, 0.0);
    std::uint32_t material = start_material;
    bool consistent = true;
    bool left_domain = false;
    const auto AddSegment = [&](const double segment_length)
    {
      if (material == exterior)
      {
        // The ray leaves the domain through a vacuum boundary; nothing comes back.
        left_domain = true;
        return;
      }
      const auto& source = hull_source_[material];
      const auto& sigma_t = hull_sigma_t_[material];
      for (size_t g = 0; g < num_groups_; ++g)
      {
        const double optical_length = sigma_t[g] * segment_length;
        if (source[g] != 0.0)
        {
          const double emitted = optical_length > 1.0e-8
                                   ? -std::expm1(-optical_length) / sigma_t[g]
                                   : segment_length * (1.0 - 0.5 * optical_length);
          psi[g] += source[g] * std::exp(-optical_depth[g]) * emitted;
        }
        optical_depth[g] += optical_length;
      }
    };
    for (size_t p = 0; p < pieces.size() and consistent and not left_domain; ++p)
    {
      const double piece_length = (pieces[p].end - pieces[p].start).Norm();
      const HullCrossing* crossing = crossings.Begin(p);
      const HullCrossing* const end = crossings.End(p);
      double position = 0.0;
      while (crossing != end and consistent and not left_domain)
      {
        const double fraction = crossing->fraction;
        AddSegment(std::max(0.0, fraction - position) * piece_length);
        if (left_domain)
          break;
        position = std::max(position, fraction);
        net.assign(num_materials, 0);
        net[material] = 1;
        for (; crossing != end and crossing->fraction <= fraction + tolerance; ++crossing)
        {
          if (crossing->before >= num_materials or crossing->after >= num_materials)
          {
            consistent = false;
            break;
          }
          --net[crossing->before];
          ++net[crossing->after];
        }
        std::uint32_t next = HullSegmentTracer::INVALID_MATERIAL;
        for (std::uint32_t m = 0; m < num_materials and consistent; ++m)
        {
          if (net[m] == 0)
            continue;
          if (net[m] != 1 or next != HullSegmentTracer::INVALID_MATERIAL)
            consistent = false;
          else
            next = m;
        }
        consistent = consistent and next != HullSegmentTracer::INVALID_MATERIAL;
        if (consistent)
          material = next;
      }
      if (consistent and not left_domain)
        AddSegment(std::max(0.0, 1.0 - position) * piece_length);
    }
    // Every unfolded ray ends on the padded sphere enclosing all emitting cells and
    // their images. It can end in a nonemitting material, but never in an emitter.
    // If a vacuum crossing at the edge of a reflecting plane was missed by both
    // folded pieces, the crossing list can otherwise look consistent. Retry from
    // the displaced start point just as for an inconsistent material transition.
    if (consistent and not left_domain and material != exterior)
    {
      const auto& source = hull_source_[material];
      consistent = std::all_of(source.begin(), source.end(), [](double q) { return q == 0.0; });
    }
    if (consistent)
    {
      for (auto& value : psi)
        value /= 4.0 * M_PI;
      if (attempt > 0)
        ++volumetric_retraced_rays_;
      return true;
    }
  }
  psi.assign(num_groups_, 0.0);
  ++volumetric_dropped_rays_;
  return false;
}

void
UncollidedProblem::ProjectVolumetricSources(const unsigned int progress_interval)
{
  CALI_CXX_MARK_SCOPE("ProjectVolumetricSources");

  const auto& sdm = *discretization_;
  const size_t num_cells = grid_->GetLocalCellCount();
  const size_t num_threads =
    std::min<size_t>(std::max(1U, opensn_num_threads), std::max<size_t>(1, num_cells));
  const size_t num_moments = accumulated_moments_.size();
  // Totals of each cell, summed in cell order afterwards so that they do not depend on the
  // threads.
  std::vector<double> cell_production(num_cells, 0.0);
  std::vector<double> cell_removal(num_cells, 0.0);
  std::vector<double> cell_outflow(num_cells, 0.0);
  std::vector<double> cell_production_by_group(num_cells * num_groups_, 0.0);
  std::vector<double> cell_outflow_by_group(num_cells * num_groups_, 0.0);
  std::atomic<size_t> next_cell = 0;
  std::exception_ptr worker_exception;
  std::mutex exception_mutex;
  ProjectionProgress progress(progress_interval, num_cells, "Volumetric", "cells");

  log.Log() << "Projecting the volumetric sources over " << num_cells << " local cells with "
            << num_threads << (num_threads == 1 ? " thread" : " threads");

  auto ProjectCells = [&](const size_t /*thread_id*/)
  {
    try
    {
      std::vector<Vector3> directions;
      std::vector<double> weights;
      std::vector<double> lengths;
      std::vector<double> psi(num_groups_, 0.0);
      for (size_t cell_index = next_cell.fetch_add(1); cell_index < num_cells;
           cell_index = next_cell.fetch_add(1))
      {
        const auto& cell = grid_->GetLocalCell(cell_index);
        const HullStatistics statistics_before = ThreadHullStatistics();
        const auto& cell_mapping = sdm.GetCellMapping(cell);
        const size_t cell_num_nodes = cell_mapping.GetNumNodes();
        const auto fe_vol_data = cell_mapping.MakeVolumetricFiniteElementData();
        const auto& unit_matrices = unit_cell_matrices_[cell.local_id];
        const auto& intV_shapeI = unit_matrices.intV_shapeI;
        const auto& sigma_t = cell_transport_views_[cell.local_id].GetXS().GetSigmaTotal();
        const std::uint32_t material = cell_hull_materials_[cell.local_id];
        std::vector<Vector<double>> cell_phi(num_groups_, Vector<double>(cell_num_nodes, 0.0));
        std::vector<std::vector<Vector<double>>> moment_rhs(
          num_moments,
          std::vector<Vector<double>>(num_groups_, Vector<double>(cell_num_nodes, 0.0)));

        // The scalar flux and the moments at each quadrature point, from the angular flux in
        // each direction, projected on the cell.
        for (const auto& qp : fe_vol_data.GetQuadraturePointIndices())
        {
          const auto& qp_xyz = fe_vol_data.QPointXYZ(qp);
          VolumetricDirections(qp_xyz, directions, weights, lengths);
          for (size_t d = 0; d < directions.size(); ++d)
          {
            TraceVolumetricRay(cell, qp_xyz, -1.0 * directions[d], lengths[d], material, {}, psi);
            const Vector3& omega = directions[d];
            const double theta = std::acos(std::clamp(omega.z, -1.0, 1.0));
            const double varphi = std::atan2(omega.y, omega.x);
            for (size_t i = 0; i < cell_num_nodes; ++i)
            {
              const double weight =
                weights[d] * fe_vol_data.ShapeValue(i, qp) * fe_vol_data.JxW(qp);
              for (size_t g = 0; g < num_groups_; ++g)
                cell_phi[g](i) += psi[g] * weight;
            }
            for (size_t moment_index = 0; moment_index < num_moments; ++moment_index)
            {
              const auto& moment = moments_[moment_index];
              const double harmonic = Ylm(moment.ell, moment.m, varphi, theta);
              for (size_t i = 0; i < cell_num_nodes; ++i)
              {
                const double weight =
                  weights[d] * harmonic * fe_vol_data.ShapeValue(i, qp) * fe_vol_data.JxW(qp);
                for (size_t g = 0; g < num_groups_; ++g)
                  moment_rhs[moment_index][g](i) += psi[g] * weight;
              }
            }
          }
        }

        double volume = 0.0;
        for (size_t i = 0; i < cell_num_nodes; ++i)
          volume += intV_shapeI(i);
        for (size_t g = 0; g < num_groups_; ++g)
        {
          cell_production[cell_index] += hull_source_[material][g] * volume;
          cell_production_by_group[cell_index * num_groups_ + g] +=
            hull_source_[material][g] * volume;
          auto mass_matrix = unit_matrices.intV_shapeI_shapeJ;
          GaussElimination(mass_matrix, cell_phi[g], static_cast<int>(cell_num_nodes));
          for (size_t i = 0; i < cell_num_nodes; ++i)
          {
            cell_removal[cell_index] += sigma_t[g] * intV_shapeI(i) * cell_phi[g](i);
            phi_new_local_.Data()[cell_transport_views_[cell.local_id].MapDOF(i, 0, g)] +=
              cell_phi[g](i);
          }
        }
        for (size_t moment_index = 0; moment_index < num_moments; ++moment_index)
          for (size_t g = 0; g < num_groups_; ++g)
          {
            auto mass_matrix = unit_matrices.intV_shapeI_shapeJ;
            GaussElimination(
              mass_matrix, moment_rhs[moment_index][g], static_cast<int>(cell_num_nodes));
            for (size_t i = 0; i < cell_num_nodes; ++i)
              accumulated_moments_[moment_index][sdm.MapDOFLocal(cell, i) * num_groups_ + g] +=
                moment_rhs[moment_index][g](i);
          }

        // What leaves through the vacuum boundary faces of the cell. A ray from a point of such a
        // face starts on the boundary, so the boundary triangles there are ignored at its start.
        for (size_t f = 0; f < cell.faces.size(); ++f)
        {
          const auto& face = cell.faces[f];
          if (face.has_neighbor or IsReflectingBoundary(face.neighbor_id))
            continue;
          const auto fe_srf_data = cell_mapping.MakeSurfaceFiniteElementData(f);
          for (const auto& qp : fe_srf_data.GetQuadraturePointIndices())
          {
            const auto& qp_xyz = fe_srf_data.QPointXYZ(qp);
            // A quadrature point is inside the face, so only the triangles of the face can be
            // at it.
            const auto at_point = hull_->FindFaceEndPointExclusions(
              qp_xyz, cell.global_id, static_cast<std::uint32_t>(f));
            VolumetricDirections(qp_xyz, directions, weights, lengths);
            for (size_t d = 0; d < directions.size(); ++d)
            {
              const double cosine = directions[d].Dot(face.normal);
              if (cosine <= 0.0)
                continue;
              TraceVolumetricRay(
                cell, qp_xyz, -1.0 * directions[d], lengths[d], material, at_point, psi);
              for (size_t g = 0; g < num_groups_; ++g)
              {
                cell_outflow[cell_index] += weights[d] * cosine * psi[g] * fe_srf_data.JxW(qp);
                cell_outflow_by_group[cell_index * num_groups_ + g] +=
                  weights[d] * cosine * psi[g] * fe_srf_data.JxW(qp);
              }
            }
          }
        }

        AddHullCellStatistics(cell.local_id, statistics_before);
        progress.CompleteVisit();
      }
      FlushHullThreadStatistics();
    }
    catch (...)
    {
      // Let the other threads stop at their next cell.
      next_cell.store(num_cells);
      std::scoped_lock lock(exception_mutex);
      if (not worker_exception)
        worker_exception = std::current_exception();
    }
  };

  WorkerThreads workers(num_threads > 0 ? num_threads - 1 : 0);
  for (size_t thread_id = 1; thread_id < num_threads; ++thread_id)
    workers.Launch(ProjectCells, thread_id);
  ProjectCells(0);
  workers.JoinAll();
  if (worker_exception)
    std::rethrow_exception(worker_exception);

  const double production = std::accumulate(cell_production.begin(), cell_production.end(), 0.0);
  production_ += production;
  source_strength_ += production;
  physical_removal_ += std::accumulate(cell_removal.begin(), cell_removal.end(), 0.0);
  out_flow_ += std::accumulate(cell_outflow.begin(), cell_outflow.end(), 0.0);
  for (size_t g = 0; g < num_groups_; ++g)
  {
    double group_production = 0.0;
    double group_outflow = 0.0;
    for (size_t cell_index = 0; cell_index < num_cells; ++cell_index)
    {
      group_production += cell_production_by_group[cell_index * num_groups_ + g];
      group_outflow += cell_outflow_by_group[cell_index * num_groups_ + g];
    }
    production_by_group_[g] += group_production;
    out_flow_by_group_[g] += group_outflow;
  }
}

void
UncollidedProblem::CorrectCellBalance(const std::uint64_t cell_global_id,
                                      const std::vector<FaceOrientation>& orientations,
                                      const std::vector<bool>& vacuum_boundary_faces,
                                      const std::vector<double>& sigma_t,
                                      const std::vector<double>& projected_integral,
                                      std::vector<double>& source,
                                      std::vector<std::vector<double>>& leakage,
                                      std::vector<double>& alpha,
                                      std::vector<char>& leakage_fallback,
                                      ConservationSummary& summary,
                                      double& out_flow,
                                      std::vector<double>& out_flow_by_group,
                                      const size_t first_group) const
{
  constexpr auto FOINCOMING = FaceOrientation::INCOMING;
  constexpr auto FOOUTGOING = FaceOrientation::OUTGOING;
  const size_t cell_num_faces = orientations.size();
  const size_t num_groups = sigma_t.size();
  bool cell_current_mismatched = false;

  // Incoming leakage contributes to the available cell source.
  for (size_t f = 0; f < cell_num_faces; ++f)
    if (orientations[f] == FOINCOMING)
      for (size_t g = 0; g < num_groups; ++g)
        source[g] += leakage[f][g];

  alpha.assign(num_groups, 1.0);
  leakage_fallback.assign(num_groups, 0);
  for (size_t g = 0; g < num_groups; ++g)
  {
    double outgoing_leakage = 0.0;
    for (size_t f = 0; f < cell_num_faces; ++f)
      if (orientations[f] == FOOUTGOING)
        outgoing_leakage += leakage[f][g];

    const double raw_removal = outgoing_leakage + sigma_t[g] * projected_integral[g];
    const double removal_tolerance = 1.0e-12 * std::abs(source[g]);
    OpenSnLogicalErrorIf(not std::isfinite(raw_removal) or raw_removal < -removal_tolerance,
                         GetName() +
                           ": near-source ray tracing produced an invalid removal for "
                           "cell " +
                           std::to_string(cell_global_id) + ", group " +
                           std::to_string(first_group + g) + ".");

    const bool use_leakage_fallback = raw_removal <= removal_tolerance and source[g] > 0.0;
    alpha[g] = use_leakage_fallback ? 1.0 : (raw_removal > 0.0 ? source[g] / raw_removal : 1.0);
    leakage_fallback[g] = use_leakage_fallback ? 1 : 0;
    OpenSnLogicalErrorIf(not std::isfinite(alpha[g]) or alpha[g] < 0.0,
                         GetName() +
                           ": near-source conservation produced an invalid scale "
                           "factor for cell " +
                           std::to_string(cell_global_id) + ", group " +
                           std::to_string(first_group + g) + ".");

    const double relative_change = std::abs(alpha[g] - 1.0);
    constexpr double significant_relative_change = 0.01;
    if (relative_change > significant_relative_change)
    {
      cell_current_mismatched = true;
      ++summary.mismatched_cell_group_count;
      summary.original_outgoing_sum += raw_removal;
      summary.outgoing_change_sum += relative_change * raw_removal;
      summary.max_relative_outgoing_change =
        std::max(summary.max_relative_outgoing_change, relative_change);
    }

    if (use_leakage_fallback)
    {
      // The removal vanishes although the cell has a source: the outgoing faces share the
      // source equally.
      size_t outgoing_face_count = 0;
      for (size_t f = 0; f < cell_num_faces; ++f)
        if (orientations[f] == FOOUTGOING)
          ++outgoing_face_count;
      OpenSnLogicalErrorIf(outgoing_face_count == 0,
                           GetName() + ": near-source cell " + std::to_string(cell_global_id) +
                             " has a positive source but no outgoing face.");

      const double face_share = source[g] / static_cast<double>(outgoing_face_count);
      for (size_t f = 0; f < cell_num_faces; ++f)
        if (orientations[f] == FOOUTGOING)
          leakage[f][g] = face_share;
    }
    else
    {
      // Apply the shared correction to the leakage.
      for (size_t f = 0; f < cell_num_faces; ++f)
        if (orientations[f] == FOOUTGOING)
          leakage[f][g] *= alpha[g];
    }

    for (size_t f = 0; f < cell_num_faces; ++f)
      if (vacuum_boundary_faces[f] and orientations[f] == FOOUTGOING)
      {
        out_flow += leakage[f][g];
        out_flow_by_group[first_group + g] += leakage[f][g];
      }

    // What is left of the cell balance after the correction, relative to what enters the cell.
    double corrected_outflow = 0.0;
    for (size_t f = 0; f < cell_num_faces; ++f)
      if (orientations[f] == FOOUTGOING)
        corrected_outflow += leakage[f][g];
    const double residual =
      source[g] - corrected_outflow - alpha[g] * sigma_t[g] * projected_integral[g];
    const double relative_residual = source[g] > 0.0 ? std::abs(residual) / source[g] : 0.0;

    summary.min_alpha = std::min(summary.min_alpha, alpha[g]);
    summary.max_alpha = std::max(summary.max_alpha, alpha[g]);
    size_t band = 0;
    while (band < ConservationSummary::alpha_bands.size() and
           relative_change >= ConservationSummary::alpha_bands[band])
      ++band;
    ++summary.alpha_histogram[band];
    if (use_leakage_fallback)
      ++summary.leakage_fallback_count;
    summary.max_balance_residual = std::max(summary.max_balance_residual, relative_residual);
    if (relative_change > summary.largest_change)
    {
      summary.largest_change = relative_change;
      summary.largest_change_cell = cell_global_id;
      summary.largest_change_group = first_group + g;
      summary.largest_change_alpha = alpha[g];
    }
    if (summary.keep_cells)
    {
      summary.cell_alphas.push_back(alpha[g]);
      summary.cell_residuals.push_back(relative_residual);
    }
  }
  ++summary.num_cells;
  if (summary.keep_cells)
    summary.cell_ids.push_back(cell_global_id);

  if (cell_current_mismatched)
    ++summary.mismatched_cell_count;
}

namespace
{
/// Flags of a cell in PackedRayTracedCells.
constexpr std::uint64_t IS_SOURCE_FLAG = 1;
constexpr std::uint64_t IS_EXACT_NEIGHBOR_FLAG = 2;
constexpr std::uint64_t INTEGRATED_EXACTLY_FLAG = 4;

/// Number of ranks that correct the ray-traced cells, each in a contiguous range of groups.
size_t
NumCorrectionRanks(const size_t num_groups)
{
  return std::min(num_groups, static_cast<size_t>(opensn::mpi_comm.size()));
}

/// First group corrected by rank @p rank of @p num_correction_ranks; @p num_correction_ranks
/// itself gives @p num_groups.
size_t
CorrectionFirstGroup(const size_t rank, const size_t num_correction_ranks, const size_t num_groups)
{
  return rank * num_groups / num_correction_ranks;
}
} // namespace

void
UncollidedProblem::PackRayTracedCells(const SourcePoint& source_point,
                                      const size_t begin,
                                      const std::vector<RawNearSourceCell>& raw_cells,
                                      PackedRayTracedCells& packed)
{
  constexpr auto FOINCOMING = FaceOrientation::INCOMING;
  constexpr auto FOOUTGOING = FaceOrientation::OUTGOING;
  constexpr std::uint64_t no_neighbor = std::numeric_limits<std::uint64_t>::max();

  const auto& sdm = *discretization_;
  const std::vector<double>& strength = source_point.strength;
  auto& local_keys = packed.keys;
  const size_t num_correction_ranks = NumCorrectionRanks(num_groups_);
  packed.values.resize(num_correction_ranks);
  // Appends the entries of the groups of each correcting rank to its values.
  const auto PushByRank = [&packed, num_correction_ranks, this](const auto& by_group)
  {
    for (size_t owner = 0; owner < num_correction_ranks; ++owner)
      for (size_t g = CorrectionFirstGroup(owner, num_correction_ranks, num_groups_);
           g < CorrectionFirstGroup(owner + 1, num_correction_ranks, num_groups_);
           ++g)
        packed.values[owner].push_back(by_group[g]);
  };

  // What the correction needs from each cell, in the order of near_spls_. Integers: global id,
  // number of faces, flags, and for each face its orientation, whether it is a vacuum boundary
  // face, the global id of the cell beyond it and the index of the face in that cell. Reals, for
  // the groups of each correcting rank: the ray-traced leakage of each face and group, then the
  // integral of the projected flux, the total cross section and the point-source rate for each
  // group, then the fraction of the source emitted into the cell.
  std::vector<double> projected_integral(num_groups_);
  std::vector<double> source(num_groups_);
  for (size_t k = 0; k < raw_cells.size(); ++k)
  {
    const size_t c = near_spls_[begin + k];
    const Cell& cell = grid_->GetLocalCell(c);
    const auto& raw = raw_cells[k];
    const size_t cell_num_faces = cell.faces.size();

    local_keys.push_back(cell.global_id);
    local_keys.push_back(cell_num_faces);
    local_keys.push_back((raw.is_source_cell ? IS_SOURCE_FLAG : 0) |
                         (raw.is_exact_neighbor ? IS_EXACT_NEIGHBOR_FLAG : 0) |
                         (raw.integrated_exactly ? INTEGRATED_EXACTLY_FLAG : 0));
    for (size_t f = 0; f < cell_num_faces; ++f)
    {
      const auto& face = cell.faces[f];
      const auto orientation = cell_face_orientations_[c][f];
      local_keys.push_back(orientation == FOOUTGOING ? 2 : (orientation == FOINCOMING ? 1 : 0));
      local_keys.push_back(
        not face.has_neighbor and not IsReflectingBoundary(face.neighbor_id) ? 1 : 0);
      local_keys.push_back(face.has_neighbor ? face.neighbor_id : no_neighbor);
      local_keys.push_back(face.has_neighbor ? static_cast<std::uint64_t>(
                                                 face.GetNeighborAdjacentFaceIndex(grid_.get()))
                                             : 0);
      PushByRank(raw.leakage[f]);
    }

    const auto& IntV_shapeI = unit_cell_matrices_[c].intV_shapeI;
    for (size_t g = 0; g < num_groups_; ++g)
    {
      projected_integral[g] = 0.0;
      for (size_t i = 0; i < raw.phi[g].Rows(); ++i)
        projected_integral[g] += IntV_shapeI(i) * raw.phi[g](i);
    }
    PushByRank(projected_integral);
    PushByRank(cell_transport_views_[c].GetXS().GetSigmaTotal());
    // Each cell of the source receives the fraction of the source emitted into the solid angle
    // it subtends.
    const double angle_fraction =
      raw.is_source_cell ? SubtendedAngleFraction(cell, source_point.location) : 0.0;
    for (size_t g = 0; g < num_groups_; ++g)
      source[g] = strength[g] * angle_fraction;
    PushByRank(source);
    for (auto& values : packed.values)
      values.push_back(angle_fraction);

    // The projected flux, which CorrectRayTracedCells scales.
    for (size_t g = 0; g < num_groups_; ++g)
      for (size_t i = 0; i < raw.phi[g].Rows(); ++i)
        destination_phi_[sdm.MapDOFLocal(cell, i) * num_groups_ + g] = raw.phi[g](i);
  }
}

void
UncollidedProblem::CorrectRayTracedCells(const SourcePoint& source_point,
                                         PackedRayTracedCells&& packed,
                                         ConservationSummary& summary,
                                         double& source_angle_fraction,
                                         size_t& exact_neighbor_count,
                                         size_t& exact_neighbor_fallback_count,
                                         size_t& num_cells)
{
  CALI_CXX_MARK_SCOPE("CorrectRayTracedCells");

  constexpr auto FOINCOMING = FaceOrientation::INCOMING;
  constexpr auto FOOUTGOING = FaceOrientation::OUTGOING;
  constexpr auto FOPARALLEL = FaceOrientation::PARALLEL;
  constexpr std::uint64_t no_neighbor = std::numeric_limits<std::uint64_t>::max();
  constexpr size_t no_cell = std::numeric_limits<size_t>::max();

  const size_t num_local_cells = near_spls_.size();
  const auto num_ranks = static_cast<size_t>(opensn::mpi_comm.size());
  const auto rank = static_cast<size_t>(opensn::mpi_comm.rank());
  // The ranks below num_correction_ranks each correct the groups first_group to
  // first_group + num_owned_groups - 1 of every cell.
  const size_t num_correction_ranks = NumCorrectionRanks(num_groups_);
  const bool corrects = rank < num_correction_ranks;
  const size_t first_group =
    corrects ? CorrectionFirstGroup(rank, num_correction_ranks, num_groups_) : 0;
  const size_t num_owned_groups =
    corrects ? CorrectionFirstGroup(rank + 1, num_correction_ranks, num_groups_) - first_group : 0;
  const auto OwnedGroupCount = [num_correction_ranks, this](const size_t owner)
  {
    return CorrectionFirstGroup(owner + 1, num_correction_ranks, num_groups_) -
           CorrectionFirstGroup(owner, num_correction_ranks, num_groups_);
  };

  // Taken over, so that its storage is released once sent.
  auto local = std::move(packed);
  local.values.resize(num_correction_ranks);

  // Sizes of what each rank holds: its number of cells, its keys and its values for each
  // correcting rank. Every message must fit an int count.
  const size_t stride = 2 + num_correction_ranks;
  std::vector<std::uint64_t> local_sizes = {num_local_cells, local.keys.size()};
  for (const auto& values : local.values)
    local_sizes.push_back(values.size());
  std::vector<std::uint64_t> sizes(num_ranks * stride, 0);
  opensn::mpi_comm.all_gather(
    local_sizes.data(), static_cast<int>(stride), sizes.data(), static_cast<int>(stride));
  // Only what goes to another rank is a message: a rank keeps its own keys, values and scale
  // factors, so that nothing is limited on one rank. Rank r sends its keys and its values in
  // the groups of each other correcting rank, and receives from it the scale factors of its
  // cells in those groups.
  constexpr auto max_count = static_cast<std::uint64_t>(std::numeric_limits<int>::max());
  bool fits = true;
  for (size_t r = 0; r < num_ranks; ++r)
    for (size_t owner = 0; owner < num_correction_ranks; ++owner)
      if (owner != r)
        fits = fits and sizes[r * stride + 1] <= max_count and
               sizes[r * stride + 2 + owner] <= max_count and
               sizes[r * stride] * OwnedGroupCount(owner) <= max_count;
  std::uint64_t all_cells = 0;
  for (size_t r = 0; r < num_ranks; ++r)
    all_cells += sizes[r * stride];
  // The diagnostics of each correcting rank other than rank 0 go to rank 0 in one message.
  if (summary.keep_cells)
    for (size_t owner = 1; owner < num_correction_ranks; ++owner)
      fits = fits and all_cells * OwnedGroupCount(owner) <= max_count;
  OpenSnLogicalErrorIf(not fits,
                       GetName() + ": too much ray-traced data on one rank for the conservation "
                                   "correction; use more ranks.");
  // First cell of each rank in the order of the correcting ranks: rank after rank.
  std::vector<size_t> rank_first_cell(num_ranks + 1, 0);
  for (size_t r = 0; r < num_ranks; ++r)
    rank_first_cell[r + 1] = rank_first_cell[r] + sizes[r * stride];
  const size_t total_cells = rank_first_cell[num_ranks];
  num_cells = total_cells;

  // Each correcting rank receives the keys of every rank and the values of every rank in its
  // groups.
  constexpr int keys_tag = 7652;
  constexpr int values_tag = 7653;
  constexpr int alpha_tag = 7654;
  constexpr int diagnostics_tag = 7655;
  std::vector<std::vector<std::uint64_t>> rank_keys(corrects ? num_ranks : 0);
  std::vector<std::vector<double>> rank_values(corrects ? num_ranks : 0);
  {
    std::vector<mpi::Request> requests;
    if (corrects)
      for (size_t r = 0; r < num_ranks; ++r)
        if (r != rank)
        {
          rank_keys[r].resize(sizes[r * stride + 1]);
          rank_values[r].resize(sizes[r * stride + 2 + rank]);
          if (not rank_keys[r].empty())
            requests.push_back(opensn::mpi_comm.irecv(static_cast<int>(r),
                                                      mpi::Tag{keys_tag},
                                                      rank_keys[r].data(),
                                                      static_cast<int>(rank_keys[r].size())));
          if (not rank_values[r].empty())
            requests.push_back(opensn::mpi_comm.irecv(static_cast<int>(r),
                                                      mpi::Tag{values_tag},
                                                      rank_values[r].data(),
                                                      static_cast<int>(rank_values[r].size())));
        }
    for (size_t owner = 0; owner < num_correction_ranks; ++owner)
      if (owner != rank)
      {
        if (not local.keys.empty())
          requests.push_back(opensn::mpi_comm.isend(static_cast<int>(owner),
                                                    mpi::Tag{keys_tag},
                                                    local.keys.data(),
                                                    static_cast<int>(local.keys.size())));
        if (not local.values[owner].empty())
          requests.push_back(opensn::mpi_comm.isend(static_cast<int>(owner),
                                                    mpi::Tag{values_tag},
                                                    local.values[owner].data(),
                                                    static_cast<int>(local.values[owner].size())));
      }
    mpi::wait_all(requests);
  }
  if (corrects)
  {
    rank_keys[rank] = std::move(local.keys);
    rank_values[rank] = std::move(local.values[rank]);
  }
  local = PackedRayTracedCells();

  // Scale factor of each cell and owned group, in the order of the cells of all ranks.
  std::vector<double> owned_alpha;
  ConservationSummary owned_summary;
  owned_summary.keep_cells = summary.keep_cells;
  // Position, in the order of correction, of the pair with the largest change in owned_summary.
  size_t largest_change_position = no_cell;
  RunOnEveryRank(
    [&]()
    {
      if (not corrects)
        return;

      // The cells of all ranks, rank after rank. The faces of cell n are face_begin[n] to
      // face_begin[n + 1] - 1, and its values in the owned groups start at cell_values[n]: the
      // leakage of each face and group, then the projected-flux integral, the total cross
      // section and the source of each group, then the fraction of the source emitted into it.
      std::vector<std::uint64_t> global_ids;
      std::vector<std::uint8_t> flags;
      std::vector<size_t> face_begin = {0};
      std::vector<FaceOrientation> face_orientations;
      std::vector<char> face_vacuum;
      std::vector<std::uint64_t> face_neighbors;
      std::vector<std::uint32_t> face_neighbor_faces;
      std::vector<double*> cell_values;
      global_ids.reserve(total_cells);
      flags.reserve(total_cells);
      face_begin.reserve(total_cells + 1);
      cell_values.reserve(total_cells);
      for (size_t r = 0; r < num_ranks; ++r)
      {
        const auto& keys = rank_keys[r];
        auto& values = rank_values[r];
        size_t key = 0;
        size_t value = 0;
        while (key + 3 <= keys.size())
        {
          global_ids.push_back(keys[key++]);
          const size_t cell_num_faces = keys[key++];
          flags.push_back(static_cast<std::uint8_t>(keys[key++]));
          OpenSnLogicalErrorIf(key + 4 * cell_num_faces > keys.size(),
                               GetName() + ": the ray-traced cells received are inconsistent.");
          for (size_t f = 0; f < cell_num_faces; ++f)
          {
            const auto orientation = keys[key++];
            face_orientations.push_back(
              orientation == 2 ? FOOUTGOING : (orientation == 1 ? FOINCOMING : FOPARALLEL));
            face_vacuum.push_back(keys[key++] != 0 ? 1 : 0);
            face_neighbors.push_back(keys[key++]);
            face_neighbor_faces.push_back(static_cast<std::uint32_t>(keys[key++]));
          }
          face_begin.push_back(face_orientations.size());
          cell_values.push_back(values.data() + value);
          value += (cell_num_faces + 3) * num_owned_groups + 1;
        }
        OpenSnLogicalErrorIf(key != keys.size() or value != values.size() or
                               global_ids.size() != rank_first_cell[r + 1],
                             GetName() + ": the ray-traced cells received are inconsistent.");
        std::vector<std::uint64_t>().swap(rank_keys[r]);
      }

      // The cell beyond each face, by position.
      std::vector<std::pair<std::uint64_t, size_t>> by_global_id(total_cells);
      for (size_t n = 0; n < total_cells; ++n)
        by_global_id[n] = {global_ids[n], n};
      std::sort(by_global_id.begin(), by_global_id.end());
      std::vector<size_t> face_neighbor_cells(face_neighbors.size(), no_cell);
      for (size_t k = 0; k < face_neighbors.size(); ++k)
        if (face_neighbors[k] != no_neighbor)
        {
          const auto found =
            std::lower_bound(by_global_id.begin(),
                             by_global_id.end(),
                             std::pair<std::uint64_t, size_t>{face_neighbors[k], 0});
          OpenSnLogicalErrorIf(found == by_global_id.end() or found->first != face_neighbors[k],
                               GetName() + ": cell " + std::to_string(face_neighbors[k]) +
                                 " is next to a ray-traced cell but was not ray traced.");
          face_neighbor_cells[k] = found->second;
        }
      std::vector<std::pair<std::uint64_t, size_t>>().swap(by_global_id);
      std::vector<std::uint64_t>().swap(face_neighbors);

      // Number of incoming faces of each cell whose upwind cell has not been corrected yet.
      std::vector<size_t> pending_inflows(total_cells, 0);
      for (size_t n = 0; n < total_cells; ++n)
        for (size_t k = face_begin[n]; k < face_begin[n + 1]; ++k)
          if (face_orientations[k] == FOINCOMING and face_neighbor_cells[k] != no_cell)
            ++pending_inflows[n];

      // Correct the cells from the source outward: a cell is ready once the cells upwind of it
      // are corrected. Among the ready cells the lowest global id goes first, so that the order,
      // and with it the round-off of the totals, does not depend on the partitioning.
      using ReadyCell = std::pair<std::uint64_t, size_t>;
      std::priority_queue<ReadyCell, std::vector<ReadyCell>, std::greater<>> ready;
      for (size_t n = 0; n < total_cells; ++n)
        if (pending_inflows[n] == 0)
          ready.emplace(global_ids[n], n);

      const size_t num_groups = num_owned_groups;
      owned_alpha.assign(total_cells * num_groups, 1.0);
      std::vector<FaceOrientation> orientations;
      std::vector<bool> vacuum_boundary_faces;
      std::vector<std::vector<double>> leakage;
      std::vector<double> projected_integral(num_groups);
      std::vector<double> sigma_t(num_groups);
      std::vector<double> source(num_groups);
      std::vector<double> alpha;
      std::vector<char> leakage_fallback;
      size_t num_corrected = 0;
      while (not ready.empty())
      {
        const size_t n = ready.top().second;
        ready.pop();
        const size_t cell_num_faces = face_begin[n + 1] - face_begin[n];
        double* const values = cell_values[n];

        orientations.assign(face_orientations.begin() + static_cast<std::ptrdiff_t>(face_begin[n]),
                            face_orientations.begin() +
                              static_cast<std::ptrdiff_t>(face_begin[n + 1]));
        vacuum_boundary_faces.resize(cell_num_faces);
        leakage.resize(cell_num_faces);
        for (size_t f = 0; f < cell_num_faces; ++f)
        {
          const size_t k = face_begin[n] + f;
          vacuum_boundary_faces[f] = face_vacuum[k] != 0;
          // The leakage in through an incoming face is the corrected leakage of the upwind cell.
          // Nothing enters through a boundary face.
          const double* face_leakage = values + f * num_groups;
          if (face_orientations[k] == FOINCOMING and face_neighbor_cells[k] != no_cell)
          {
            const size_t upwind = face_neighbor_cells[k];
            const size_t upwind_face = face_begin[upwind] + face_neighbor_faces[k];
            OpenSnLogicalErrorIf(face_neighbor_faces[k] >=
                                     face_begin[upwind + 1] - face_begin[upwind] or
                                   face_orientations[upwind_face] != FOOUTGOING,
                                 GetName() + ": cells " + std::to_string(global_ids[n]) + " and " +
                                   std::to_string(global_ids[upwind]) +
                                   " disagree on the orientation of their common face.");
            face_leakage = cell_values[upwind] + face_neighbor_faces[k] * num_groups;
          }
          leakage[f].assign(face_leakage, face_leakage + num_groups);
        }
        const double* per_group = values + cell_num_faces * num_groups;
        projected_integral.assign(per_group, per_group + num_groups);
        sigma_t.assign(per_group + num_groups, per_group + 2 * num_groups);
        source.assign(per_group + 2 * num_groups, per_group + 3 * num_groups);

        // The totals that do not depend on the group are kept by the rank that corrects the
        // first groups, rank 0.
        if (rank == 0)
        {
          const auto cell_flags = static_cast<std::uint64_t>(flags[n]);
          if ((cell_flags & IS_EXACT_NEIGHBOR_FLAG) != 0)
            ++((cell_flags & INTEGRATED_EXACTLY_FLAG) != 0 ? exact_neighbor_count
                                                           : exact_neighbor_fallback_count);
          if ((cell_flags & IS_SOURCE_FLAG) != 0)
          {
            source_angle_fraction += per_group[3 * num_groups];
            if ((cell_flags & INTEGRATED_EXACTLY_FLAG) == 0)
              log.Log0Warning() << GetName() << ": cell " << global_ids[n]
                                << " containing the point source at "
                                << source_point.location.PrintStr()
                                << " has a face that is not directly visible from the source. "
                                   "Its flux is projected from quadrature points, which is "
                                   "inaccurate near the source.";
          }
        }

        const double largest_change = owned_summary.largest_change;
        CorrectCellBalance(global_ids[n],
                           orientations,
                           vacuum_boundary_faces,
                           sigma_t,
                           projected_integral,
                           source,
                           leakage,
                           alpha,
                           leakage_fallback,
                           owned_summary,
                           out_flow_,
                           out_flow_by_group_,
                           first_group);
        if (owned_summary.largest_change != largest_change)
          largest_change_position = num_corrected;
        // The corrected leakage out of the cell is what the cells downwind of it read.
        for (size_t f = 0; f < cell_num_faces; ++f)
          if (orientations[f] == FOOUTGOING)
            std::copy(leakage[f].begin(), leakage[f].end(), values + f * num_groups);
        std::copy(alpha.begin(),
                  alpha.end(),
                  owned_alpha.begin() + static_cast<std::ptrdiff_t>(n * num_groups));
        ++num_corrected;

        for (size_t k = face_begin[n]; k < face_begin[n + 1]; ++k)
          if (face_orientations[k] == FOOUTGOING and face_neighbor_cells[k] != no_cell)
          {
            const size_t downwind = face_neighbor_cells[k];
            if (--pending_inflows[downwind] == 0)
              ready.emplace(global_ids[downwind], downwind);
          }
      }
      OpenSnLogicalErrorIf(num_corrected != total_cells,
                           GetName() +
                             ": the cells cannot be ordered outward from the point "
                             "source at " +
                             source_point.location.PrintStr() +
                             " because their face orientations form a cycle.");
    });
  rank_values.clear();

  // Every rank receives the scale factors of its cells from each correcting rank.
  std::vector<double> local_alpha;
  if (num_ranks == 1)
    local_alpha = std::move(owned_alpha);
  else
  {
    local_alpha.assign(num_local_cells * num_groups_, 1.0);
    std::vector<std::vector<double>> received(num_correction_ranks);
    std::vector<mpi::Request> requests;
    for (size_t owner = 0; owner < num_correction_ranks; ++owner)
      if (owner != rank and num_local_cells > 0)
      {
        received[owner].resize(num_local_cells * OwnedGroupCount(owner));
        requests.push_back(opensn::mpi_comm.irecv(static_cast<int>(owner),
                                                  mpi::Tag{alpha_tag},
                                                  received[owner].data(),
                                                  static_cast<int>(received[owner].size())));
      }
    if (corrects)
      for (size_t r = 0; r < num_ranks; ++r)
      {
        const size_t count = (rank_first_cell[r + 1] - rank_first_cell[r]) * num_owned_groups;
        if (r != rank and count > 0)
          requests.push_back(
            opensn::mpi_comm.isend(static_cast<int>(r),
                                   mpi::Tag{alpha_tag},
                                   owned_alpha.data() + rank_first_cell[r] * num_owned_groups,
                                   static_cast<int>(count)));
      }
    mpi::wait_all(requests);
    for (size_t owner = 0; owner < num_correction_ranks; ++owner)
    {
      const size_t owner_first_group =
        CorrectionFirstGroup(owner, num_correction_ranks, num_groups_);
      const size_t owner_num_groups = OwnedGroupCount(owner);
      const double* alpha = owner == rank
                              ? owned_alpha.data() + rank_first_cell[rank] * owner_num_groups
                              : received[owner].data();
      for (size_t n = 0; n < num_local_cells; ++n)
        for (size_t g = 0; g < owner_num_groups; ++g)
          local_alpha[n * num_groups_ + owner_first_group + g] = alpha[n * owner_num_groups + g];
    }
  }

  // Totals of the correction on rank 0. A cell counts as corrected by more than 1% when one of its
  // groups is, which the rank that owns the cell sees from its scale factors.
  {
    constexpr double significant_relative_change = 0.01;
    std::uint64_t mismatched_cells = 0;
    for (size_t n = 0; n < num_local_cells; ++n)
      for (size_t g = 0; g < num_groups_; ++g)
        if (std::abs(local_alpha[n * num_groups_ + g] - 1.0) > significant_relative_change)
        {
          ++mismatched_cells;
          break;
        }
    if (num_ranks > 1)
      opensn::mpi_comm.all_reduce(mismatched_cells, mpi::op::sum<std::uint64_t>());
    std::array<double, 9> reals = {owned_summary.original_outgoing_sum,
                                   owned_summary.outgoing_change_sum,
                                   owned_summary.max_relative_outgoing_change,
                                   owned_summary.min_alpha,
                                   owned_summary.max_alpha,
                                   owned_summary.max_balance_residual,
                                   owned_summary.largest_change,
                                   owned_summary.largest_change_alpha,
                                   0.0};
    std::array<std::uint64_t, 10> counts = {owned_summary.mismatched_cell_group_count,
                                            owned_summary.leakage_fallback_count,
                                            owned_summary.largest_change_cell,
                                            owned_summary.largest_change_group,
                                            largest_change_position,
                                            0,
                                            0,
                                            0,
                                            0,
                                            0};
    for (size_t band = 0; band < owned_summary.alpha_histogram.size(); ++band)
      counts[5 + band] = owned_summary.alpha_histogram[band];
    std::vector<double> all_reals;
    std::vector<std::uint64_t> all_counts;
    if (rank == 0)
    {
      all_reals.resize(num_ranks * reals.size());
      all_counts.resize(num_ranks * counts.size());
    }
    if (num_ranks > 1)
    {
      opensn::mpi_comm.gather(reals.data(), static_cast<int>(reals.size()), all_reals.data(), 0);
      opensn::mpi_comm.gather(counts.data(), static_cast<int>(counts.size()), all_counts.data(), 0);
    }
    else
    {
      std::copy(reals.begin(), reals.end(), all_reals.begin());
      std::copy(counts.begin(), counts.end(), all_counts.begin());
    }
    if (rank == 0)
    {
      summary.mismatched_cell_count += mismatched_cells;
      summary.num_cells += total_cells;
      size_t best_position = no_cell;
      for (size_t owner = 0; owner < num_correction_ranks; ++owner)
      {
        const double* owner_reals = all_reals.data() + owner * reals.size();
        const std::uint64_t* owner_counts = all_counts.data() + owner * counts.size();
        summary.original_outgoing_sum += owner_reals[0];
        summary.outgoing_change_sum += owner_reals[1];
        summary.max_relative_outgoing_change =
          std::max(summary.max_relative_outgoing_change, owner_reals[2]);
        summary.min_alpha = std::min(summary.min_alpha, owner_reals[3]);
        summary.max_alpha = std::max(summary.max_alpha, owner_reals[4]);
        summary.max_balance_residual = std::max(summary.max_balance_residual, owner_reals[5]);
        summary.mismatched_cell_group_count += owner_counts[0];
        summary.leakage_fallback_count += owner_counts[1];
        for (size_t band = 0; band < summary.alpha_histogram.size(); ++band)
          summary.alpha_histogram[band] += owner_counts[5 + band];
        // The first pair, in the order of correction and of the groups, with the largest change.
        const bool larger = owner_reals[6] > summary.largest_change;
        const bool earlier =
          owner_reals[6] == summary.largest_change and owner_counts[4] < best_position;
        if (owner_reals[6] > 0.0 and (larger or earlier))
        {
          summary.largest_change = owner_reals[6];
          summary.largest_change_alpha = owner_reals[7];
          summary.largest_change_cell = owner_counts[2];
          summary.largest_change_group = owner_counts[3];
          best_position = owner_counts[4];
        }
      }
    }
  }

  // The diagnostics file lists the scale factor and residual of every cell and group on rank 0,
  // in the order of correction.
  if (summary.keep_cells)
  {
    std::vector<std::vector<double>> owner_alphas(rank == 0 ? num_correction_ranks : 0);
    std::vector<std::vector<double>> owner_residuals(rank == 0 ? num_correction_ranks : 0);
    std::vector<mpi::Request> requests;
    if (rank == 0)
    {
      owner_alphas[0] = std::move(owned_summary.cell_alphas);
      owner_residuals[0] = std::move(owned_summary.cell_residuals);
      for (size_t owner = 1; owner < num_correction_ranks; ++owner)
      {
        owner_alphas[owner].resize(total_cells * OwnedGroupCount(owner));
        owner_residuals[owner].resize(total_cells * OwnedGroupCount(owner));
        if (not owner_alphas[owner].empty())
        {
          requests.push_back(opensn::mpi_comm.irecv(static_cast<int>(owner),
                                                    mpi::Tag{diagnostics_tag},
                                                    owner_alphas[owner].data(),
                                                    static_cast<int>(owner_alphas[owner].size())));
          requests.push_back(
            opensn::mpi_comm.irecv(static_cast<int>(owner),
                                   mpi::Tag{diagnostics_tag + 1},
                                   owner_residuals[owner].data(),
                                   static_cast<int>(owner_residuals[owner].size())));
        }
      }
    }
    else if (corrects and not owned_summary.cell_alphas.empty())
    {
      requests.push_back(
        opensn::mpi_comm.isend(0,
                               mpi::Tag{diagnostics_tag},
                               owned_summary.cell_alphas.data(),
                               static_cast<int>(owned_summary.cell_alphas.size())));
      requests.push_back(
        opensn::mpi_comm.isend(0,
                               mpi::Tag{diagnostics_tag + 1},
                               owned_summary.cell_residuals.data(),
                               static_cast<int>(owned_summary.cell_residuals.size())));
    }
    mpi::wait_all(requests);
    if (rank == 0)
    {
      summary.cell_ids.insert(
        summary.cell_ids.end(), owned_summary.cell_ids.begin(), owned_summary.cell_ids.end());
      for (size_t n = 0; n < total_cells; ++n)
        for (size_t owner = 0; owner < num_correction_ranks; ++owner)
        {
          const size_t owner_num_groups = OwnedGroupCount(owner);
          for (size_t g = 0; g < owner_num_groups; ++g)
          {
            summary.cell_alphas.push_back(owner_alphas[owner][n * owner_num_groups + g]);
            summary.cell_residuals.push_back(owner_residuals[owner][n * owner_num_groups + g]);
          }
        }
    }
  }

  // Apply the correction to the projected flux. Where the outgoing faces share the source
  // equally the factor is one and the flux is kept.
  const auto& sdm = *discretization_;
  for (size_t n = 0; n < num_local_cells; ++n)
  {
    const Cell& cell = grid_->GetLocalCell(near_spls_[n]);
    const size_t cell_num_nodes = sdm.GetCellNumNodes(cell);
    for (size_t g = 0; g < num_groups_; ++g)
    {
      const double alpha = local_alpha[n * num_groups_ + g];
      for (size_t i = 0; i < cell_num_nodes; ++i)
        destination_phi_[sdm.MapDOFLocal(cell, i) * num_groups_ + g] *= alpha;
    }
  }
}

void
UncollidedProblem::KeepRayTracedCells(const SourcePoint& source_point,
                                      const size_t begin,
                                      const std::vector<RawNearSourceCell>& raw_cells,
                                      double& source_angle_fraction,
                                      std::array<std::uint64_t, 3>& counts)
{
  const auto& sdm = *discretization_;
  // Each rank works on its own cells and nothing but the totals leaves it.
  counts[2] += raw_cells.size();
  for (size_t k = 0; k < raw_cells.size(); ++k)
  {
    const size_t c = near_spls_[begin + k];
    const Cell& cell = grid_->GetLocalCell(c);
    const auto& raw = raw_cells[k];

    if (raw.is_exact_neighbor)
      ++counts[raw.integrated_exactly ? 0 : 1];
    if (raw.is_source_cell)
    {
      source_angle_fraction += SubtendedAngleFraction(cell, source_point.location);
      if (not raw.integrated_exactly)
        log.LogAllWarning() << GetName() << ": cell " << cell.global_id
                            << " containing the point source at "
                            << source_point.location.PrintStr()
                            << " has a face that is not directly visible from the source. Its "
                               "flux is projected from quadrature points, which is inaccurate "
                               "near the source.";
    }

    // What leaves the domain is the ray-traced leakage through the boundary, as it is.
    for (size_t f = 0; f < cell.faces.size(); ++f)
      if (cell_face_orientations_[c][f] == FaceOrientation::OUTGOING and
          not cell.faces[f].has_neighbor and not IsReflectingBoundary(cell.faces[f].neighbor_id))
        for (size_t g = 0; g < num_groups_; ++g)
        {
          out_flow_ += raw.leakage[f][g];
          out_flow_by_group_[g] += raw.leakage[f][g];
        }

    for (size_t g = 0; g < num_groups_; ++g)
      for (size_t i = 0; i < raw.phi[g].Rows(); ++i)
        destination_phi_[sdm.MapDOFLocal(cell, i) * num_groups_ + g] = raw.phi[g](i);
  }
}

void
UncollidedProblem::TraceNearSourceCell(const SourcePoint& source_point,
                                       const size_t c,
                                       const bool is_exact_neighbor,
                                       RawNearSourceCell& raw)
{
  const auto& sdm = *discretization_;
  const Vector3& pt_loc = source_point.location;
  constexpr auto FOOUTGOING = FaceOrientation::OUTGOING;

  const Cell& cell = grid_->GetLocalCell(c);

  // Cell mapping
  auto coord_sys = grid_->GetCoordinateSystem();
  auto swf = SpatialWeightFunction::FromCoordinateType(coord_sys);
  const auto& cell_mapping = sdm.GetCellMapping(cell);
  const size_t cell_num_faces = cell.faces.size();
  const size_t cell_num_nodes = cell_mapping.GetNumNodes();
  const auto fe_vol_data = cell_mapping.MakeVolumetricFiniteElementData();

  // RHS contributions for bulk region cells adjacent to a raytraced cell.
  auto& cell_bulk_rhs = raw.bulk_rhs;
  auto& bulk_face_rhs_weights = raw.bulk_face_rhs_weights;
  cell_bulk_rhs.clear();
  bulk_face_rhs_weights.assign(cell_num_faces, {});

  // The flux is singular at a point source, so neither the least-squares projection nor the
  // face quadrature resolves it in the cell that contains the source. That cell instead gets
  // its exact cell-average flux and exact face leakages. Optionally, so do its vertex
  // neighbors.
  std::optional<ExactCellIntegrals> exact_integrals;
  const bool is_source_cell =
    std::any_of(source_point.subscribers.begin(),
                source_point.subscribers.end(),
                [c](const auto& subscriber) { return subscriber.cell_local_id == c; });
  if (is_source_cell or is_exact_neighbor)
    exact_integrals = IntegrateCellExactly(cell, source_point);
  raw.is_source_cell = is_source_cell;
  raw.is_exact_neighbor = is_exact_neighbor;
  raw.integrated_exactly = exact_integrals.has_value();

  // Compute leakages
  auto& cell_leakage = raw.leakage;
  cell_leakage.resize(cell_num_faces);
  std::vector<double> face_leakage;
  for (size_t f = 0; f < cell_num_faces; ++f)
  {
    const auto orientation = cell_face_orientations_[c][f];
    face_leakage.assign(num_groups_, 0.);

    // Compute leakage out of outgoing face
    if (orientation == FOOUTGOING)
    {
      // Face data
      const auto& face = cell.faces[f];

      const Vector3& normal = face.normal;
      const auto fe_srf_data = cell_mapping.MakeSurfaceFiniteElementData(f);
      std::vector<std::vector<double>> face_fluxes;
      std::vector<double> face_omega_n_jxw;
      face_fluxes.reserve(fe_srf_data.GetQuadraturePointIndices().size());
      face_omega_n_jxw.reserve(fe_srf_data.GetQuadraturePointIndices().size());

      for (const auto& qp : fe_srf_data.GetQuadraturePointIndices())
      {
        const auto& qp_xyz = fe_srf_data.QPointXYZ(qp);
        const auto omega = ComputeOmega(pt_loc, qp_xyz);
        const auto phi_qp = RaytraceLine(cell, qp_xyz, source_point, static_cast<int>(f));
        const double integrand = (*swf)(qp_xyz)*omega.Dot(normal) * fe_srf_data.JxW(qp);

        for (size_t g = 0; g < num_groups_; ++g)
          face_leakage[g] += phi_qp[g] * integrand;
        face_fluxes.push_back(phi_qp);
        face_omega_n_jxw.push_back(integrand);
      }

      // Scale the traced face fluxes so that the leakage through the face equals the exact
      // value. The traced values still set its distribution over face nodes.
      if (exact_integrals)
        for (size_t g = 0; g < num_groups_; ++g)
          if (face_leakage[g] > 0.0)
          {
            const double scale = exact_integrals->face_leakage[f][g] / face_leakage[g];
            for (auto& face_flux : face_fluxes)
              face_flux[g] *= scale;
            face_leakage[g] = exact_integrals->face_leakage[f][g];
          }

      if (face.has_neighbor and not ray_trace_all_cells_)
      {
        size_t neighbor_id = face.GetNeighborLocalID(grid_.get());

        // Near-source/bulk region interface
        if (cell_regions_[neighbor_id] == CellRegion::BULK)
        {
          // Face data
          const size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
          const auto fe_srf_data = cell_mapping.MakeSurfaceFiniteElementData(f);

          // Neighbor data
          const Cell& neighbor = grid_->GetLocalCell(neighbor_id);
          const auto& neighbor_mapping = sdm.GetCellMapping(neighbor);

          size_t f_ = face.GetNeighborAdjacentFaceIndex(grid_.get());
          const size_t neighbor_num_face_nodes = neighbor_mapping.GetNumFaceNodes(f_);
          double face_measure = 0.0;
          for (const auto& qp : fe_srf_data.GetQuadraturePointIndices())
            face_measure += (*swf)(fe_srf_data.QPointXYZ(qp)) * fe_srf_data.JxW(qp);
          OpenSnLogicalErrorIf(face_measure <= 0.0,
                               "Invalid surface measure on near-source cell " +
                                 std::to_string(cell.global_id) + " face " + std::to_string(f) +
                                 ".");

          for (size_t fi = 0; fi < num_face_nodes; ++fi)
          {
            const int i = cell_mapping.MapFaceNode(f, fi);

            int j = -1;
            for (size_t fj = 0; fj < neighbor_num_face_nodes; ++fj)
            {
              const int neighbor_node = neighbor_mapping.MapFaceNode(f_, fj);
              if (neighbor.vertex_ids[neighbor_node] == cell.vertex_ids[i])
              {
                j = neighbor_node;
                break;
              }
            }
            OpenSnLogicalErrorIf(j < 0,
                                 "Failed to map outgoing uncollided sweep face node from cell " +
                                   std::to_string(cell.global_id) + " face " + std::to_string(f) +
                                   " to neighbor cell " + std::to_string(neighbor.global_id) +
                                   " face " + std::to_string(f_) + ".");

            // Compute rhs for bulk region sweep
            const auto jr = sdm.MapDOFLocal(neighbor, j);
            double fallback_rhs_weight = 0.0;
            size_t qp_index = 0;
            for (const auto& qp : fe_srf_data.GetQuadraturePointIndices())
            {
              // Compute the upwind face contribution to the neighboring bulk
              // cell's RHS.  The bulk sweep later computes the cell RHS from
              // destination_phi_, and storing by the neighbor's local DOF keeps
              // this interface term independent of the current cell's local
              // face-node ordering.
              const double integrand = face_omega_n_jxw[qp_index] * fe_srf_data.ShapeValue(i, qp);

              auto& rhs_g = cell_bulk_rhs[jr];
              if (rhs_g.empty())
                rhs_g.assign(num_groups_, 0.0);

              for (size_t g = 0; g < num_groups_; ++g)
                rhs_g[g] += face_fluxes[qp_index][g] * integrand;
              fallback_rhs_weight += (*swf)(fe_srf_data.QPointXYZ(qp)) *
                                     fe_srf_data.ShapeValue(i, qp) * fe_srf_data.JxW(qp);
              ++qp_index;
            } // for qp
            bulk_face_rhs_weights[f].emplace_back(jr, fallback_rhs_weight / face_measure);
          } // for fi
        } // if neighbor_id in bulk_spls_
      } // if face.has_neighbor
    } // if outgoing

    // Save leakage through face
    cell_leakage[f] = face_leakage;
  }

  // Ray-traced solution in cell
  auto& phi = raw.phi;
  phi.assign(num_groups_, Vector<double>(cell_num_nodes, 0.));

  if (exact_integrals and is_source_cell)
  {
    // Represent the source cell by its exact cell-average flux.
    const auto& intV_shapeI = unit_cell_matrices_[c].intV_shapeI;
    const double cell_volume = std::accumulate(intV_shapeI.begin(), intV_shapeI.end(), 0.0);
    for (size_t g = 0; g < num_groups_; ++g)
      phi[g].Set(exact_integrals->volume_integral[g] / cell_volume);
  }
  else
  {
    // Mass matrix times least-squares flux vector
    for (const auto& qp : fe_vol_data.GetQuadraturePointIndices())
    {
      // Raytrace to point
      Vector3 qp_xyz = fe_vol_data.QPointXYZ(qp);

      std::vector<double> phi_qp = RaytraceLine(cell, qp_xyz, source_point);

      for (unsigned int i = 0; i < cell_num_nodes; ++i)
      {
        // Integrand value at quadrature point
        double integrand =
          (*swf)(fe_vol_data.QPointXYZ(qp)) * fe_vol_data.ShapeValue(i, qp) * fe_vol_data.JxW(qp);

        // Compute group-wise least-squares fluxes
        for (size_t g = 0; g < num_groups_; ++g)
          phi[g](i) += phi_qp[g] * integrand;
      }
    }

    // Invert mass matrix
    for (size_t g = 0; g < num_groups_; ++g)
    {
      auto mass_matrix = unit_cell_matrices_[c].intV_shapeI_shapeJ;
      GaussElimination(mass_matrix, phi[g], static_cast<int>(cell_num_nodes));
    }

    // Keep the projected shape but match the exact volume integral, or use the exact average
    // when the projection has no positive integral to scale.
    if (exact_integrals)
    {
      const auto& intV_shapeI = unit_cell_matrices_[c].intV_shapeI;
      const double cell_volume = std::accumulate(intV_shapeI.begin(), intV_shapeI.end(), 0.0);
      for (size_t g = 0; g < num_groups_; ++g)
      {
        double projected_integral = 0.0;
        for (size_t i = 0; i < cell_num_nodes; ++i)
          projected_integral += intV_shapeI(i) * phi[g](i);
        if (projected_integral > 0.0)
          phi[g].Scale(exact_integrals->volume_integral[g] / projected_integral);
        else
          phi[g].Set(exact_integrals->volume_integral[g] / cell_volume);
      }
    }
  }
}

void
UncollidedProblem::RaytraceNearSourceRegion(const SourcePoint& source_point)
{
  CALI_CXX_MARK_SCOPE("RaytraceNearSourceRegion");
  log.Log() << (ray_trace_all_cells_ ? "\nRay-tracing all cells\n"
                                     : "\nRay-tracing near-source region\n");

  const auto& sdm = *discretization_;

  // Point source data
  const Vector3& pt_loc = source_point.location;
  const std::vector<double>& strength = source_point.strength;

  // Face orientations
  constexpr auto FOINCOMING = FaceOrientation::INCOMING;
  constexpr auto FOOUTGOING = FaceOrientation::OUTGOING;

  ConservationSummary summary;
  summary.keep_cells = write_diagnostics_;

  // Total fraction of the source emitted into the source cells.
  double source_angle_fraction = 0.0;

  // With exact_near_source_leakage, the near-source cells that share a vertex with a source cell
  // are integrated exactly over direction. A source close to an edge or vertex of its cell is close
  // to these cells too, where the spatial quadratures cannot resolve the flux.
  std::vector<bool> is_exact_neighbor(grid_->GetLocalCellCount(), false);
  size_t exact_neighbor_count = 0;
  size_t exact_neighbor_fallback_count = 0;
  if (exact_near_source_leakage_)
  {
    std::vector<uint64_t> source_vertex_ids;
    for (const auto& subscriber : source_point.subscribers)
    {
      const auto& vertex_ids = grid_->GetLocalCell(subscriber.cell_local_id).vertex_ids;
      source_vertex_ids.insert(source_vertex_ids.end(), vertex_ids.begin(), vertex_ids.end());
    }
    // The cells of the source can be on other ranks.
    if (opensn::mpi_comm.size() > 1)
    {
      source_vertex_ids = GatherOnRoot(source_vertex_ids);
      opensn::mpi_comm.broadcast(source_vertex_ids, 0);
    }
    std::sort(source_vertex_ids.begin(), source_vertex_ids.end());
    for (const size_t c : near_spls_)
    {
      if (std::any_of(source_point.subscribers.begin(),
                      source_point.subscribers.end(),
                      [c](const auto& subscriber) { return subscriber.cell_local_id == c; }))
        continue;
      for (const auto vid : grid_->GetLocalCell(c).vertex_ids)
        if (std::binary_search(source_vertex_ids.begin(), source_vertex_ids.end(), vid))
        {
          is_exact_neighbor[c] = true;
          break;
        }
    }
  }

  Timer phase_timer;
  // Every rank builds the same grid, but an allocation can fail on one rank only, which must then
  // stop the others before the next collective.
  if (ray_tracer_type_ == RayTracerType::MATERIAL_HULL and
      hull_search_ == HullSearch::SOURCE_DIRECTIONS)
    RunOnEveryRank([this, &source_point]() { BuildHullDirectionGrid(source_point); });
  timings_.ray_tracing += phase_timer.GetTime() / 1000.0;
  const size_t num_near_cells = near_spls_.size();
  const size_t num_threads =
    std::min<size_t>(std::max(1U, opensn_num_threads), std::max<size_t>(1, num_near_cells));
  if (num_threads > 1)
    log.Log() << "Tracing " << num_near_cells << " near-source cells with " << num_threads
              << " threads";

  // Traces the near-source cells begin to end - 1 into raw_cells[0] to raw_cells[end - begin - 1].
  // The ray-traced data of a cell does not depend on the other cells, so the cells are shared
  // among the threads; each thread writes to the cells it takes.
  const auto TraceCells =
    [&](const size_t begin, const size_t end, std::vector<RawNearSourceCell>& raw_cells)
  {
    raw_cells.assign(end - begin, RawNearSourceCell{});
    const size_t batch_threads = std::min(num_threads, std::max<size_t>(1, end - begin));
    std::atomic<size_t> next_cell = begin;
    std::exception_ptr worker_exception;
    std::mutex exception_mutex;
    auto TraceThreadCells = [&](const size_t /*thread_id*/)
    {
      try
      {
        for (size_t n = next_cell.fetch_add(1); n < end; n = next_cell.fetch_add(1))
        {
          const HullStatistics before = ThreadHullStatistics();
          TraceNearSourceCell(
            source_point, near_spls_[n], is_exact_neighbor[near_spls_[n]], raw_cells[n - begin]);
          AddHullCellStatistics(near_spls_[n], before);
        }
        FlushHullThreadStatistics();
      }
      catch (...)
      {
        // Let the other threads stop at their next cell.
        next_cell.store(end);
        std::scoped_lock lock(exception_mutex);
        if (not worker_exception)
          worker_exception = std::current_exception();
      }
    };
    WorkerThreads workers(batch_threads - 1);
    for (size_t thread_id = 1; thread_id < batch_threads; ++thread_id)
      workers.Launch(TraceThreadCells, thread_id);
    TraceThreadCells(0);
    workers.JoinAll();
    if (worker_exception)
      std::rethrow_exception(worker_exception);
  };

  // Number of cells ray traced, over all ranks.
  size_t num_traced_cells = num_near_cells;
  if (ray_trace_all_cells_)
  {
    // The cells of this rank are traced in batches of at most batch_size cells. A batch is kept
    // as projected or, with the correction, packed for CorrectRayTracedCells, and released: the
    // projected flux goes to destination_phi_, which holds it anyway, and only the numbers the
    // correction needs, a few per face and group, are kept for every cell.
    constexpr size_t batch_size = 16384;
    PackedRayTracedCells packed;
    std::array<std::uint64_t, 3> counts = {0, 0, 0};
    // The ranks trace different numbers of cells, and a path whose crossings are not consistent,
    // or a worker that fails, stops generation on every rank before the next collective.
    RunOnEveryRank(
      [&]()
      {
        std::vector<RawNearSourceCell> raw_cells;
        for (size_t begin = 0; begin < num_near_cells; begin += batch_size)
        {
          const size_t end = std::min(begin + batch_size, num_near_cells);
          phase_timer.Reset();
          TraceCells(begin, end, raw_cells);
          timings_.ray_tracing += phase_timer.GetTime() / 1000.0;
          phase_timer.Reset();
          if (conservation_correction_)
            PackRayTracedCells(source_point, begin, raw_cells, packed);
          else
            KeepRayTracedCells(source_point, begin, raw_cells, source_angle_fraction, counts);
          timings_.conservation += phase_timer.GetTime() / 1000.0;
        }
      });

    phase_timer.Reset();
    if (conservation_correction_)
      CorrectRayTracedCells(source_point,
                            std::move(packed),
                            summary,
                            source_angle_fraction,
                            exact_neighbor_count,
                            exact_neighbor_fallback_count,
                            num_traced_cells);
    else
    {
      // Only these totals are exchanged between the ranks.
      if (opensn::mpi_comm.size() > 1)
      {
        opensn::mpi_comm.all_reduce(source_angle_fraction, mpi::op::sum<double>());
        for (auto& count : counts)
          opensn::mpi_comm.all_reduce(count, mpi::op::sum<std::uint64_t>());
      }
      exact_neighbor_count += counts[0];
      exact_neighbor_fallback_count += counts[1];
      num_traced_cells = counts[2];
    }
    timings_.conservation += phase_timer.GetTime() / 1000.0;
  }
  else
  {
    // The near-source cells are traced and corrected in batches of at most batch_size cells, in
    // sweep order, so that the ray-traced data of one batch only is held at a time. The batch is
    // corrected cell by cell, from the source outward: the corrected leakage out of a cell is the
    // leakage into the cells downwind of it, which can be in a later batch, so that leakage is
    // kept until the last of them has read it.
    constexpr size_t batch_size = 16384;

    // Position of each near-source cell in the sweep order.
    constexpr size_t not_near_source = std::numeric_limits<size_t>::max();
    std::vector<size_t> near_index(grid_->GetLocalCellCount(), not_near_source);
    for (size_t n = 0; n < num_near_cells; ++n)
      near_index[near_spls_[n]] = n;

    // Number of downwind cells that have not yet read the corrected leakage of each cell.
    std::vector<size_t> pending_readers(num_near_cells, 0);
    for (size_t n = 0; n < num_near_cells; ++n)
    {
      const size_t c = near_spls_[n];
      const Cell& cell = grid_->GetLocalCell(c);
      for (size_t f = 0; f < cell.faces.size(); ++f)
        if (cell_face_orientations_[c][f] == FOINCOMING and cell.faces[f].has_neighbor)
        {
          const size_t upwind = near_index[cell.faces[f].GetNeighborLocalID(grid_.get())];
          OpenSnLogicalErrorIf(upwind == not_near_source,
                               GetName() + ": near-source cell " + std::to_string(cell.global_id) +
                                 " has an upwind cell outside the near-source region.");
          OpenSnLogicalErrorIf(upwind >= n,
                               GetName() + ": near-source cell " + std::to_string(cell.global_id) +
                                 " comes before an upwind cell in the sweep order.");
          ++pending_readers[upwind];
        }
    }
    // Corrected leakage of the cells that have downwind cells still to correct, [face][group].
    std::vector<std::vector<std::vector<double>>> corrected_leakage(num_near_cells);

    std::vector<RawNearSourceCell> raw_cells;
    for (size_t begin = 0; begin < num_near_cells; begin += batch_size)
    {
      const size_t end = std::min(begin + batch_size, num_near_cells);
      phase_timer.Reset();
      TraceCells(begin, end, raw_cells);
      timings_.ray_tracing += phase_timer.GetTime() / 1000.0;
      phase_timer.Reset();

      // Enforce conservation cell by cell, from the source outward.
      for (size_t n = begin; n < end; ++n)
      {
        const size_t c = near_spls_[n];
        auto& raw = raw_cells[n - begin];
        const Cell& cell = grid_->GetLocalCell(c);

        const auto& cell_mapping = sdm.GetCellMapping(cell);
        const size_t cell_num_faces = cell.faces.size();
        const size_t cell_num_nodes = cell_mapping.GetNumNodes();
        const bool is_source_cell = raw.is_source_cell;
        auto& cell_bulk_rhs = raw.bulk_rhs;
        const auto& bulk_face_rhs_weights = raw.bulk_face_rhs_weights;
        auto& phi = raw.phi;
        auto& cell_leakage = raw.leakage;

        if (raw.is_exact_neighbor)
          ++(raw.integrated_exactly ? exact_neighbor_count : exact_neighbor_fallback_count);
        if (is_source_cell and not raw.integrated_exactly)
          log.Log0Warning() << GetName() << ": cell " << cell.global_id
                            << " containing the point source at " << pt_loc.PrintStr()
                            << " has a face that is not directly visible from the source. Its "
                               "flux is projected from quadrature points, which is inaccurate "
                               "near the source.";

        // Retrieve leakage in from incoming faces. Nothing enters through a boundary face, whose
        // leakage stays zero. The leakage of an upwind cell is released once its last downwind
        // cell has read it.
        for (size_t f = 0; f < cell_num_faces; ++f)
          if (cell_face_orientations_[c][f] == FOINCOMING and cell.faces[f].has_neighbor)
          {
            const size_t neigh_id = cell.faces[f].GetNeighborLocalID(grid_.get());
            const size_t neigh_face_ind = cell.faces[f].GetNeighborAdjacentFaceIndex(grid_.get());
            const size_t upwind = near_index[neigh_id];
            cell_leakage[f] = corrected_leakage[upwind][neigh_face_ind];
            if (--pending_readers[upwind] == 0)
              std::vector<std::vector<double>>().swap(corrected_leakage[upwind]);
          }

        // Transport view
        const auto& transport_view = cell_transport_views_[c];
        const auto& xs = transport_view.GetXS();
        const auto& sigma_t = xs.GetSigmaTotal();

        const auto& fe_intgrl_values = unit_cell_matrices_[cell.local_id];
        const auto& IntV_shapeI = fe_intgrl_values.intV_shapeI;

        // Enforce conservation
        std::vector<double> source(num_groups_, 0.);

        // Use the point source subscriber list as the source of truth instead of
        // re-testing geometry.  This matters for sources exactly on a face or
        // vertex: subscriber discovery intentionally includes every incident cell,
        // while a sharp point-in-cell test can reject some of those cells through
        // roundoff.  The uncollided flux streams radially from the source, so each
        // incident cell receives the fraction of the source emitted into the solid
        // angle it subtends, not a volume-weighted share.
        if (is_source_cell)
        {
          const double angle_fraction = SubtendedAngleFraction(cell, pt_loc);
          source_angle_fraction += angle_fraction;
          for (size_t g = 0; g < num_groups_; ++g)
            source[g] += strength[g] * angle_fraction;
        }

        // Integral of the projected flux, before the correction.
        std::vector<double> projected_integral(num_groups_, 0.0);
        for (size_t g = 0; g < num_groups_; ++g)
          for (size_t i = 0; i < cell_num_nodes; ++i)
            projected_integral[g] += IntV_shapeI(i) * phi[g](i);

        std::vector<bool> vacuum_boundary_faces(cell_num_faces, false);
        for (size_t f = 0; f < cell_num_faces; ++f)
          vacuum_boundary_faces[f] =
            not cell.faces[f].has_neighbor and not IsReflectingBoundary(cell.faces[f].neighbor_id);

        // Apply the cell-wise correction from Woodsford et al. (2026), Eqs. (24)-(25), to the
        // leakages, then to the flux and to the bulk interface source.
        std::vector<double> alpha;
        std::vector<char> leakage_fallback;
        CorrectCellBalance(cell.global_id,
                           cell_face_orientations_[c],
                           vacuum_boundary_faces,
                           sigma_t,
                           projected_integral,
                           source,
                           cell_leakage,
                           alpha,
                           leakage_fallback,
                           summary,
                           out_flow_,
                           out_flow_by_group_);
        for (size_t g = 0; g < num_groups_; ++g)
        {
          phi[g].Scale(alpha[g]);
          if (leakage_fallback[g] != 0)
          {
            // The outgoing faces share the source equally, as a uniform face flux.
            for (auto& [jr, rhs_g] : cell_bulk_rhs)
              rhs_g[g] = 0.0;
            for (size_t f = 0; f < cell_num_faces; ++f)
              if (cell_face_orientations_[c][f] == FOOUTGOING)
                for (const auto& [jr, weight] : bulk_face_rhs_weights[f])
                  cell_bulk_rhs[jr][g] += cell_leakage[f][g] * weight;
          }
          else
            for (auto& [jr, rhs_g] : cell_bulk_rhs)
              rhs_g[g] *= alpha[g];
        }

        // The bulk sweep receives the analytic ray-traced interface current.
        for (const auto& [ir, rhs_g] : cell_bulk_rhs)
          for (size_t g = 0; g < num_groups_; ++g)
            destination_phi_[ir * num_groups_ + g] += rhs_g[g];

        // Update flux solution
        for (size_t i = 0; i < cell_num_nodes; ++i)
        {
          const auto ir = sdm.MapDOFLocal(cell, i);
          for (size_t g = 0; g < num_groups_; ++g)
            destination_phi_[ir * num_groups_ + g] = phi[g](i);
        }

        // Keep the corrected leakage for the downwind cells.
        if (pending_readers[n] > 0)
          corrected_leakage[n] = std::move(cell_leakage);
      }
      timings_.conservation += phase_timer.GetTime() / 1000.0;
    }
  }

  hull_direction_grid_.reset();

  // A source on the domain boundary emits part of its strength directly out of the domain.
  // Of the whole source, the fraction domain_fraction is emitted on the domain side of the
  // reflecting planes through the source; what of it is not emitted into the source cells
  // leaves through vacuum boundaries that contain the source.

  // Rank 0 holds the fraction emitted into the cells of all ranks; every rank checks it.
  if (opensn::mpi_comm.size() > 1)
    opensn::mpi_comm.broadcast(source_angle_fraction, 0);
  OpenSnLogicalErrorIf(
    source_angle_fraction > source_point.domain_fraction + 1.0e-9,
    GetName() + ": the source cells subtend a fraction " + std::to_string(source_angle_fraction) +
      " of the directions, more than the fraction " + std::to_string(source_point.domain_fraction) +
      " on the domain side of the reflecting planes through the source.");
  const double escaped_fraction =
    std::max(0.0, source_point.domain_fraction - source_angle_fraction);
  if (opensn::mpi_comm.rank() == 0)
    for (size_t g = 0; g < num_groups_; ++g)
    {
      out_flow_ += strength[g] * escaped_fraction;
      out_flow_by_group_[g] += strength[g] * escaped_fraction;
    }

  if (exact_near_source_leakage_)
    log.Log()
      << "Exact near-source leakage: " << exact_neighbor_count
      << " neighbor cells integrated over direction, " << exact_neighbor_fallback_count
      << " cells projected from quadrature points because they are non-convex or an outgoing face "
         "is not directly visible from the source";

  const size_t near_source_pair_count = num_traced_cells * num_groups_;
  const double mismatched_cell_fraction =
    num_traced_cells == 0
      ? 0.0
      : static_cast<double>(summary.mismatched_cell_count) / static_cast<double>(num_traced_cells);
  const double aggregate_relative_change =
    summary.original_outgoing_sum > 0.0
      ? summary.outgoing_change_sum / summary.original_outgoing_sum
      : 0.0;
  if (conservation_correction_)
    log.Log() << std::setprecision(6) << std::scientific
              << "Near-source consistency: " << summary.mismatched_cell_count << " / "
              << num_traced_cells << " cells required a conservation correction greater than 1%"
              << " (aggregate correction " << aggregate_relative_change << ")";
  else
    log.Log() << "Conservation correction: off. The " << num_traced_cells
              << " ray-traced cells keep their projected flux; the balance of a cell is not "
                 "enforced.";
  if (conservation_correction_)
    log.Log0Verbose1() << " Near-source conservation correction:\n"
                       << "  Corrected cells             = " << summary.mismatched_cell_count
                       << " / " << num_traced_cells << "\n"
                       << "  Corrected cell-group pairs  = " << summary.mismatched_cell_group_count
                       << " / " << near_source_pair_count << "\n"
                       << std::setprecision(6) << std::scientific
                       << "  Mismatched cell fraction     = " << mismatched_cell_fraction << "\n"
                       << "  Aggregate relative mismatch  = " << aggregate_relative_change << "\n"
                       << "  Maximum relative mismatch    = "
                       << summary.max_relative_outgoing_change << "\n"
                       << " NearSourceCurrentMismatchedCellFraction=" << mismatched_cell_fraction
                       << "\n"
                       << " NearSourceCurrentAggregateRelativeMismatch="
                       << aggregate_relative_change << "\n";

  if (summary.num_cells > 0)
  {
    std::ostringstream report;
    report << std::setprecision(6) << std::scientific << "Conservation correction of "
           << summary.num_cells << " cells in " << num_groups_ << " groups:\n"
           << " Smallest scale factor alpha            = " << summary.min_alpha << "\n"
           << " Largest scale factor alpha             = " << summary.max_alpha << "\n"
           << " Cell-group pairs by |alpha - 1|        :";
    for (size_t band = 0; band < summary.alpha_histogram.size(); ++band)
    {
      if (band < ConservationSummary::alpha_bands.size())
        report << " below " << std::setprecision(0) << ConservationSummary::alpha_bands[band]
               << ": ";
      else
        report << " above: ";
      report << summary.alpha_histogram[band]
             << (band + 1 < summary.alpha_histogram.size() ? "," : "");
    }
    report << std::setprecision(6) << "\n"
           << " Pairs whose outgoing faces share source = " << summary.leakage_fallback_count
           << "\n"
           << " Largest cell balance residual          = " << summary.max_balance_residual << "\n";
    if (summary.largest_change > 0.1)
      report << " Largest correction                     : cell " << summary.largest_change_cell
             << ", group " << summary.largest_change_group
             << ", alpha = " << summary.largest_change_alpha << "\n";
    log.Log() << report.str();
  }
  if (write_diagnostics_ and opensn::mpi_comm.rank() == 0)
  {
    auto& diagnostics = source_diagnostics_.emplace_back();
    diagnostics.cell_ids = std::move(summary.cell_ids);
    diagnostics.alphas = std::move(summary.cell_alphas);
    diagnostics.residuals = std::move(summary.cell_residuals);
  }

  constexpr double aggregate_current_change_warning = 0.5;
  if (aggregate_relative_change > aggregate_current_change_warning)
    log.Log0Warning()
      << GetName()
      << ": near-source face-current and volume-removal quadratures differ significantly. "
      << std::fixed << std::setprecision(1) << 100.0 * mismatched_cell_fraction
      << "% of near-source cells exceed the correction threshold, with "
      << 100.0 * aggregate_relative_change
      << "% aggregate relative mismatch. The ray-traced outgoing leakage and the ray-traced "
      << "volume-removal are reconciled with a single shared scale factor. Large values here "
      << "mean that correction is significant and the mesh may need refinement near the source.";
}

std::vector<double>
UncollidedProblem::RaytraceLine(const Cell& cell,
                                const Vector3& qp_xyz,
                                const SourcePoint& source_point,
                                const int face_index,
                                const double tolerance)
{
  std::vector<double> phi(num_groups_, 0.0);
  std::vector<std::pair<size_t, double>> scratch_segs;
  std::vector<double> scratch_bp;
  std::vector<double> scratch_mfp(num_groups_, 0.0);
  scratch_segs.reserve(16);
  scratch_bp.reserve(8);
  RaytraceLineInto(
    cell, qp_xyz, source_point, phi, scratch_segs, scratch_bp, scratch_mfp, face_index, tolerance);
  return phi;
}

namespace
{

/// Calls f(x, w) at the points and weights of a composite 8-point Gauss-Legendre rule on [a, b]
/// whose panels are at most 1 wide.
template <typename Function>
void
ForEachCompositeGaussPoint(const double a, const double b, const Function& f)
{
  static const GaussLegendreQuadrature panel_quadrature(8U);
  const auto num_panels = std::max<size_t>(1, static_cast<size_t>(std::ceil(std::abs(b - a))));
  const double width = (b - a) / static_cast<double>(num_panels);
  for (size_t p = 0; p < num_panels; ++p)
  {
    const double left = a + static_cast<double>(p) * width;
    for (size_t q = 0; q < panel_quadrature.qpoints.size(); ++q)
      f(left + 0.5 * width * (panel_quadrature.qpoints[q].x + 1.0),
        0.5 * width * panel_quadrature.weights[q]);
  }
}

/// Calls visit(x, w) at quadrature points x on triangle T and their solid-angle weights w as seen
/// from a source at perpendicular distance h > 0 from the plane of T, so that the sum of
/// w f(x) approximates the integral of f over the directions from the source through T.
///
/// T is fanned into sub-triangles (A, P, Q) from the point A of T closest to the source, so every
/// x lies in T. In each, theta is the angle about A, and with x measured along PQ from the foot of
/// the perpendicular from A (at distance d), x = d sinh(v) gives dtheta = sech(v) dv. The radius
/// rho from A is graded as rho = r_min sinh(w), where r_min is the distance from the source to A,
/// so the integrand stays smooth however close the source is to T. With r the distance from the
/// source to x, dOmega = h / r^3 dA and dA = rho drho dtheta.
template <typename Visit>
void
ForEachTriangleDirection(const std::array<Vector3, 3>& triangle,
                         const Vector3& source,
                         const double h,
                         const Visit& visit)
{
  constexpr double edge_tolerance = 1.0e-12;

  const Vector3 apex = ClosestPointOnTriangle(source, triangle[0], triangle[1], triangle[2]);
  const double r_min = (apex - source).Norm();
  for (size_t e = 0; e < 3; ++e)
  {
    const Vector3& P = triangle[e];
    const Vector3& Q = triangle[(e + 1) % 3];
    const double edge_length = (Q - P).Norm();
    if (edge_length == 0.0)
      continue;
    const Vector3 tangent = (Q - P) / edge_length;
    const double x0 = tangent.Dot(P - apex);
    const double d = ((P - apex) - x0 * tangent).Norm();
    // The apex lies on this edge, so its sub-triangle is degenerate.
    if (d <= edge_tolerance * edge_length)
      continue;

    const Vector3 edge_foot = P - x0 * tangent;
    ForEachCompositeGaussPoint(
      std::asinh(x0 / d),
      std::asinh((x0 + edge_length) / d),
      [&](const double v, const double wv)
      {
        const double rho_max = d * std::cosh(v);
        const Vector3 direction = (edge_foot + d * std::sinh(v) * tangent - apex) / rho_max;
        const double w_theta = wv / std::cosh(v);
        ForEachCompositeGaussPoint(0.0,
                                   std::asinh(rho_max / r_min),
                                   [&](const double w, const double ww)
                                   {
                                     const double rho = r_min * std::sinh(w);
                                     const Vector3 x = apex + rho * direction;
                                     const double r = (x - source).Norm();
                                     const double drho = r_min * std::cosh(w) * ww;
                                     visit(x, w_theta * rho * drho * h / (r * r * r));
                                   });
      });
  }
}

/// Calls f(triangle, h) for each PWL side triangle (two face vertices and the face centroid) of a
/// face whose plane is at distance h > 0 from the source on the side opposite its outward normal.
/// A face whose plane contains the source (PointInFacePlane), and side triangles whose plane
/// contains it, are skipped. Returns false, without visiting further triangles, if the source is
/// on the outer side of a side-triangle plane.
template <typename Function>
bool
ForEachVisibleSideTriangle(const Mesh& grid,
                           const CellFace& face,
                           const Vector3& source,
                           const Function& f)
{
  // Relative tolerance on the distance from the source to a side plane.
  constexpr double plane_tolerance = 1.0e-12;
  // The side triangles of a face in the plane of the source have the face centroid as a vertex,
  // which far from the origin rounds off that plane, and would tilt them.
  if (PointInFacePlane(grid, face, source, plane_tolerance, ShortestFaceEdge(grid, face)))
    return true;

  const auto& vertex_ids = face.vertex_ids;
  const size_t num_sides = vertex_ids.size();
  for (size_t side = 0; side < num_sides; ++side)
  {
    const std::array<Vector3, 3> triangle = {grid.GlobalVertex(vertex_ids[side]),
                                             grid.GlobalVertex(vertex_ids[(side + 1) % num_sides]),
                                             face.centroid};
    Vector3 normal = (triangle[1] - triangle[0]).Cross(triangle[2] - triangle[0]);
    const double normal_norm = normal.Norm();
    if (normal_norm == 0.0)
      continue;
    normal = normal / normal_norm;
    if (normal.Dot(face.normal) < 0.0)
      normal = -1.0 * normal;

    double length = 0.0;
    for (size_t e = 0; e < 3; ++e)
      length = std::max(length, (triangle[(e + 1) % 3] - triangle[e]).Norm());

    const double h = normal.Dot(triangle[0] - source);
    if (h < -plane_tolerance * length)
      return false;
    if (h <= plane_tolerance * length)
      continue;
    f(triangle, h);
  }
  return true;
}

} // namespace

std::optional<UncollidedProblem::ExactCellIntegrals>
UncollidedProblem::IntegrateCellExactly(const Cell& cell, const SourcePoint& source_point)
{
  const Vector3& source = source_point.location;
  const bool contains_source = std::any_of(source_point.subscribers.begin(),
                                           source_point.subscribers.end(),
                                           [&cell](const auto& subscriber)
                                           { return subscriber.cell_local_id == cell.local_id; });

  // The entry distance below assumes that a ray from the source crosses the cell at most once.
  // That holds for a convex cell, and for the cell containing the source when every face is
  // visible from it, which the face loop checks.
  if (not contains_source and not IsConvex(cell))
    return std::nullopt;

  const auto& sigma_t = cell_transport_views_[cell.local_id].GetXS().GetSigmaTotal();

  // Planes of the side triangles of every face, for the distance at which a ray from the source
  // enters the cell. It is zero for the cell containing the source.
  std::vector<std::pair<Vector3, Vector3>> side_planes;
  for (const auto& face : cell.faces)
  {
    const auto& vertex_ids = face.vertex_ids;
    for (size_t side = 0; side < vertex_ids.size(); ++side)
    {
      const Vector3& P = grid_->GlobalVertex(vertex_ids[side]);
      const Vector3& Q = grid_->GlobalVertex(vertex_ids[(side + 1) % vertex_ids.size()]);
      Vector3 normal = (Q - P).Cross(face.centroid - P);
      if (normal.Norm() == 0.0)
        continue;
      normal = normal.Normalized();
      if (normal.Dot(face.normal) < 0.0)
        normal = -1.0 * normal;
      side_planes.emplace_back(P, normal);
    }
  }

  // Along a ray from the source the flux is S exp(-tau(r)) / (4 pi r^2). Every direction through
  // the cell leaves it through an outgoing face at a distance R, having entered at R_in, with the
  // chord Delta = R - R_in in this homogeneous cell. With tau_in the optical depth from the
  // source to the entry point, the leakage integrand is S exp(-tau_in - sigma_t Delta) / (4 pi)
  // and the volume integrand is S exp(-tau_in) (1 - exp(-sigma_t Delta)) / (4 pi sigma_t).
  std::vector<double> volume(num_groups_, 0.0);
  std::vector<std::vector<double>> leakage(cell.faces.size(), std::vector<double>(num_groups_));
  std::vector<double> phi(num_groups_, 0.0);
  std::vector<std::pair<size_t, double>> scratch_segs;
  std::vector<double> scratch_bp;
  std::vector<double> scratch_mfp(num_groups_, 0.0);

  for (size_t f = 0; f < cell.faces.size(); ++f)
  {
    const bool outgoing = cell_face_orientations_[cell.local_id][f] == FaceOrientation::OUTGOING;
    bool visible_through_non_outgoing_face = false;
    const auto visible = ForEachVisibleSideTriangle(
      *grid_,
      cell.faces[f],
      source,
      [&](const std::array<Vector3, 3>& triangle, const double h)
      {
        if (not outgoing)
        {
          visible_through_non_outgoing_face = true;
          return;
        }
        ForEachTriangleDirection(
          triangle,
          source,
          h,
          [&](const Vector3& x, const double w)
          {
            const double R = (x - source).Norm();
            const Vector3 omega = (x - source) / R;
            double R_in = 0.0;
            for (const auto& [point, normal] : side_planes)
            {
              const double mu = omega.Dot(normal);
              if (mu < 0.0)
                R_in = std::max(R_in, normal.Dot(point - source) / mu);
            }
            const double chord = std::max(0.0, R - R_in);

            // On return, scratch_mfp holds the optical depth from the source to x.
            RaytraceLineInto(cell,
                             x,
                             source_point,
                             phi,
                             scratch_segs,
                             scratch_bp,
                             scratch_mfp,
                             static_cast<int>(f));
            for (size_t g = 0; g < num_groups_; ++g)
            {
              const double optical_chord = sigma_t[g] * chord;
              const double tau_in = std::max(0.0, scratch_mfp[g] - optical_chord);
              const double entering =
                w * source_point.strength[g] / (4.0 * M_PI) * std::exp(-tau_in);
              leakage[f][g] += entering * std::exp(-optical_chord);
              volume[g] +=
                entering * (optical_chord > 0.0 ? -std::expm1(-optical_chord) / sigma_t[g] : chord);
            }
          });
      });
    // The faces through which the source's flux leaves the cell must all be outgoing faces that
    // are entirely visible from the source. Other faces of a cell that does not contain the
    // source face the source and are skipped.
    if (visible_through_non_outgoing_face or (not visible and (contains_source or outgoing)))
      return std::nullopt;
  }

  return ExactCellIntegrals{std::move(volume), std::move(leakage)};
}

bool
UncollidedProblem::IsConvex(const Cell& cell) const
{
  const double tol = cell_sizes_[cell.local_id] * 1.0e-8;
  for (const auto& face : cell.faces)
  {
    const auto& v0 = grid_->GlobalVertex(face.vertex_ids.front());
    const auto& n = face.normal;
    for (const auto vid : cell.vertex_ids)
    {
      if (std::find(face.vertex_ids.begin(), face.vertex_ids.end(), vid) != face.vertex_ids.end())
        continue;
      if (n.Dot(grid_->GlobalVertex(vid) - v0) > tol)
        return false;
    }
  }
  return true;
}

double
UncollidedProblem::SubtendedAngleFraction(const Cell& cell, const Vector3& point) const
{
  // Relative tolerance on the distance from the point to a face or side plane. A face whose plane
  // contains the point subtends no angle.
  constexpr double plane_tolerance = 1.0e-12;

  double angle = 0.0;
  for (const auto& face : cell.faces)
  {
    // A face whose plane contains the point is skipped whole: its side triangles have the face
    // centroid as a vertex, which far from the origin rounds off that plane and would tilt them,
    // so that each would subtend +-2 pi.
    if (PointInFacePlane(*grid_, face, point, plane_tolerance, ShortestFaceEdge(*grid_, face)))
      continue;
    const auto& vertex_ids = face.vertex_ids;

    // Van Oosterom-Strackee solid angle of each PWL side triangle, signed by the side of its plane
    // the point is on.
    const size_t num_sides = vertex_ids.size();
    for (size_t side = 0; side < num_sides; ++side)
    {
      const Vector3 a = grid_->GlobalVertex(vertex_ids[side]) - point;
      const Vector3 b = grid_->GlobalVertex(vertex_ids[(side + 1) % num_sides]) - point;
      const Vector3 c = face.centroid - point;
      Vector3 normal = (b - a).Cross(c - a);
      const double normal_norm = normal.Norm();
      if (normal_norm == 0.0)
        continue;
      if (normal.Dot(face.normal) < 0.0)
        normal = -1.0 * normal;

      const double length = std::max({(b - a).Norm(), (c - b).Norm(), (a - c).Norm()});
      const double h = normal.Dot(a) / normal_norm;
      if (std::abs(h) <= plane_tolerance * length)
        continue;

      const double a_norm = a.Norm();
      const double b_norm = b.Norm();
      const double c_norm = c.Norm();
      const double denominator =
        a_norm * b_norm * c_norm + a.Dot(b) * c_norm + a.Dot(c) * b_norm + b.Dot(c) * a_norm;
      angle += 2.0 * std::atan2(normal.Dot(a), denominator);
    }
  }

  return std::clamp(angle / (4.0 * M_PI), 0.0, 1.0);
}

void
UncollidedProblem::SweepBulkRegion(const SourcePoint& source_point)
{
  CALI_CXX_MARK_SCOPE("SweepBulkRegion");
  log.Log() << "Sweeping bulk region\n";

  const auto& sdm = *discretization_;
  const size_t num_threads = std::max<size_t>(1, opensn_num_threads);
  const size_t num_group_threads = std::min<size_t>(num_threads, num_groups_);
  const size_t num_bulk_cells = bulk_spls_.size();
  const size_t chunk_cells = std::min(bulk_sweep_chunk_cells, std::max<size_t>(1, num_bulk_cells));

  if (num_group_threads > 1)
    log.Log() << "Bulk sweep will process " << num_groups_ << " groups over " << num_group_threads
              << " threads, in chunks of " << chunk_cells << " cells whose integrals are computed "
              << "over " << num_threads << " threads";

  // Relative balance residual of each bulk cell and group, for the diagnostics file.
  std::vector<double> bulk_residuals(write_diagnostics_ ? num_bulk_cells * num_groups_ : 0);

  // The integrals of a bulk cell depend on the cell and the source point only, not on the group
  // or the upwind flux. The sweep runs over chunks of cells in sweep order. The integrals of a
  // chunk are computed once over all threads, then the groups sweep the chunk. Every upwind cell
  // of a chunk is in it or in an earlier chunk, so the result does not depend on the chunk size,
  // and the stored integrals are bounded by the chunk size.
  std::vector<UncollidedMatrices> chunk_matrices(chunk_cells);
  size_t chunk_begin = 0;
  size_t chunk_size = 0;

  const auto ComputeChunkIntegrals = [&](const size_t thread_id)
  {
    const size_t stride = std::min(num_threads, chunk_size);
    for (size_t k = thread_id; k < chunk_size; k += stride)
      chunk_matrices[k] = ComputeUncollidedIntegrals(
        grid_->GetLocalCell(bulk_spls_[chunk_begin + k]), source_point.location);
  };

  auto SweepGroups = [&](const size_t thread_id)
  {
    // Sweep the bulk region cells of the chunk
    for (size_t k = 0; k < chunk_size; ++k)
    {
      const size_t bulk_index = chunk_begin + k;
      const size_t c = bulk_spls_[bulk_index];
      const Cell& cell = grid_->GetLocalCell(c);

      // Cell data
      const auto& cell_mapping = sdm.GetCellMapping(cell);
      const size_t cell_num_faces = cell.faces.size();
      const size_t cell_num_nodes = cell_mapping.GetNumNodes();

      const auto& transport_view = cell_transport_views_[c];
      const auto& xs = transport_view.GetXS();
      const auto& sigma_t = xs.GetSigmaTotal();

      const auto& matrices = chunk_matrices[k];
      const auto& base_matrix = matrices.intV_shapeJ_omega_gradshapeI;
      const auto& mass_matrix = unit_cell_matrices_[c].intV_shapeI_shapeJ;

      for (size_t g = thread_id; g < num_groups_; g += num_group_threads)
      {
        // Keep per-cell work arrays at the active size because mixed
        // unstructured meshes can have different node counts in consecutive
        // sweep cells.
        DenseMatrix<double> Atemp(cell_num_nodes, cell_num_nodes, 0.0);
        Vector<double> phi(cell_num_nodes, 0.0);

        // Contributions from near-source cells are precomputed during the
        // ray-tracing stage. Seed the bulk-cell RHS with those values once per
        // cell; the face loop below only adds already-swept bulk upwind cells.
        // For an incoming face whose neighbor is in near_spls_, the loop
        // deliberately does nothing so the precomputed interface RHS is not
        // counted twice.
        for (size_t i = 0; i < cell_num_nodes; ++i)
        {
          const auto ir = sdm.MapDOFLocal(cell, i);
          phi(i) += destination_phi_[ir * num_groups_ + g];
        }

        auto Amat = base_matrix;

        // Surface matrices
        for (size_t f = 0; f < cell_num_faces; ++f)
        {
          const size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
          const auto& surface_matrix = matrices.intS_omega_n_shapeI_shapeJ[f];

          // Incoming faces (source terms)
          if (cell_face_orientations_[c][f] == FaceOrientation::INCOMING)
          {
            if (not cell.faces[f].has_neighbor)
              continue;

            size_t neighbor_id = cell.faces[f].GetNeighborLocalID(grid_.get());

            // Near-source/bulk region interface
            if (cell_regions_[neighbor_id] == CellRegion::NEAR_SOURCE)
            {
              continue;
            }

            // Bulk region cell neighbor
            else
            {
              size_t f_ = cell.faces[f].GetNeighborAdjacentFaceIndex(grid_.get());

              const Cell& neighbor = grid_->GetLocalCell(neighbor_id);
              const auto& neighbor_mapping = sdm.GetCellMapping(neighbor);
              const size_t neighbor_num_face_nodes = neighbor_mapping.GetNumFaceNodes(f_);

              for (size_t fi = 0; fi < num_face_nodes; ++fi)
              {
                const int i = cell_mapping.MapFaceNode(f, fi);

                for (size_t fj = 0; fj < num_face_nodes; ++fj)
                {
                  const int j = cell_mapping.MapFaceNode(f, fj);

                  int k = -1;

                  // Match the current cell's face node to the neighbor's
                  // local node index by global vertex id. Face-node ordering
                  // is not reliable across cells on unstructured meshes, and
                  // the neighboring face can have its own local orientation.
                  // Failing to find a match is a mesh/connectivity error;
                  // using a default or stale index here would inject the wrong
                  // upwind DOF into the sweep.
                  for (size_t fk = 0; fk < neighbor_num_face_nodes; ++fk)
                  {
                    const int kn = neighbor_mapping.MapFaceNode(f_, fk);
                    if (neighbor.vertex_ids[kn] == cell.vertex_ids[j])
                    {
                      k = kn;
                      break;
                    }
                  }
                  OpenSnLogicalErrorIf(
                    k < 0,
                    "Failed to map incoming uncollided sweep face node from cell " +
                      std::to_string(cell.global_id) + " face " + std::to_string(f) +
                      " to neighbor cell " + std::to_string(neighbor.global_id) + " face " +
                      std::to_string(f_) + ".");

                  const auto jr = sdm.MapDOFLocal(neighbor, k);
                  const double phi_j = destination_phi_[jr * num_groups_ + g];
                  phi(i) -= surface_matrix(i, j) * phi_j;
                }
              }
            }
          }

          // Outgoing faces (coefficient matrix)
          if (cell_face_orientations_[c][f] == FaceOrientation::OUTGOING)
          {
            for (size_t fi = 0; fi < num_face_nodes; ++fi)
            {
              const int i = cell_mapping.MapFaceNode(f, fi);

              for (size_t fj = 0; fj < num_face_nodes; ++fj)
              {
                const int j = cell_mapping.MapFaceNode(f, fj);
                Amat(i, j) += surface_matrix(i, j);
              }
            }
          }
        }

        // Construct and solve linear system
        for (size_t i = 0; i < cell_num_nodes; ++i)
          for (size_t j = 0; j < cell_num_nodes; ++j)
            Atemp(i, j) = Amat(i, j) + sigma_t[g] * mass_matrix(i, j);

        // Solve system
        const Vector<double> rhs = phi;
        GaussElimination(Atemp, phi, static_cast<int>(cell_num_nodes));

        // Update flux solution
        for (size_t i = 0; i < cell_num_nodes; ++i)
        {
          const auto ir = sdm.MapDOFLocal(cell, i);
          destination_phi_[ir * num_groups_ + g] = phi(i);
        }

        if (write_diagnostics_)
        {
          // The basis functions sum to one, so the equations of the cell sum to its balance:
          // inflow = outflow + removal. Report what is left of it, relative to the inflow.
          double inflow = 0.0;
          double residual = 0.0;
          for (size_t i = 0; i < cell_num_nodes; ++i)
          {
            inflow += rhs(i);
            residual += rhs(i);
            for (size_t j = 0; j < cell_num_nodes; ++j)
              residual -= (Amat(i, j) + sigma_t[g] * mass_matrix(i, j)) * phi(j);
          }
          bulk_residuals[bulk_index * num_groups_ + g] =
            inflow != 0.0 ? std::abs(residual / inflow) : 0.0;
        }
      }
    }
  };

  for (chunk_begin = 0; chunk_begin < num_bulk_cells; chunk_begin += chunk_cells)
  {
    chunk_size = std::min(chunk_cells, num_bulk_cells - chunk_begin);
    RunOnThreads(std::min(num_threads, chunk_size), ComputeChunkIntegrals);
    RunOnThreads(num_group_threads, SweepGroups);
  }

  if (write_diagnostics_)
  {
    // RaytraceNearSourceRegion has added the entry of this source.
    auto& diagnostics = source_diagnostics_.back();
    for (const size_t c : bulk_spls_)
      diagnostics.bulk_cell_ids.push_back(grid_->GetLocalCell(c).global_id);
    diagnostics.bulk_residuals = std::move(bulk_residuals);
  }
}

void
UncollidedProblem::WriteDiagnostics(const std::string& file_name) const
{
  RunOnRoot(
    [this, &file_name]()
    {
      const auto raw_file = H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
      OpenSnInvalidArgumentIf(raw_file < 0,
                              GetName() + ": failed to create uncollided diagnostics file \"" +
                                file_name + "\".");
      const H5FileHandle file_handle(raw_file);
      const auto file = file_handle.Id();

      bool written =
        H5CreateAttribute<unsigned int>(file, "num groups", num_groups_) and
        H5CreateAttribute<uint64_t>(file, "num sources", source_diagnostics_.size()) and
        H5CreateAttribute<unsigned int>(
          file, "conservation correction", conservation_correction_ ? 1 : 0);
      // Without the correction there are no scale factors, and no cell knows what enters it.
      for (size_t source = 0;
           source < source_diagnostics_.size() and written and conservation_correction_;
           ++source)
      {
        const auto& diagnostics = source_diagnostics_[source];
        const std::string suffix = " " + std::to_string(source);
        written =
          H5WriteDataset1D<uint64_t>(file, "cell ids" + suffix, diagnostics.cell_ids) and
          H5WriteDataset1D<double>(file, "alpha" + suffix, diagnostics.alphas) and
          H5WriteDataset1D<double>(file, "balance residual" + suffix, diagnostics.residuals) and
          H5WriteDataset1D<uint64_t>(file, "bulk cell ids" + suffix, diagnostics.bulk_cell_ids) and
          H5WriteDataset1D<double>(
            file, "bulk balance residual" + suffix, diagnostics.bulk_residuals);
      }
      if (written and hull_tracer_statistics_ and ray_tracer_type_ == RayTracerType::MATERIAL_HULL)
      {
        // WriteDiagnostics is const; Entries only hands out the values here.
        auto statistics = hull_statistics_;
        for (const auto& [name, value] : statistics.Entries())
        {
          const std::string attribute = "hull tracer " + std::string(name);
          if (attribute.ends_with("time"))
            written = written and H5CreateAttribute<double>(
                                    file, attribute, 1.0e-9 * static_cast<double>(*value));
          else
            written = written and H5CreateAttribute<uint64_t>(file, attribute, *value);
        }

        // The same statistics for each cell, one dataset per entry.
        const auto entries = statistics.Entries();
        const size_t num_cells = hull_cell_ids_.size();
        written =
          written and H5WriteDataset1D<uint64_t>(file, "hull tracer cell ids", hull_cell_ids_);
        for (size_t entry = 0; entry < entries.size() and written; ++entry)
        {
          const std::string dataset = "hull tracer cell " + std::string(entries[entry].first);
          std::vector<std::uint64_t> counts(num_cells);
          for (size_t n = 0; n < num_cells; ++n)
            counts[n] = hull_cell_values_[n * entries.size() + entry];
          if (dataset.ends_with("time"))
          {
            std::vector<double> seconds(num_cells);
            for (size_t n = 0; n < num_cells; ++n)
              seconds[n] = 1.0e-9 * static_cast<double>(counts[n]);
            written = H5WriteDataset1D<double>(file, dataset, seconds);
          }
          else
            written = H5WriteDataset1D<uint64_t>(file, dataset, counts);
        }
      }
      OpenSnLogicalErrorIf(not written,
                           GetName() + ": failed to write the uncollided diagnostics file.");
    });
}

UncollidedMatrices
UncollidedProblem::ComputeUncollidedIntegrals(const Cell& cell, const Vector3& pt_loc) const
{
  const auto& sdm = *discretization_;

  // Cell mapping
  auto coord_sys = grid_->GetCoordinateSystem();
  auto swf = SpatialWeightFunction::FromCoordinateType(coord_sys);
  const auto& cell_mapping = sdm.GetCellMapping(cell);
  const size_t cell_num_faces = cell.faces.size();
  const size_t cell_num_nodes = cell_mapping.GetNumNodes();
  const auto fe_vol_data = cell_mapping.MakeVolumetricFiniteElementData();

  // Matrices
  DenseMatrix<double> IntV_shapeJ_omega_gradshapeI(cell_num_nodes, cell_num_nodes, 0.);
  std::vector<DenseMatrix<double>> IntS_omega_n_shapeI_shapeJ(cell_num_faces);

  // Gradient Matrix
  for (unsigned int i = 0; i < cell_num_nodes; ++i)
  {
    for (unsigned int j = 0; j < cell_num_nodes; ++j)
    {
      for (const auto& qp : fe_vol_data.GetQuadraturePointIndices())
      {
        const Vector3& qp_xyz = fe_vol_data.QPointXYZ(qp);
        Vector3 omega = ComputeOmega(pt_loc, qp_xyz);

        IntV_shapeJ_omega_gradshapeI(i, j) -= (*swf)(qp_xyz)*fe_vol_data.ShapeValue(j, qp) *
                                              omega.Dot(fe_vol_data.ShapeGrad(i, qp)) *
                                              fe_vol_data.JxW(qp);
      } // for qp
    } // for j
  } // for i

  // Surface matrices
  for (size_t f = 0; f < cell_num_faces; ++f)
  {
    const auto fe_srf_data = cell_mapping.MakeSurfaceFiniteElementData(f);
    IntS_omega_n_shapeI_shapeJ[f] = DenseMatrix<double>(cell_num_nodes, cell_num_nodes, 0.0);

    for (unsigned int i = 0; i < cell_num_nodes; ++i)
    {
      for (unsigned int j = 0; j < cell_num_nodes; ++j)
      {
        for (const auto& qp : fe_srf_data.GetQuadraturePointIndices())
        {
          const Vector3& qp_xyz = fe_srf_data.QPointXYZ(qp);
          Vector3 omega = ComputeOmega(pt_loc, qp_xyz);

          IntS_omega_n_shapeI_shapeJ[f](i, j) +=
            (*swf)(qp_xyz)*omega.Dot(cell.faces[f].normal) * fe_srf_data.ShapeValue(i, qp) *
            fe_srf_data.ShapeValue(j, qp) * fe_srf_data.JxW(qp);

        } // for qp
      } // for j
    } // for i
  } // for f

  return UncollidedMatrices{IntV_shapeJ_omega_gradshapeI, IntS_omega_n_shapeI_shapeJ};
}

void
UncollidedProblem::UpdateBalance(const SourcePoint& source_point)
{
  CALI_CXX_MARK_SCOPE("UpdateBalance");

  const auto& sdm = *discretization_;

  // Point source data
  const Vector3& pt_loc = source_point.location;
  const std::vector<double>& strength = source_point.strength;

  // Each rank holds its share of the balance; the source is counted once. A source on
  // reflecting planes emits only its domain fraction into the domain.
  if (opensn::mpi_comm.rank() == 0)
    for (size_t g = 0; g < num_groups_; ++g)
    {
      production_ += strength[g] * source_point.domain_fraction;
      production_by_group_[g] += strength[g] * source_point.domain_fraction;
      source_strength_ += strength[g];
    }

  std::vector<std::uint64_t> dofs;
  for (const auto& cell : grid_->GetLocalCells())
  {
    const uint64_t c = cell->local_id;
    const auto& cell_mapping = sdm.GetCellMapping(*cell);
    const size_t cell_num_nodes = cell_mapping.GetNumNodes();
    const auto& sigma_t = cell_transport_views_[c].GetXS().GetSigmaTotal();
    const auto& intV_shapeI = unit_cell_matrices_[c].intV_shapeI;

    // Removal rate in cell
    dofs.resize(cell_num_nodes);
    for (size_t i = 0; i < cell_num_nodes; ++i)
      dofs[i] = sdm.MapDOFLocal(*cell, i);
    for (size_t g = 0; g < num_groups_; ++g)
      for (size_t i = 0; i < cell_num_nodes; ++i)
        physical_removal_ +=
          sigma_t[g] * destination_phi_[dofs[i] * num_groups_ + g] * intV_shapeI(i);
  }

  // The outgoing boundary faces of the bulk cells, in the order of the outflow sum. Their surface
  // finite-element data is built over all threads one chunk of faces at a time, which bounds the
  // stored data, and the sum then runs over the chunk in this order.
  std::vector<std::pair<size_t, size_t>> outflow_faces;
  for (const size_t c : bulk_spls_)
  {
    const auto& cell = grid_->GetLocalCell(c);
    for (size_t f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      if (face.has_neighbor or IsReflectingBoundary(face.neighbor_id) or
          cell_face_orientations_[c][f] != FaceOrientation::OUTGOING)
        continue;
      outflow_faces.emplace_back(c, f);
    }
  }
  const size_t num_outflow_faces = outflow_faces.size();
  const size_t chunk_faces = std::min(outflow_chunk_faces, std::max<size_t>(1, num_outflow_faces));
  const size_t num_threads = std::min<size_t>(std::max(1U, opensn_num_threads), chunk_faces);
  std::vector<std::optional<SurfaceFiniteElementData>> outflow_fe_data(chunk_faces);
  const auto swf = SpatialWeightFunction::FromCoordinateType(grid_->GetCoordinateSystem());
  for (size_t chunk_begin = 0; chunk_begin < num_outflow_faces; chunk_begin += chunk_faces)
  {
    const size_t chunk_size = std::min(chunk_faces, num_outflow_faces - chunk_begin);
    for (auto& outflow_data : outflow_fe_data)
      outflow_data.reset();
    RunOnThreads(num_threads,
                 [&](const size_t thread_id)
                 {
                   for (size_t k = thread_id; k < chunk_size; k += num_threads)
                   {
                     const auto& [c, f] = outflow_faces[chunk_begin + k];
                     outflow_fe_data[k].emplace(
                       sdm.GetCellMapping(grid_->GetLocalCell(c)).MakeSurfaceFiniteElementData(f));
                   }
                 });

    for (size_t k = 0; k < chunk_size; ++k)
    {
      const auto& [c, f] = outflow_faces[chunk_begin + k];
      const auto& cell = grid_->GetLocalCell(c);
      const auto& cell_mapping = sdm.GetCellMapping(cell);
      const size_t cell_num_nodes = cell_mapping.GetNumNodes();
      const auto& face = cell.faces[f];
      const auto& outflow_data = outflow_fe_data[k];
      OpenSnLogicalErrorIf(not outflow_data.has_value(),
                           GetName() + ": missing surface data of an outflow face.");
      const auto& fe_srf_data = *outflow_data;
      for (const auto& qp : fe_srf_data.GetQuadraturePointIndices())
      {
        const auto& qp_xyz = fe_srf_data.QPointXYZ(qp);
        const auto omega = ComputeOmega(pt_loc, qp_xyz);
        const double integrand = (*swf)(qp_xyz)*omega.Dot(face.normal) * fe_srf_data.JxW(qp);

        for (size_t g = 0; g < num_groups_; ++g)
          for (size_t i = 0; i < cell_num_nodes; ++i)
          {
            const auto ir = sdm.MapDOFLocal(cell, i);
            out_flow_ +=
              destination_phi_[ir * num_groups_ + g] * integrand * fe_srf_data.ShapeValue(i, qp);
            out_flow_by_group_[g] +=
              destination_phi_[ir * num_groups_ + g] * integrand * fe_srf_data.ShapeValue(i, qp);
          }
      }
    }
  }
}

void
UncollidedProblem::AccumulateMoments(const Vector3& pt_loc)
{
  CALI_CXX_MARK_SCOPE("AccumulateMoments");

  if (moments_.empty())
    return;
  const auto& sdm = *discretization_;
  const size_t num_cells = grid_->GetLocalCellCount();
  const size_t num_moments = moments_.size();
  const size_t num_threads =
    std::min<size_t>(std::max(1U, opensn_num_threads), std::max<size_t>(1, num_cells));
  std::atomic<size_t> next_cell = 0;
  std::exception_ptr worker_exception;
  std::mutex exception_mutex;

  // Each cell is projected on its own: the moment of the projected flux, with the direction of
  // the source, is projected on the cell for every moment and group. The cell mass matrix is
  // reduced once, as GaussElimination does, and the reduction applied to every right-hand side,
  // so the result is that of GaussElimination for each of them.
  auto ProjectCells = [&](const size_t /*thread_id*/)
  {
    try
    {
      std::vector<double> phi_qp(num_groups_);
      std::vector<double> harmonics(num_moments);
      // Right-hand sides, indexed [(moment * groups + group) * nodes + node].
      std::vector<double> rhs;
      std::vector<double> reduced;
      std::vector<double> multipliers;
      std::vector<std::uint64_t> dofs;
      for (size_t cell_index = next_cell.fetch_add(1); cell_index < num_cells;
           cell_index = next_cell.fetch_add(1))
      {
        const auto& cell = grid_->GetLocalCell(cell_index);
        const auto& cell_mapping = sdm.GetCellMapping(cell);
        const size_t n = cell_mapping.GetNumNodes();
        const auto fe_vol_data = cell_mapping.MakeVolumetricFiniteElementData();
        rhs.assign(num_moments * num_groups_ * n, 0.0);
        dofs.resize(n);
        for (size_t i = 0; i < n; ++i)
          dofs[i] = sdm.MapDOFLocal(cell, i);

        for (const auto& qp : fe_vol_data.GetQuadraturePointIndices())
        {
          const auto& qp_xyz = fe_vol_data.QPointXYZ(qp);
          const auto omega = ComputeOmega(pt_loc, qp_xyz);
          OpenSnLogicalErrorIf(omega.Norm() == 0.0,
                               GetName() +
                                 ": point source coincides with a volume quadrature point.");
          const double theta = std::acos(std::clamp(omega.z, -1.0, 1.0));
          const double varphi = std::atan2(omega.y, omega.x);
          // The coordinate systems are Cartesian, whose spatial weight is one.
          const double weighted_jacobian = fe_vol_data.JxW(qp);

          std::fill(phi_qp.begin(), phi_qp.end(), 0.0);
          for (size_t j = 0; j < n; ++j)
          {
            const auto jr = dofs[j];
            const double shape = fe_vol_data.ShapeValue(j, qp);
            for (size_t g = 0; g < num_groups_; ++g)
              phi_qp[g] += shape * destination_phi_[jr * num_groups_ + g];
          }

          for (size_t k = 0; k < num_moments; ++k)
            harmonics[k] = Ylm(moments_[k].ell, moments_[k].m, varphi, theta);
          for (size_t k = 0; k < num_moments; ++k)
            for (size_t i = 0; i < n; ++i)
            {
              const double weight =
                fe_vol_data.ShapeValue(i, qp) * harmonics[k] * weighted_jacobian;
              double* moment_rhs = rhs.data() + k * num_groups_ * n + i;
              for (size_t g = 0; g < num_groups_; ++g)
                moment_rhs[g * n] += phi_qp[g] * weight;
            }
        }

        // Forward elimination of the mass matrix, as GaussElimination (no pivoting).
        const auto& mass = unit_cell_matrices_[cell.local_id].intV_shapeI_shapeJ;
        reduced.resize(n * n);
        multipliers.assign(n * n, 0.0);
        for (size_t r = 0; r < n; ++r)
          for (size_t c = 0; c < n; ++c)
            reduced[r * n + c] = mass(r, c);
        for (size_t i = 0; i + 1 < n; ++i)
        {
          const double factor = 1.0 / reduced[i * n + i];
          for (size_t j = i + 1; j < n; ++j)
          {
            const double val = reduced[j * n + i] * factor;
            multipliers[j * n + i] = val;
            for (size_t k = i + 1; k < n; ++k)
              reduced[j * n + k] -= val * reduced[i * n + k];
          }
        }

        for (size_t k = 0; k < num_moments; ++k)
          for (size_t g = 0; g < num_groups_; ++g)
          {
            double* b = rhs.data() + (k * num_groups_ + g) * n;
            for (size_t i = 0; i + 1 < n; ++i)
            {
              const double bi = b[i];
              for (size_t j = i + 1; j < n; ++j)
                b[j] -= multipliers[j * n + i] * bi;
            }
            for (size_t step = 0; step < n; ++step)
            {
              const size_t i = n - 1 - step;
              double bi = b[i];
              for (size_t j = i + 1; j < n; ++j)
                bi -= reduced[i * n + j] * b[j];
              b[i] = bi / reduced[i * n + i];
            }
          }
        for (size_t k = 0; k < num_moments; ++k)
        {
          auto& moment = accumulated_moments_[k];
          for (size_t i = 0; i < n; ++i)
          {
            double* destination = moment.data() + dofs[i] * num_groups_;
            const double* solution = rhs.data() + k * num_groups_ * n + i;
            for (size_t g = 0; g < num_groups_; ++g)
              destination[g] += solution[g * n];
          }
        }
      }
    }
    catch (...)
    {
      next_cell.store(num_cells);
      std::scoped_lock lock(exception_mutex);
      if (not worker_exception)
        worker_exception = std::current_exception();
    }
  };

  WorkerThreads workers(num_threads > 0 ? num_threads - 1 : 0);
  for (size_t thread_id = 1; thread_id < num_threads; ++thread_id)
    workers.Launch(ProjectCells, thread_id);
  ProjectCells(0);
  workers.JoinAll();
  if (worker_exception)
    std::rethrow_exception(worker_exception);
}

void
UncollidedProblem::WriteFluxMoments(hid_t file)
{
  CALI_CXX_MARK_SCOPE("WriteFluxMoments");

  // Every rank writes its own part of each moment (see WriteRankData): on one rank the local
  // vectors are written without a copy, and when rank 0 writes the file it gathers one moment at
  // a time. The "0,0" dataset is the scalar flux in [local node][group] order (this problem has
  // one moment); with one groupset that is the order of phi_new_local_, which is then written as
  // it is.
  const auto& layout = GetFluxMomentLayout();
  const std::string scalar_flux_message = GetName() + ": failed to write uncollided scalar flux.";
  if (layout.IsNodeMomentGroupOrder())
    WriteRankData<double>(file, "0,0", phi_new_local_.Data(), scalar_flux_message);
  else
    WriteRankData(
      file, "0,0", layout.ToNodeMomentGroupOrder(phi_new_local_.Data()), scalar_flux_message);
  for (size_t i = 0; i < moment_names_.size(); ++i)
    WriteRankData(file,
                  moment_names_[i],
                  accumulated_moments_[i],
                  GetName() + ": failed to write uncollided moment \"" + moment_names_[i] + "\".");
}

void
UncollidedProblem::FinalizeBalance(hid_t file)
{
  CALI_CXX_MARK_SCOPE("FinalizeBalance");

  // Every rank holds its share of the removal and of the outflow.
  if (opensn::mpi_comm.size() > 1)
    for (double* rate :
         {&production_, &source_strength_, &physical_removal_, &reflected_removal_, &out_flow_})
      opensn::mpi_comm.all_reduce(*rate, mpi::op::sum<double>());
  if (opensn::mpi_comm.size() > 1)
    for (auto* rates : {&production_by_group_, &out_flow_by_group_})
    {
      const std::vector<double> local_rates = *rates;
      opensn::mpi_comm.all_reduce(local_rates.data(),
                                  static_cast<int>(local_rates.size()),
                                  rates->data(),
                                  mpi::op::sum<double>());
    }

  // Whether part of a point source on reflecting planes is not emitted into the domain. Compared
  // before the production is summed again by group below, which can change its last bits.
  const bool sources_on_reflecting_planes = source_strength_ != production_;

  // The production and outflow totals are the sums of their rates by group, in group order, as a
  // reader of the file sums them to check them against the totals. The rates of each group and the
  // totals were accumulated over the sources, cells and ranks in different orders, so they would
  // otherwise differ by their rounding errors, which grow with the number of terms.
  const auto sum_in_group_order = [](const std::vector<double>& rates)
  {
    double sum = 0.0;
    for (const double rate : rates)
      sum += rate;
    return sum;
  };
  production_ = sum_in_group_order(production_by_group_);
  out_flow_ = sum_in_group_order(out_flow_by_group_);

  // Without the correction, the removal of the projected flux can exceed the source.
  const double correction_scale = std::max(1.0, production_);
  const double total_removal = physical_removal_ + reflected_removal_;
  const double balance = production_ - (total_removal + out_flow_);
  const double conservation_error = (production_ == 0.0) ? 0.0 : (balance / production_);

  constexpr double balance_warning_tolerance = 1.0e-3;
  // The volumetric sources are not corrected, so with them the balance is not expected to close.
  const bool corrected = conservation_correction_ and hull_source_.empty();
  if (corrected and std::abs(balance) > balance_warning_tolerance * correction_scale)
    log.Log0Warning() << GetName() << ": uncollided balance residual is " << std::setprecision(6)
                      << std::scientific << balance;
  if (conservation_correction_ and not hull_source_.empty())
    log.Log() << "\nThe volumetric sources are not corrected for conservation: the table below "
                 "includes their flux as projected, with its quadrature error, and is not "
                 "expected to close";
  if (not conservation_correction_)
    log.Log() << "\nThe conservation correction is off: the balance of a cell is not enforced. "
                 "The table below is the balance of the uncorrected flux, with the removal of "
                 "the projected flux and the ray-traced leakage through the boundary, and is "
                 "not expected to close.";

  // The PWLD flux can be negative on the outgoing faces of optically thick boundary cells, so the
  // net outflow can be slightly negative and the removal can exceed the production while the
  // balance holds. This is a discretization error, not a failure. Without the correction, the
  // table is not expected to close and this check does not apply.
  if (corrected and out_flow_ < -1.0e-10 * correction_scale)
    log.Log0Warning() << GetName() << ": the net uncollided outflow is negative ("
                      << std::setprecision(6) << std::scientific << out_flow_
                      << ") because the PWLD flux is negative on outgoing boundary faces. Refine "
                         "optically thick cells at vacuum boundaries to reduce it.";

  if (sources_on_reflecting_planes)
    log.Log() << "\nPoint sources lie on reflecting boundaries: the whole sources have strength "
              << std::setprecision(6) << std::scientific << source_strength_
              << ", of which the production rate below is emitted into the domain";
  log.Log() << "\nBalance table:\n"
            << std::setprecision(6) << std::scientific
            << " Removal rate                = " << total_removal << "\n"
            << " Production rate             = " << production_ << "\n"
            << " Out-flow rate               = " << out_flow_ << "\n"
            << " Balance (Production - Loss) = " << balance << "\n"
            << " Conservation error          = " << conservation_error << "\n\n";

  // Write balance parameters to h5. The rates are the totals of all ranks on every rank.
  WriteFileAttribute<double>(
    file, "production", production_, GetName() + ": failed to write uncollided production rate.");
  WriteFileAttribute<double>(
    file, "removal", total_removal, GetName() + ": failed to write uncollided removal rate.");
  WriteFileAttribute<double>(
    file, "out-flow", out_flow_, GetName() + ": failed to write uncollided outflow rate.");
  // The same rates per group. The totals above are their sums in group order.
  WriteFileDataset<double>(file,
                           "production by group",
                           production_by_group_,
                           GetName() + ": failed to write uncollided production rates by group.");
  WriteFileDataset<double>(file,
                           "out-flow by group",
                           out_flow_by_group_,
                           GetName() + ": failed to write uncollided outflow rates by group.");
  WriteFileAttribute<double>(file,
                             "source strength",
                             source_strength_,
                             GetName() + ": failed to write uncollided source strength.");
}

} // namespace opensn
