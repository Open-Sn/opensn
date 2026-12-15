// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/gpu/device_binding.h"
#include "framework/graphs/kba_graph_partitioner.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/mesh_generator/extruder_mesh_generator.h"
#include "framework/mesh/mesh_generator/from_file_mesh_generator.h"
#include "framework/mpi/sweep_communicator.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/sweep_wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/cbcd_ready_cell.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_slot_plan.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbcd_sweep_chunk.h"
#include "test/unit/common/mesh_builders.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <utility>

namespace opensn::test
{
namespace
{

constexpr auto message_bytes = 1024;
// With this many polar angles, one face of an angle set exceeds message_bytes and is split.
constexpr auto polar_points = 264;

class StripPartitioner : public GraphPartitioner
{
public:
  StripPartitioner() : GraphPartitioner(GetInputParameters()) {}

  std::vector<int> Partition(const std::vector<std::vector<std::uint64_t>>& /*graph*/,
                             const std::vector<Vector3>& centers,
                             int /*num_parts*/) override
  {
    std::vector<int> parts;
    parts.reserve(centers.size());
    for (const auto& center : centers)
      parts.push_back(center.z < 1.0 or (center.z < 2.0 and center.x < 0.5) ? 0 : 1);
    return parts;
  }
};

std::shared_ptr<Mesh>
MakeExtrudedGrid(const char* mesh,
                 int num_layers,
                 double height,
                 const std::shared_ptr<GraphPartitioner>& partitioner)
{
  ParameterBlock file;
  file.AddParameter("filename", std::string(OPENSN_TEST_ROOT) + "/assets/mesh/" + mesh);
  auto file_params = FromFileMeshGenerator::GetInputParameters();
  file_params.AssignParameters(file);

  ParameterBlock inputs("inputs");
  inputs.ChangeToArray();
  inputs.AddParameter(
    "0", std::shared_ptr<MeshGenerator>(std::make_shared<FromFileMeshGenerator>(file_params)));
  ParameterBlock layer("0");
  layer.AddParameter("z", height);
  layer.AddParameter("n", num_layers);
  ParameterBlock layers("layers");
  layers.ChangeToArray();
  layers.AddParameter(layer);

  ParameterBlock extrusion;
  extrusion.AddParameter(inputs);
  extrusion.AddParameter(layers);
  if (partitioner)
    extrusion.AddParameter("partitioner", partitioner);
  auto extrusion_params = ExtruderMeshGenerator::GetInputParameters();
  extrusion_params.AssignParameters(extrusion);
  auto grid = ExtruderMeshGenerator(extrusion_params).Execute();
  grid->SetUniformBlockID(0);
  return grid;
}

std::shared_ptr<DiscreteOrdinatesProblem>
MakeStripProblem(const std::shared_ptr<Mesh>& grid, bool use_gpus)
{
  const std::shared_ptr<AngularQuadrature> quad =
    std::make_shared<GLCProductQuadrature3DXYZ>(polar_points, 8, 0);
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  ParameterBlock entry("0");
  entry.AddParameter("groups_from_to", std::vector<int>{0, 0});
  entry.AddParameter("angular_quadrature", quad);
  entry.AddParameter("angle_aggregation_type", std::string("polar"));
  entry.AddParameter("allow_cycles", not use_gpus);
  groupsets.AddParameter(entry);

  const auto xs_path = std::string(OPENSN_TEST_ROOT) + "/assets/xs/c5g7/XS_water.xs";
  ParameterBlock xs("0");
  xs.AddParameter("block_ids", std::vector<int>{0});
  xs.AddParameter("xs", std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(xs_path)));
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  xs_map.AddParameter(xs);

  ParameterBlock options("options");
  options.AddParameter("save_angular_flux", true);
  options.AddParameter("max_mpi_message_size", message_bytes);
  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", 1);
  params.AddParameter("use_gpus", use_gpus);
  params.AddParameter("sweep_type", std::string(use_gpus ? "CBC" : "AAH"));
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

void
SetSource(DiscreteOrdinatesProblem& problem, double scale)
{
  const auto& sdm = problem.GetSpatialDiscretization();
  const auto& layout = problem.GetFluxMomentLayout();
  auto& source = problem.GetQMomentsLocal();
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
    for (unsigned int node = 0; node < cell->vertex_ids.size(); ++node)
      for (const auto& groupset : problem.GetGroupsets())
        for (auto group = groupset.first_group; group <= groupset.last_group; ++group)
          source.Data()[layout.MapDOF(sdm.MapDOFLocal(*cell, node), 0, group)] =
            scale *
            (1.0 + 0.11 * static_cast<double>(cell->global_id) + 0.017 * node + 0.13 * group);
}

// The largest relative error of the particle balance of `angles`, for each group of `groupset`.
// Summing the discrete equations of one direction over all nodes cancels the interior faces. With
// vacuum boundaries this leaves
//   outflow through the boundary + sigma_t * (volume integral of psi) = volume integral of q,
// which needs no second sweep. `psi` holds nodal values. All ranks must call this function.
double
MaxBalanceError(DiscreteOrdinatesProblem& problem,
                const LBSGroupset& groupset,
                const std::vector<double>& psi,
                const std::vector<std::uint32_t>& angles)
{
  const auto& sdm = problem.GetSpatialDiscretization();
  const auto& layout = problem.GetFluxMomentLayout();
  const auto& m2d = groupset.quadrature->GetMomentToDiscreteOperator();
  const auto q = std::as_const(problem.GetQMomentsLocal()).Data();
  const auto num_groups = groupset.GetNumGroups();
  const auto num_balances = angles.size() * num_groups;
  std::vector<double> local(2 * num_balances, 0.0);
  for (const auto& cell : problem.GetGrid()->GetLocalCells())
  {
    const auto& matrices = problem.GetUnitCellMatrices().at(cell->local_id);
    const auto& sigma_t = problem.GetBlockID2XSMap().at(cell->block_id)->GetSigmaTotal();
    for (std::size_t a = 0; a < angles.size(); ++a)
    {
      const auto& omega = groupset.quadrature->GetOmega(angles[a]);
      for (unsigned int node = 0; node < cell->vertex_ids.size(); ++node)
      {
        double boundary = 0.0;
        for (std::size_t f = 0; f < cell->faces.size(); ++f)
          if (not cell->faces[f].has_neighbor)
            boundary +=
              std::max(omega.Dot(cell->faces[f].normal), 0.0) * matrices.intS_shapeI[f](node);
        const auto volume = matrices.intV_shapeI(node);
        for (unsigned int g = 0; g < num_groups; ++g)
        {
          const auto group = groupset.first_group + g;
          double source = 0.0;
          for (unsigned int m = 0; m < layout.GetNumMoments(); ++m)
            source += m2d(angles[a], m) * q[layout.MapDOF(sdm.MapDOFLocal(*cell, node), m, group)];
          const auto flux =
            psi.at(sdm.MapDOFLocal(*cell, node, groupset.psi_uk_man_, angles[a], g));
          local[a * num_groups + g] += (boundary + sigma_t[group] * volume) * flux;
          local[num_balances + a * num_groups + g] += volume * source;
        }
      }
    }
  }
  std::vector<double> global(local.size());
  mpi_comm.all_reduce(
    local.data(), static_cast<int>(local.size()), global.data(), mpi::op::sum<double>());
  double maximum = 0.0;
  for (std::size_t i = 0; i < num_balances; ++i)
  {
    const auto error = std::abs(global[i] / global[num_balances + i] - 1.0);
    if (not std::isfinite(error))
      return std::numeric_limits<double>::infinity();
    maximum = std::max(maximum, error);
  }
  return maximum;
}

// This allows about 4500 units of round-off for the solves of the cells that a direction crosses.
constexpr double balance_tolerance = 1.0e-12;

std::vector<double>
Sweep(DiscreteOrdinatesProblem& problem, int groupset)
{
  auto& context = dynamic_cast<SweepWGSContext&>(problem.GetWGSContext(groupset));
  context.ApplyInverseTransportOperator(APPLY_FIXED_SOURCES);
  return problem.GetPsiNewLocal().GetNodalVector(groupset);
}

struct SelectedSet
{
  CBCD_AngleSet* angle_set;
  CBCD_FLUDS* fluds;
};

// The local node indices of each outgoing nonlocal face, in the vertex order of the receiving face.
// The faces are sorted by the receiving cell's global ID and its face index.
std::vector<std::vector<std::size_t>>
OutgoingNodes(const DiscreteOrdinatesProblem& problem, const SelectedSet& set)
{
  const auto& grid = *problem.GetGrid();
  const auto& sdm = problem.GetSpatialDiscretization();
  const auto& orientations = set.angle_set->GetSPDS().GetCellFaceOrientations();
  std::map<std::pair<std::uint64_t, int>, std::vector<std::size_t>> by_receiver;
  for (const auto& cell : grid.GetLocalCells())
    for (std::size_t f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];
      if (orientations[cell->local_id][f] != FaceOrientation::OUTGOING or not face.has_neighbor or
          grid.GetGlobalCell(face.neighbor_id).partition_id == mpi_comm.rank())
        continue;
      const auto adjacent = face.GetNeighborAdjacentFaceIndex(&grid);
      auto& nodes = by_receiver[{face.neighbor_id, adjacent}];
      for (const auto vertex : grid.GetGlobalCell(face.neighbor_id).faces.at(adjacent).vertex_ids)
      {
        const auto node = std::ranges::find(cell->vertex_ids, vertex);
        nodes.push_back(sdm.MapDOFLocal(*cell, node - cell->vertex_ids.begin()));
      }
    }
  std::vector<std::vector<std::size_t>> result;
  result.reserve(by_receiver.size());
  for (auto& [receiver, nodes] : by_receiver)
    result.push_back(std::move(nodes));
  return result;
}

template <typename Condition>
void
WaitFor(Condition ready, const char* operation)
{
  const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
  while (not ready())
  {
    if (std::chrono::steady_clock::now() >= deadline)
    {
      ADD_FAILURE() << operation << " timed out on rank " << mpi_comm.rank();
      AbortRun(1);
    }
    std::this_thread::yield();
  }
}

void
SendFace(CBCD_AsynchronousCommunicator& comm,
         const SelectedSet& set,
         std::size_t set_index,
         std::uint32_t peer_face,
         const std::vector<double>& payload)
{
  const auto& faces = set.fluds->GetCommonData().GetOutgoingNonlocalFaces();
  const auto it =
    std::ranges::find(faces, peer_face, &CBCD_OutgoingNonlocalFace::destination_face_index);
  if (it == faces.end() or payload.size() != it->num_face_nodes * set.fluds->GetStrideSize())
  {
    ADD_FAILURE() << "Invalid outgoing payload for face " << peer_face;
    AbortRun(1);
  }
  const auto destination = set.fluds->GetOutgoingBankRange(it->destination_index);
  auto& bank = *set.fluds->GetNonLocalOutgoingPsiBank();
  const auto begin = bank.Reserve(destination, payload.size());
  auto stream = crb::Stream::get_null_stream();
  auto outgoing = comm.GetOutgoingFaceSpace(destination, 0);
  outgoing.front() = {static_cast<std::uint32_t>(set_index), peer_face, begin, payload.size()};
  crb::copy(bank.GetData() + begin, payload, stream);
  stream.synchronize();
  comm.PublishFaces(destination, 0, outgoing.data() + 1);
}

std::size_t
SweepReadyCells(CBCDSweepChunk& chunk,
                const std::vector<SelectedSet>& sets,
                std::array<std::vector<unsigned int>, 2>& pending,
                std::array<std::size_t, 2>& completed)
{
  std::size_t launched_receive_cells = 0;
  const auto swept = std::numeric_limits<unsigned int>::max();
  while (true)
  {
    std::array<std::uint32_t, 2> cells{};
    cells.fill(detail::CBC_NO_FACE);
    std::array<std::uint32_t, 2> ready_cells{};
    for (std::size_t a = 0; a < sets.size(); ++a)
    {
      const auto next = std::ranges::find(pending[a], 0U);
      if (next == pending[a].end())
        continue;
      *next = swept;
      cells[a] = static_cast<std::uint32_t>(next - pending[a].begin());
      // The receiving rank of this test has no outgoing remote faces.
      ready_cells[a] = cells[a];
      const auto& common = sets[a].fluds->GetCommonData();
      if (common.GetIncomingNonlocalFaceBegin(cells[a] + 1) !=
          common.GetIncomingNonlocalFaceBegin(cells[a]))
        ready_cells[a] |= CBCD_REMOTE_FACE_BIT;
      chunk.AddBatchSlot(0, sets[a].angle_set->GetID(), &ready_cells[a], 1);
    }
    if (std::ranges::all_of(cells, [](auto cell) { return cell == detail::CBC_NO_FACE; }))
      return launched_receive_cells;
    chunk.SubmitFusedLaunch(0);
    WaitFor(
      [&]
      {
        chunk.PollLane(0);
        return not chunk.IsLaneInFlight(0);
      },
      "Device CBC lane");

    for (std::size_t a = 0; a < sets.size(); ++a)
    {
      const auto cell = cells[a];
      if (cell == detail::CBC_NO_FACE)
        continue;
      ++completed[a];
      const auto& common = sets[a].fluds->GetCommonData();
      launched_receive_cells +=
        common.GetIncomingNonlocalFaceBegin(cell + 1) != common.GetIncomingNonlocalFaceBegin(cell);
      const auto& spds = dynamic_cast<const CBC_SPDS&>(sets[a].angle_set->GetSPDS());
      for (const auto successor : spds.GetLocalSuccessors(cell))
        --pending[a][successor];
    }
  }
}

} // namespace

TEST(CBCDArrivalChain, RejectsEmptyCommunicatorAngleSets)
{
  const SweepCommunicator communicator(mpi_comm, 1);
  EXPECT_THROW((CBCD_AsynchronousCommunicator({}, 0, communicator, 1, message_bytes)),
               std::invalid_argument);
}

TEST(CBCDArrivalChain, SplitFacesArriveInBothOrders)
{
  bool have_gpu = not GetVisibleGPUIDs().empty();
  mpi_comm.all_reduce(have_gpu, mpi::op::logical_and<bool>());
  if (mpi_comm.size() != 2 or not have_gpu)
    GTEST_SKIP() << "This test requires a GPU on each of two ranks.";

  const auto grid =
    MakeExtrudedGrid("cbcd_arrival_strip.obj", 3, 3.0, std::make_shared<StripPartitioner>());
  auto host = MakeStripProblem(grid, false);
  SetSource(*host, 1.0);
  const auto reference = Sweep(*host, 0);
  auto problem = MakeStripProblem(grid, true);
  auto& groupset = problem->GetGroupset(0);
  const auto& sdm = problem->GetSpatialDiscretization();
  CBCDSweepChunk chunk(*problem, groupset);
  std::vector<SelectedSet> sets;
  std::vector<CBCD_FLUDS*> fluds;
  for (auto* set : chunk.GetAngleSets())
  {
    const auto omega = groupset.quadrature->GetOmegas()[set->GetAngleIndices().front()];
    if (omega.x > std::abs(omega.y) and omega.z > 0.0)
    {
      auto* storage = dynamic_cast<CBCD_FLUDS*>(&set->GetFLUDS());
      sets.push_back({set, storage});
      fluds.push_back(storage);
    }
  }
  bool valid_route = sets.size() == 2;
  mpi_comm.all_reduce(valid_route, mpi::op::logical_and<bool>());
  ASSERT_TRUE(valid_route);
  std::array<std::vector<std::vector<std::size_t>>, 2> outgoing_nodes;
  std::array<std::size_t, 2> counts{};
  for (std::size_t a = 0; a < sets.size(); ++a)
  {
    const auto& common = sets[a].fluds->GetCommonData();
    if (mpi_comm.rank() == 0)
    {
      outgoing_nodes[a] = OutgoingNodes(*problem, sets[a]);
      counts[a] = common.GetNumOutgoingNonlocalFaces();
      valid_route &=
        outgoing_nodes[a].size() == counts[a] and common.GetNumIncomingNonlocalFaces() == 0;
    }
    else
    {
      counts[a] = common.GetNumIncomingNonlocalFaces();
      valid_route &= common.GetNumReceivedChains() >= 2 and
                     common.GetNumOutgoingNonlocalFaces() == 0 and
                     common.GetIncomingSourcePartitions() == std::vector<int>{0};
    }
    auto maximum = counts[a];
    mpi_comm.all_reduce(maximum, mpi::op::max<std::size_t>());
    valid_route &= counts[a] >= 2 and counts[a] == maximum;
  }
  mpi_comm.all_reduce(valid_route, mpi::op::logical_and<bool>());
  ASSERT_TRUE(valid_route);

  const mpi::Tag ack{7422};
  const auto num_faces = std::ranges::max(counts);
  CBCD_AsynchronousCommunicator comm(
    fluds, groupset.id, sets.front().angle_set->GetSweepCommunicator(), 1, message_bytes);
  for (const bool reverse : {false, true})
  {
    const double scale = reverse ? 2.0 : 1.0;
    // The flux is at most scale * max(Q) / sigma_t = 2 * 3.7 / 0.159 = 47. The limit is about 3000
    // units of round-off of that flux, for one sweep through at most 24 cells.
    const double tolerance = 3.0e-11;
    SetSource(*problem, scale);
    problem->PrepareDeviceSweep(groupset);
    chunk.PrepareDeviceSweep();
    auto& psi = problem->GetPsiNewLocal();
    std::array<std::vector<unsigned int>, 2> pending;
    std::array<std::size_t, 2> completed{};
    if (mpi_comm.rank() == 1)
    {
      psi.SetNodalVector(
        groupset.id,
        std::vector<double>(psi.Size(groupset.id), std::numeric_limits<double>::infinity()));
      for (std::size_t a = 0; a < sets.size(); ++a)
        pending[a] = dynamic_cast<const CBC_SPDS&>(sets[a].angle_set->GetSPDS())
                       .GetInitialTaskDependencyCounts();
    }

    comm.Start();
    std::size_t early_receive_cells = 0;
    std::size_t expected_offset = 0;
    for (std::size_t face = 0; face < num_faces; ++face)
    {
      for (std::size_t a = 0; a < sets.size(); ++a)
      {
        if (face >= counts[a])
          continue;
        const auto peer_face = static_cast<std::uint32_t>(reverse ? counts[a] - 1 - face : face);
        const auto& set = sets[a];
        if (mpi_comm.rank() == 0)
        {
          std::vector<double> payload;
          for (const auto node : outgoing_nodes[a][peer_face])
            for (const auto angle : set.angle_set->GetAngleIndices())
              payload.push_back(
                scale * reference.at(node * groupset.quadrature->GetOmegas().size() + angle));
          SendFace(comm, set, a, peer_face, payload);
          std::uint32_t received_face = 0;
          mpi_comm.recv(1, ack, &received_face, 1);
          EXPECT_EQ(received_face, peer_face);
        }
        else
        {
          const auto& received =
            set.fluds->GetCommonData().GetIncomingNonlocalFacesFromSource(0)[peer_face];
          std::span<const std::uint32_t> arrivals;
          WaitFor(
            [&]
            {
              arrivals = comm.TakeIncomingDependencies(a);
              return not arrivals.empty();
            },
            "Device CBC face arrival");
          EXPECT_EQ(arrivals.size(), 1U);
          EXPECT_EQ(arrivals.front(), received.cell_local_id | CBCD_REMOTE_FACE_BIT);
          EXPECT_EQ(set.fluds->GetIncomingPayloadOffsets()[received.face_index], expected_offset);
          expected_offset += received.num_face_nodes * set.fluds->GetStrideSize();
          EXPECT_GT(received.num_face_nodes * set.fluds->GetStrideSize() * sizeof(double),
                    message_bytes);
          auto& dependency = pending[a].at(received.cell_local_id);
          if (dependency != 0 and dependency != std::numeric_limits<unsigned int>::max())
            --dependency;
          else
            ADD_FAILURE() << "Unexpected arrival for cell " << received.cell_local_id;
          mpi_comm.send(0, ack, peer_face);
        }
      }
      if (mpi_comm.rank() == 1)
      {
        const auto launched = SweepReadyCells(chunk, sets, pending, completed);
        if (face + 1 < num_faces)
          early_receive_cells += launched;
      }
    }
    comm.Stop();

    // Rank 0 sent the host flux of its cells, so the two parts must balance together.
    std::vector<double> combined;
    if (mpi_comm.rank() == 0)
      for (const auto value : reference)
        combined.push_back(scale * value);
    if (mpi_comm.rank() == 1)
    {
      EXPECT_GT(early_receive_cells, 0U);
      chunk.MarkDestinationPsiChanged();
      const auto actual = psi.GetNodalVector(groupset.id);
      combined = actual;
      for (std::size_t a = 0; a < sets.size(); ++a)
      {
        EXPECT_EQ(completed[a], grid->GetLocalCellCount());
        EXPECT_TRUE(comm.TakeIncomingDependencies(a).empty());
        for (const auto& cell : grid->GetLocalCells())
          for (unsigned int node = 0; node < cell->vertex_ids.size(); ++node)
            for (const auto angle : sets[a].angle_set->GetAngleIndices())
            {
              const auto dof = sdm.MapDOFLocal(*cell, node, groupset.psi_uk_man_, angle, 0);
              EXPECT_NEAR(actual.at(dof), scale * reference.at(dof), tolerance);
            }
      }
    }
    std::vector<std::uint32_t> angles;
    for (const auto& set : sets)
      angles.insert(angles.end(),
                    set.angle_set->GetAngleIndices().begin(),
                    set.angle_set->GetAngleIndices().end());
    EXPECT_LE(MaxBalanceError(*problem, groupset, combined, angles), balance_tolerance);
  }
}

namespace
{

constexpr int cyclic_groups = 7;

std::shared_ptr<DiscreteOrdinatesProblem>
MakeCyclicProblem(std::shared_ptr<Mesh> grid, bool use_gpus, int sweep_workers = 2)
{
  const std::shared_ptr<AngularQuadrature> quad =
    std::make_shared<GLCProductQuadrature3DXYZ>(4, 8, 0);
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  for (int g = 0; g < 2; ++g)
  {
    ParameterBlock entry(std::to_string(g));
    entry.AddParameter("groups_from_to",
                       g == 0 ? std::vector<int>{0, 0} : std::vector<int>{1, cyclic_groups - 1});
    entry.AddParameter("angular_quadrature", quad);
    entry.AddParameter("angle_aggregation_type", std::string("polar"));
    entry.AddParameter("allow_cycles", true);
    groupsets.AddParameter(entry);
  }

  const auto xs_path = std::string(OPENSN_TEST_ROOT) + "/assets/xs/c5g7/XS_water.xs";
  ParameterBlock xs("0");
  xs.AddParameter("block_ids", std::vector<int>{0});
  xs.AddParameter("xs", std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(xs_path)));
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  xs_map.AddParameter(xs);

  ParameterBlock options("options");
  options.AddParameter("save_angular_flux", true);
  options.AddParameter("max_mpi_message_size", 1024);
  options.AddParameter("gpu_cbc_sweep_workers", sweep_workers);
  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", cyclic_groups);
  params.AddParameter("use_gpus", use_gpus);
  params.AddParameter("sweep_type", std::string(use_gpus ? "CBC" : "AAH"));
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

double
MaxDifference(const std::vector<double>& actual, const std::vector<double>& expected)
{
  if (actual.size() != expected.size())
    return std::numeric_limits<double>::infinity();

  double maximum = 0.0;
  for (std::size_t i = 0; i < actual.size(); ++i)
  {
    const auto difference = std::abs(actual[i] - expected[i]);
    if (not std::isfinite(difference))
      return std::numeric_limits<double>::infinity();
    maximum = std::max(maximum, difference);
  }
  return maximum;
}

std::vector<double>
ConvergeFixedSource(DiscreteOrdinatesProblem& problem, int groupset)
{
  auto& aggregation = *problem.GetGroupset(groupset).angle_agg;
  auto old = aggregation.GetOldDelayedAngularDOFsAsSTLVector();
  if (problem.UseGPUs())
  {
    for (std::size_t i = 0; i < old.size(); ++i)
      old[i] = 4.0 + 0.001 * static_cast<double>(i);
    aggregation.SetOldDelayedAngularDOFsFromSTLVector(old);
  }
  std::vector<double> flux;
  for (int sweep = 0; sweep < 64; ++sweep)
  {
    aggregation.SetNewDelayedAngularDOFsFromSTLVector(std::vector<double>(old.size(), -2.0));
    flux = Sweep(problem, groupset);
    EXPECT_EQ(aggregation.GetOldDelayedAngularDOFsAsSTLVector(), old);
    auto next = aggregation.GetNewDelayedAngularDOFsAsSTLVector();
    auto change = MaxDifference(next, old);
    mpi_comm.all_reduce(change, mpi::op::max<double>());
    aggregation.SetOldDelayedAngularDOFsFromSTLVector(next);
    old = std::move(next);
    // This is about 40 units of round-off of the largest flux, 3.7 / 0.159 = 23.
    if (change <= 2.0e-13)
      return flux;
    if (not std::isfinite(change))
      break;
  }
  ADD_FAILURE() << "Delayed angular flux did not converge for groupset " << groupset;
  return flux;
}

void
CheckSweeps(DiscreteOrdinatesProblem& device, DiscreteOrdinatesProblem& host)
{
  // The boundaries are vacuum, so a direction crosses few lagged faces and the error left by the
  // iteration is of the order of its last change, 2e-13. The rest of the limit is for round-off:
  // about 4000 units for a flux of at most 23.
  constexpr double flux_tolerance = 2.0e-11;
  SetSource(host, 1.0);
  SetSource(device, 1.0);
  std::vector<std::vector<double>> expected;
  for (const auto& groupset : device.GetGroupsets())
  {
    SCOPED_TRACE(groupset.id);
    expected.push_back(ConvergeFixedSource(host, groupset.id));
    const auto actual = ConvergeFixedSource(device, groupset.id);
    EXPECT_LE(MaxDifference(actual, expected.back()), flux_tolerance);
    std::vector<std::uint32_t> angles(groupset.quadrature->GetNumAngles());
    std::iota(angles.begin(), angles.end(), 0);
    EXPECT_LE(MaxBalanceError(device, groupset, actual, angles), balance_tolerance);
  }

  std::vector<std::vector<double>> saved_old;
  for (const auto& groupset : device.GetGroupsets())
    saved_old.push_back(groupset.angle_agg->GetOldDelayedAngularDOFsAsSTLVector());
  device.SetBlockID2XSMap(device.GetBlockID2XSMap());
  SetSource(device, 1.0);
  for (const auto& groupset : device.GetGroupsets())
  {
    SCOPED_TRACE(groupset.id);
    auto& aggregation = *groupset.angle_agg;
    EXPECT_EQ(aggregation.GetOldDelayedAngularDOFsAsSTLVector(), saved_old.at(groupset.id));
    const auto actual = Sweep(device, groupset.id);
    EXPECT_LE(MaxDifference(actual, expected.at(groupset.id)), flux_tolerance);
    EXPECT_LE(
      MaxDifference(aggregation.GetNewDelayedAngularDOFsAsSTLVector(), saved_old.at(groupset.id)),
      flux_tolerance);
  }
}

} // namespace

TEST(CBCDFaceRows, FirstSweepWithLaggedFaceBeforeOrdinaryFace)
{
  bool have_gpu = not GetVisibleGPUIDs().empty();
  mpi_comm.all_reduce(have_gpu, mpi::op::logical_and<bool>());
  if (mpi_comm.size() != 2 or not have_gpu)
    GTEST_SKIP() << "This test requires a GPU on each of two ranks.";

  ParameterBlock split;
  split.AddParameter("ny", 2);
  split.AddParameter("ycuts", std::vector<double>{0.6});
  auto partition_params = KBAGraphPartitioner::GetInputParameters();
  partition_params.AssignParameters(split);
  const auto grid = MakeExtrudedGrid(
    "cbc_mixed_receive.obj", 1, 0.25, std::make_shared<KBAGraphPartitioner>(partition_params));
  auto host = MakeCyclicProblem(grid, false);
  auto device = MakeCyclicProblem(grid, true);
  const auto& groupset = device->GetGroupset(0);
  auto& context = dynamic_cast<SweepWGSContext&>(device->GetWGSContext(groupset.id));
  auto& chunk = dynamic_cast<CBCDSweepChunk&>(*context.sweep_chunk);
  EXPECT_EQ(chunk.NumFusedLanes(), 2U);
  bool local_cut = false;
  bool remote_cut = false;
  bool received_chain = false;
  bool cut_before_receive = false;
  for (const auto& set : *groupset.angle_agg)
  {
    const auto& spds = dynamic_cast<const CBC_SPDS&>(set->GetSPDS());
    const auto& common = dynamic_cast<const CBCD_FLUDS&>(set->GetFLUDS()).GetCommonData();
    const auto& layout = common.GetLaggedLayout();
    local_cut |= not layout.local.empty();
    remote_cut |= not layout.incoming.empty();
    received_chain |= common.GetNumReceivedChains() != 0;
    for (const auto& cut : layout.incoming)
    {
      const auto& cell = grid->GetLocalCell(cut.cell);
      for (auto f = cut.face + 1; f < cell.faces.size(); ++f)
        cut_before_receive |=
          cell.faces[f].has_neighbor and not cell.faces[f].IsNeighborLocal(grid.get()) and
          spds.GetCellFaceOrientations()[cut.cell][f] == FaceOrientation::INCOMING and
          not spds.IsDelayedRemoteFace(cut.cell, f);
    }
  }
  mpi_comm.all_reduce(local_cut, mpi::op::logical_or<bool>());
  mpi_comm.all_reduce(remote_cut, mpi::op::logical_or<bool>());
  mpi_comm.all_reduce(received_chain, mpi::op::logical_or<bool>());
  mpi_comm.all_reduce(cut_before_receive, mpi::op::logical_or<bool>());
  EXPECT_TRUE(local_cut and remote_cut and received_chain and cut_before_receive);
  CheckSweeps(*device, *host);
}

TEST(CBCDFaceRows, SingleRankSweepMatchesHost)
{
  if (mpi_comm.size() != 1 or GetVisibleGPUIDs().empty())
    GTEST_SKIP() << "This test requires one rank with a GPU.";

  const auto grid = MakeExtrudedGrid("cbc_mixed_receive.obj", 2, 0.5, nullptr);
  const auto device = MakeCyclicProblem(grid, true, 1);
  const auto host = MakeCyclicProblem(grid, false, 1);
  CheckSweeps(*device, *host);
}

} // namespace opensn::test
