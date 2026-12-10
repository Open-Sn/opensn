// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/gpu/device_binding.h"
#include "framework/graphs/kba_graph_partitioner.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/mesh_generator/extruder_mesh_generator.h"
#include "framework/mesh/mesh_generator/from_file_mesh_generator.h"
#include "framework/runtime.h"
#include "framework/utils/hdf_utils.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/sweep_wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/lock_free_spsc_queue.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_rows.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_slot_plan.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbcd_sweep_chunk.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <chrono>
#include <limits>
#include <map>
#include <numeric>
#include <thread>
#include <utility>

namespace opensn::test
{
namespace
{

constexpr auto message_bytes = 1024;
constexpr auto polar_points = 264;
constexpr std::size_t angles_per_set = polar_points / 2;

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
MakeStripProblem()
{
  auto grid =
    MakeExtrudedGrid("cbcd_arrival_strip.obj", 3, 3.0, std::make_shared<StripPartitioner>());
  const std::shared_ptr<AngularQuadrature> quad =
    std::make_shared<GLCProductQuadrature3DXYZ>(polar_points, 8, 0);
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  for (int group = 0; group < 2; ++group)
  {
    ParameterBlock entry(std::to_string(group));
    entry.AddParameter("groups_from_to", std::vector<int>{group, group});
    entry.AddParameter("angular_quadrature", quad);
    entry.AddParameter("angle_aggregation_type", std::string("polar"));
    entry.AddParameter("allow_cycles", false);
    groupsets.AddParameter(entry);
  }

  const auto xs_path = std::string(OPENSN_TEST_ROOT) + "/assets/xs/cbc_correction_2g.xs";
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
  params.AddParameter("num_groups", 2);
  params.AddParameter("use_gpus", true);
  params.AddParameter("sweep_type", std::string("CBC"));
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

double
IncomingValue(std::size_t peer_face, unsigned int node, std::size_t angle, std::size_t group)
{
  return 1.0 + static_cast<double>(peer_face) + 0.1 * node + 0.00001 * static_cast<double>(angle) +
         0.04 * static_cast<double>(group);
}

struct SelectedSet
{
  CBCD_AngleSet* angle_set;
  CBCD_FLUDS* fluds;
};

std::vector<cbcd_rows::Word>
CopyFaceRows(const CBCD_FLUDSCommonData& common, const Mesh& grid)
{
  namespace rows = cbcd_rows;
  std::size_t words = grid.GetLocalCellCount();
  for (const auto& cell : grid.GetLocalCells())
  {
    std::size_t nodes = 0;
    for (const auto& face : cell->faces)
      nodes += face.vertex_ids.size();
    words += cell->faces.size() + rows::PermutationWords(nodes);
  }
  std::vector<rows::Word> table(words);
  crb::copy_d2h(table.data(), common.GetDeviceIndex(), table.size());
  return table;
}

void
CheckDeviceRows(const SelectedSet& set, std::vector<std::uint32_t>& heads)
{
  namespace rows = cbcd_rows;
  const auto& common = set.fluds->GetCommonData();
  const auto& grid = *set.angle_set->GetSPDS().GetGrid();
  const auto table = CopyFaceRows(common, grid);
  const auto chains = common.GetNumReceivedChains();
  ASSERT_GE(chains, 2U);
  EXPECT_EQ(common.GetLaggedLayout().local_nodes, 0U);
  EXPECT_EQ(common.GetLaggedReceiveNodeCount(), 0U);
  const auto& ordering = dynamic_cast<const CBC_SPDS&>(set.angle_set->GetSPDS());
  const auto& order = ordering.GetLocalSubgrid();
  std::vector<std::uint32_t> task_by_cell(order.size());
  for (std::uint32_t task = 0; task < order.size(); ++task)
    task_by_cell[order[task]] = task;
  std::vector<detail::CBCOrdinaryFace> ordinary_local;
  for (const auto c : order)
  {
    const auto& cell = grid.GetLocalCell(c);
    for (unsigned int f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      if (ordering.GetCellFaceOrientations()[c][f] != FaceOrientation::OUTGOING or
          not face.has_neighbor or not face.IsNeighborLocal(&grid))
        continue;
      const auto reader = face.GetNeighborLocalID(&grid);
      if (not ordering.IsDelayedLocalDependency(c, reader))
        ordinary_local.push_back({task_by_cell[c],
                                  task_by_cell[reader],
                                  static_cast<std::uint16_t>(face.vertex_ids.size())});
    }
  }
  const auto local_plan = detail::BuildCBCIncomingLocalFaceSlotPlan(
    static_cast<std::uint32_t>(order.size()), ordinary_local);
  EXPECT_GE(local_plan.slot_node_offsets.back(), common.GetLocalBankNodes() + chains);
  heads.resize(chains);
  std::array<bool, 5> head_widths{};
  std::vector<bool> seen(chains, false);
  std::size_t same_cell_writers = 0;
  std::size_t later_writers = 0;
  for (const auto& cell : grid.GetLocalCells())
  {
    const auto* row = rows::Cell(table.data(), cell->local_id);
    for (std::size_t f = 0; f < cell->faces.size(); ++f)
    {
      const auto word = row[f];
      const auto value = word & rows::value_mask;
      if (rows::MatchesDirection<false>(word) and
          (word >> rows::kind_shift) == static_cast<rows::Word>(rows::FaceKind::WIRE) and
          (value & rows::head_bit))
      {
        head_widths.at(cell->faces[f].vertex_ids.size()) = true;
        const auto chain = static_cast<std::uint32_t>(value >> rows::node_bits);
        ASSERT_LT(chain, chains);
        EXPECT_FALSE(seen[chain]);
        seen[chain] = true;
        heads[chain] =
          common.GetIncomingNonlocalFaceBegin(cell->local_id) + (value & rows::node_mask);
      }
      if (rows::MatchesDirection<true>(word))
      {
        const auto kind =
          static_cast<rows::FaceKind>((word ^ rows::outgoing_bit) >> rows::kind_shift);
        same_cell_writers += kind == rows::FaceKind::WIRE and (value & rows::same_cell_bit);
        later_writers += kind == rows::FaceKind::ROOTED;
      }
    }
  }
  EXPECT_TRUE(std::ranges::all_of(seen, [](bool value) { return value; }));
  EXPECT_TRUE(head_widths[3]);
  EXPECT_TRUE(head_widths[4]);
  EXPECT_GT(same_cell_writers, 0U);
  EXPECT_GT(later_writers, 0U);
}

void
CheckReceivedFaces(const SelectedSet& set, std::size_t group, std::span<const std::uint32_t> heads)
{
  const auto& fluds = *set.fluds;
  const auto faces = fluds.GetCommonData().GetIncomingNonlocalFacesFromSource(0);
  for (std::size_t f = 0; f < faces.size(); ++f)
  {
    const auto& face = faces[f];
    // The sweep checks the heads through saved angular flux. It can overwrite their payloads.
    if (std::ranges::find(heads, face.face_index) != heads.end())
      continue;
    const auto offset = set.fluds->GetIncomingPayloadOffsets()[face.face_index];
    const auto* address = fluds.GetNonLocalIncomingPsiBank()->GetData() + offset;
    std::vector<double> values(face.num_face_nodes * fluds.GetStrideSize());
    crb::copy_d2h(values.data(), address, values.size());
    std::size_t i = 0;
    for (unsigned int node = 0; node < face.num_face_nodes; ++node)
      for (const auto angle : set.angle_set->GetAngleIndices())
      {
        EXPECT_EQ(values[i], IncomingValue(f, node, angle, group))
          << "face " << f << ", node " << node << ", angle " << angle;
        ++i;
      }
  }
}

// Assemble a dense PWLD system on the receiver. Use vertex IDs at local interfaces.
void
CheckReceiverFlux(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset, const SelectedSet& set)
{
  const auto& grid = *problem.GetGrid();
  const auto& sdm = problem.GetSpatialDiscretization();
  const auto& quad = *groupset.quadrature;
  const auto& spds = dynamic_cast<const CBC_SPDS&>(set.angle_set->GetSPDS());
  const auto& common = set.fluds->GetCommonData();
  const auto receives = common.GetIncomingNonlocalFacesFromSource(0);
  std::vector<std::size_t> peer_indices(receives.size());
  for (std::size_t face = 0; face < receives.size(); ++face)
    peer_indices.at(receives[face].face_index) = face;
  const auto num_nodes = sdm.GetNumLocalNodes();
  const auto& flux = problem.GetPsiNewLocal().at(groupset.id);
  double max_error = 0.0;
  const auto index = [&](const Cell& cell, unsigned int node)
  { return sdm.MapDOFLocal(cell, node); };
  for (const auto angle : set.angle_set->GetAngleIndices())
  {
    DenseMatrix<double> matrix(num_nodes, num_nodes, 0.0);
    Vector<double> rhs(num_nodes, 0.0);
    const auto omega = quad.GetOmegas()[angle];
    for (const auto& cp : grid.GetLocalCells())
    {
      const auto& cell = *cp;
      const auto& map = sdm.GetCellMapping(cell);
      const auto& mass = problem.GetUnitCellMatrices()[cell.local_id];
      const auto n = map.GetNumNodes();
      for (unsigned int i = 0; i < n; ++i)
        for (unsigned int j = 0; j < n; ++j)
          matrix(index(cell, i), index(cell, j)) =
            omega.Dot(mass.intV_shapeI_gradshapeJ(i, j)) + mass.intV_shapeI_shapeJ(i, j);

      auto incoming = common.GetIncomingNonlocalFaceBegin(cell.local_id);
      for (unsigned int f = 0; f < cell.faces.size(); ++f)
      {
        const auto& face = cell.faces[f];
        const auto mu = omega.Dot(face.normal);
        if (mu >= -1.e-12)
          continue;
        const bool remote = face.has_neighbor and not face.IsNeighborLocal(&grid);
        const auto width = map.GetNumFaceNodes(f);
        for (unsigned int i = 0; i < width; ++i)
          for (unsigned int j = 0; j < width; ++j)
          {
            const auto fi = map.MapFaceNode(f, i);
            const auto fj = map.MapFaceNode(f, j);
            const auto row = index(cell, fi);
            const auto coupling = -mu * mass.intS_shapeI_shapeJ[f](fi, fj);
            matrix(row, index(cell, fj)) += coupling;
            if (remote)
              rhs(row) +=
                coupling * IncomingValue(peer_indices.at(incoming), j, angle, groupset.id);
            else if (face.has_neighbor)
            {
              const auto& from = grid.GetGlobalCell(face.neighbor_id);
              const auto upwind = std::ranges::find(from.vertex_ids, face.vertex_ids[j]);
              ASSERT_NE(upwind, from.vertex_ids.end());
              matrix(row, index(from, upwind - from.vertex_ids.begin())) -= coupling;
            }
          }
        incoming += remote;
      }
    }

    const auto expected = InverseGEPivoting(matrix).Mult(rhs);
    for (const auto& cell : grid.GetLocalCells())
      for (unsigned int node = 0; node < cell->vertex_ids.size(); ++node)
      {
        const auto saved = sdm.MapDOFLocal(*cell, node, groupset.psi_uk_man_, angle, 0);
        const auto error = std::abs(flux.at(saved) - expected(index(*cell, node)));
        max_error = std::max(
          max_error, std::isfinite(error) ? error : std::numeric_limits<double>::infinity());
      }
  }
  EXPECT_LE(max_error, 3.e-11) << "groupset " << groupset.id << ", set " << set.angle_set->GetID();
}

void
SendOrReceiveOneFace(CBCD_AsynchronousCommunicator& comm,
                     const SelectedSet& set,
                     std::size_t set_index,
                     std::size_t group,
                     std::uint32_t peer_face,
                     std::size_t& offset,
                     std::vector<unsigned int>& pending)
{
  const mpi::Tag ack{7422};
  const auto count = [&](std::uint16_t width) { return width * set.fluds->GetStrideSize(); };
  if (mpi_comm.rank() == 0)
  {
    const auto& faces = set.fluds->GetCommonData().GetOutgoingNonlocalFaces();
    const auto it =
      std::ranges::find(faces, peer_face, &CBCD_OutgoingNonlocalFace::destination_face_index);
    const auto destination = set.fluds->GetOutgoingBankRange(it->destination_index);
    auto& bank = *set.fluds->GetNonLocalOutgoingPsiBank();
    const auto size = count(it->num_face_nodes);
    const auto begin = bank.Reserve(destination, size);
    std::vector<double> payload;
    payload.reserve(size);
    for (unsigned int node = 0; node < it->num_face_nodes; ++node)
      for (const auto angle : set.angle_set->GetAngleIndices())
        payload.push_back(IncomingValue(peer_face, node, angle, group));
    auto stream = crb::Stream::get_null_stream();
    auto outgoing = comm.GetOutgoingFaceSpace(destination, 0);
    outgoing.front() = {static_cast<std::uint32_t>(set_index), peer_face, begin, size};
    crb::copy_h2d(bank.GetData() + begin, payload.data(), size, stream);
    stream.synchronize();
    comm.PublishFaces(destination, 0, outgoing.data() + 1);
    std::uint32_t received_face = 0;
    mpi_comm.recv(1, ack, &received_face, 1);
    EXPECT_EQ(received_face, peer_face);
  }
  else
  {
    const auto& face = set.fluds->GetCommonData().GetIncomingNonlocalFacesFromSource(0)[peer_face];
    std::span<const std::uint32_t> arrivals;
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
    while ((arrivals = comm.TakeIncomingDependencies(set_index)).empty())
    {
      if (std::chrono::steady_clock::now() >= deadline)
      {
        ADD_FAILURE() << "Device CBC angle set " << set_index << " timed out waiting for face "
                      << peer_face << ".";
        mpi_comm.abort(1);
      }
      std::this_thread::yield();
    }
    EXPECT_EQ(arrivals.size(), 1U);
    EXPECT_EQ(arrivals.front(), face.cell_local_id);
    if (arrivals.front() < pending.size() and pending[arrivals.front()] != 0 and
        pending[arrivals.front()] != std::numeric_limits<unsigned int>::max())
      --pending[arrivals.front()];
    else
      ADD_FAILURE() << "Unexpected arrival for cell " << arrivals.front();
    EXPECT_EQ(set.fluds->GetIncomingPayloadOffsets()[face.face_index], offset);
    EXPECT_GT(count(face.num_face_nodes) * sizeof(double), message_bytes);
    offset += count(face.num_face_nodes);
    // The receiver observes this face before the sender sends the next one.
    mpi_comm.send(0, ack, peer_face);
  }
}

bool
HasUniqueDestinations(const CBCD_FLUDSCommonData& common)
{
  const auto& faces = common.GetOutgoingNonlocalFaces();
  std::vector<bool> seen(faces.size(), false);
  if (common.GetDestinationPartitions() != std::vector<int>{1})
    return false;
  for (const auto& face : faces)
  {
    const auto destination = face.destination_face_index;
    if (face.destination_index != 0 or destination >= seen.size() or seen[destination])
      return false;
    seen[destination] = true;
  }
  return true;
}

// Use the notices and local successors to release one ready cell per set in each launch.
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
    for (std::size_t a = 0; a < sets.size(); ++a)
    {
      const auto next = std::ranges::find(pending[a], 0U);
      if (next == pending[a].end())
        continue;
      *next = swept;
      cells[a] = static_cast<std::uint32_t>(next - pending[a].begin());
      chunk.AddBatchSlot(0, sets[a].angle_set->GetID(), &cells[a], 1);
    }
    if (std::ranges::all_of(cells, [](auto cell) { return cell == detail::CBC_NO_FACE; }))
      return launched_receive_cells;
    chunk.SubmitFusedLaunch(0);
    while (chunk.IsLaneInFlight(0))
      chunk.PollLane(0);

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

TEST(CBCDArrivalChain, SplitFacesArriveInBothOrders)
{
  bool have_gpu = not GetVisibleGPUIDs().empty();
  mpi_comm.all_reduce(have_gpu, mpi::op::logical_and<bool>());
  if (mpi_comm.size() != 2 or not have_gpu)
    GTEST_SKIP() << "This test requires a GPU on each of two ranks.";

  auto problem = MakeStripProblem();
  std::array<const std::uint64_t*, 2> shared_rows{};
  problem->GetQMomentsLocal().Fill(0.0);
  for (std::size_t g = 0; g < problem->GetGroupsets().size(); ++g)
  {
    auto& groupset = problem->GetGroupset(g);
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
    bool valid_set_count = sets.size() == 2;
    mpi_comm.all_reduce(valid_set_count, mpi::op::logical_and<bool>());
    ASSERT_TRUE(valid_set_count) << "Expected two selected sets on each rank. This rank selected "
                                 << sets.size() << ".";
    std::array<std::size_t, 2> counts{};
    std::array<std::vector<std::uint32_t>, 2> heads;
    bool valid_route = true;
    const auto& order = sets.front().angle_set->GetSPDS().GetLocalSubgrid();
    for (std::size_t a = 0; a < sets.size(); ++a)
    {
      const auto& common = sets[a].fluds->GetCommonData();
      EXPECT_EQ(sets[a].fluds->GetStrideSize(), angles_per_set);
      EXPECT_EQ(sets[a].angle_set->GetSPDS().GetLocalSubgrid(), order);
      if (g == 0)
        shared_rows[a] = common.GetDeviceIndex();
      else
        EXPECT_EQ(common.GetDeviceIndex(), shared_rows[a]);
      if (mpi_comm.rank() == 1)
      {
        CheckDeviceRows(sets[a], heads[a]);
        valid_route = valid_route and common.GetNumOutgoingNonlocalFaces() == 0 and
                      heads[a].size() >= 2 and
                      common.GetIncomingSourcePartitions() == std::vector<int>{0};
        counts[a] = common.GetNumIncomingNonlocalFaces();
        if (auto* addresses = sets[a].fluds->GetDeviceChainAddresses())
        {
          // Zero names a valid received extent. It detects a head that does not publish.
          const std::vector<double> initial(common.GetNumReceivedChains(),
                                            std::bit_cast<double>(0ULL));
          auto stream = crb::Stream::get_null_stream();
          crb::copy_h2d(addresses, initial.data(), initial.size(), stream);
          stream.synchronize();
        }
      }
      else
      {
        valid_route = valid_route and common.GetNumIncomingNonlocalFaces() == 0 and
                      HasUniqueDestinations(common);
        counts[a] = common.GetNumOutgoingNonlocalFaces();
      }
      auto total = counts[a];
      mpi_comm.all_reduce(total, mpi::op::sum<std::size_t>());
      auto maximum = counts[a];
      mpi_comm.all_reduce(maximum, mpi::op::max<std::size_t>());
      ASSERT_EQ(total, 2 * maximum);
      ASSERT_GE(counts[a], 2U);
    }
    mpi_comm.all_reduce(valid_route, mpi::op::logical_and<bool>());
    ASSERT_TRUE(valid_route);
    if (mpi_comm.rank() == 1)
      EXPECT_NE(sets[0].fluds->GetDeviceChainAddresses(), sets[1].fluds->GetDeviceChainAddresses());

    CBCD_AsynchronousCommunicator comm(
      fluds, groupset.id, sets.front().angle_set->GetSweepCommunicator(), 1, message_bytes);
    problem->PrepareDeviceSweep(groupset, false);
    chunk.PrepareDeviceSweep();
    for (const bool reverse : {false, true})
    {
      std::array<std::vector<unsigned int>, 2> pending;
      std::array<std::size_t, 2> completed{};
      if (mpi_comm.rank() == 1)
        for (std::size_t a = 0; a < sets.size(); ++a)
        {
          const auto& spds = dynamic_cast<const CBC_SPDS&>(sets[a].angle_set->GetSPDS());
          pending[a] = spds.GetInitialTaskDependencyCounts();
        }

      comm.Start();
      std::size_t offset = 0;
      std::size_t early_receive_cells = 0;
      const auto num_faces = std::ranges::max(counts);
      for (std::size_t face = 0; face < num_faces; ++face)
      {
        for (std::size_t a = 0; a < sets.size(); ++a)
        {
          if (face >= counts[a])
            continue;
          const auto peer_face = static_cast<std::uint32_t>(reverse ? counts[a] - 1 - face : face);
          SendOrReceiveOneFace(comm, sets[a], a, g, peer_face, offset, pending[a]);
        }
        if (mpi_comm.rank() == 1)
        {
          const auto launched = SweepReadyCells(chunk, sets, pending, completed);
          if (face + 1 < num_faces)
            early_receive_cells += launched;
        }
      }
      if (mpi_comm.rank() == 1)
      {
        EXPECT_GT(early_receive_cells, 0U);
        for (std::size_t a = 0; a < sets.size(); ++a)
        {
          EXPECT_EQ(completed[a], order.size());
          CheckReceivedFaces(sets[a], g, heads[a]);
        }
      }
      comm.Stop();

      if (mpi_comm.rank() == 1)
      {
        for (std::size_t a = 0; a < sets.size(); ++a)
        {
          EXPECT_TRUE(comm.TakeIncomingDependencies(a).empty());
          const auto& set = sets[a];
          std::vector<double> addresses(heads[a].size());
          crb::copy_d2h(addresses.data(), set.fluds->GetDeviceChainAddresses(), addresses.size());
          for (std::size_t i = 0; i < addresses.size(); ++i)
            EXPECT_EQ(std::bit_cast<std::uint64_t>(addresses[i]),
                      set.fluds->GetIncomingPayloadOffsets()[heads[a][i]]);
          auto stream = crb::Stream::get_null_stream();
          set.fluds->CopySaveAngularFluxToDestinationPsi(
            *problem, groupset, *set.angle_set, stream);
          CheckReceiverFlux(*problem, groupset, set);
        }
      }
      mpi_comm.barrier();
    }
  }
}

namespace
{

constexpr std::size_t reference_cell_stride = 10;
constexpr int cyclic_groups = 7;

class DeviceTestProblem : public DiscreteOrdinatesProblem
{
public:
  static std::shared_ptr<DeviceTestProblem> Create(const ParameterBlock& params)
  {
    return Build(std::shared_ptr<DeviceTestProblem>(new DeviceTestProblem(
      MakeInputParameters<DiscreteOrdinatesProblem>("lbs::DiscreteOrdinatesProblem", params))));
  }

  const auto& GetNodalMappings() const { return grid_nodal_mappings_; }

private:
  using DiscreteOrdinatesProblem::DiscreteOrdinatesProblem;
};

std::shared_ptr<DeviceTestProblem>
MakeCyclicProblem(std::shared_ptr<Mesh> grid, int sweep_workers = 1)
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
  options.AddParameter("write_delayed_psi_to_restart", true);
  options.AddParameter("gpu_cbc_sweep_workers", sweep_workers);
  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", cyclic_groups);
  params.AddParameter("use_gpus", true);
  params.AddParameter("sweep_type", std::string("CBC"));
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(options);
  return DeviceTestProblem::Create(params);
}

double
InitialOld(
  std::uint64_t cell, unsigned int face, std::size_t node, std::size_t angle, unsigned int group)
{
  return 4.0 + 0.2 * static_cast<double>(cell) + 0.03 * face + 0.004 * static_cast<double>(node) +
         0.0002 * static_cast<double>(angle) + 0.00001 * group;
}

double
CycleSource(unsigned int sweep, std::uint64_t cell, unsigned int node, unsigned int group)
{
  return 1.0 + 0.7 * sweep + (0.11 + 0.05 * sweep) * static_cast<double>(cell) + 0.017 * node +
         0.13 * group;
}

std::size_t
ReferenceNode(const Cell& cell, std::uint64_t vertex)
{
  const auto it = std::ranges::find(cell.vertex_ids, vertex);
  EXPECT_NE(it, cell.vertex_ids.end());
  return cell.global_id * reference_cell_stride + (it - cell.vertex_ids.begin());
}

using ReferenceFlux = std::vector<std::vector<Vector<double>>>;

double
OldFaceValue(const ReferenceFlux& previous,
             const Cell& cell,
             unsigned int face,
             std::size_t node,
             const Cell& upwind,
             std::size_t angle,
             unsigned int group)
{
  if (previous.empty())
    return InitialOld(cell.global_id, face, node, angle, group);
  return previous.at(group).at(angle)(ReferenceNode(upwind, cell.faces[face].vertex_ids[node]));
}

std::vector<double>
ExpectedLagged(const LBSGroupset& groupset, const Mesh& grid, const ReferenceFlux& flux)
{
  std::vector<double> values;
  for (const auto& set : *groupset.angle_agg)
  {
    const auto& common = dynamic_cast<const CBCD_FLUDS&>(set->GetFLUDS()).GetCommonData();
    for (const auto& lag : common.GetLaggedLayout().local)
    {
      const auto& cell = grid.GetLocalCell(lag.cell);
      const auto& upwind = grid.GetGlobalCell(lag.producer);
      const auto& vertices = cell.faces[lag.face].vertex_ids;
      for (const auto vertex : upwind.faces[lag.producer_face].vertex_ids)
      {
        const auto node = std::ranges::find(vertices, vertex) - vertices.begin();
        for (const auto angle : set->GetAngleIndices())
          for (auto g = groupset.first_group; g <= groupset.last_group; ++g)
            values.push_back(OldFaceValue(flux, cell, lag.face, node, upwind, angle, g));
      }
    }
  }

  // Each rank has one peer. Visit its remote cuts in mesh order.
  for (const auto& set : *groupset.angle_agg)
  {
    const auto& spds = dynamic_cast<const CBC_SPDS&>(set->GetSPDS());
    const auto& orientations = spds.GetCellFaceOrientations();
    for (const auto& cell : grid.GetLocalCells())
      for (unsigned int f = 0; f < cell->faces.size(); ++f)
      {
        if (orientations[cell->local_id][f] != FaceOrientation::INCOMING or
            not spds.IsDelayedRemoteFace(cell->local_id, f))
          continue;
        const auto& face = cell->faces[f];
        const auto& upwind = grid.GetGlobalCell(face.neighbor_id);
        for (std::size_t node = 0; node < face.vertex_ids.size(); ++node)
          for (const auto angle : set->GetAngleIndices())
            for (auto g = groupset.first_group; g <= groupset.last_group; ++g)
              values.push_back(OldFaceValue(flux, *cell, f, node, upwind, angle, g));
      }
  }
  return values;
}

// Solve the global PWLD system for one direction and group. Map each interface by vertex ID.
Vector<double>
ReferenceCycle(const DiscreteOrdinatesProblem& problem,
               const CBC_SPDS& spds,
               const AngularQuadrature& quad,
               std::size_t angle,
               unsigned int group,
               unsigned int sweep,
               const ReferenceFlux& previous)
{
  const auto& grid = *problem.GetGrid();
  const auto dofs = grid.GetGlobalNumberOfCells() * reference_cell_stride;
  DenseMatrix<double> matrix(dofs, dofs, 0.0);
  Vector<double> rhs(dofs, 0.0);
  const auto& sdm = problem.GetSpatialDiscretization();
  const auto omega = quad.GetOmega(angle);
  const auto source_factor = quad.GetMomentToDiscreteOperator()(angle, 0);
  const auto sigma = problem.GetBlockID2XSMap().at(0)->GetSigmaTotal().at(group);
  for (const auto& cell_ptr : grid.GetLocalCells())
  {
    const auto& cell = *cell_ptr;
    const auto first = cell.global_id * reference_cell_stride;
    const auto& mapping = sdm.GetCellMapping(cell);
    const auto& integrals = problem.GetUnitCellMatrices()[cell.local_id];
    const auto n = mapping.GetNumNodes();
    for (std::size_t i = 0; i < n; ++i)
      for (unsigned int j = 0; j < n; ++j)
      {
        const auto mass = integrals.intV_shapeI_shapeJ(i, j);
        matrix(first + i, first + j) =
          omega.Dot(integrals.intV_shapeI_gradshapeJ(i, j)) + sigma * mass;
        rhs(first + i) += source_factor * CycleSource(sweep, cell.global_id, j, group) * mass;
      }
    for (std::size_t i = n; i < reference_cell_stride; ++i)
      matrix(first + i, first + i) = 1.0;

    for (unsigned int f = 0; f < cell.faces.size(); ++f)
    {
      const auto& face = cell.faces[f];
      const auto mu = omega.Dot(face.normal);
      if (mu >= -1.e-12)
        continue;
      const auto* upwind = face.has_neighbor ? &grid.GetGlobalCell(face.neighbor_id) : nullptr;
      const bool cut =
        upwind and (face.IsNeighborLocal(&grid)
                      ? spds.IsDelayedLocalDependency(upwind->local_id, cell.local_id)
                      : spds.IsDelayedRemoteFace(cell.local_id, f));
      const auto width = mapping.GetNumFaceNodes(f);
      for (std::size_t i = 0; i < width; ++i)
        for (std::size_t j = 0; j < width; ++j)
        {
          const auto fi = mapping.MapFaceNode(f, i);
          const auto fj = mapping.MapFaceNode(f, j);
          const auto coupling = -mu * integrals.intS_shapeI_shapeJ[f](fi, fj);
          matrix(first + fi, first + fj) += coupling;
          if (cut)
            rhs(first + fi) += coupling * OldFaceValue(previous, cell, f, j, *upwind, angle, group);
          else if (upwind)
            matrix(first + fi, ReferenceNode(*upwind, face.vertex_ids[j])) -= coupling;
        }
    }
  }
  mpi_comm.all_reduce(static_cast<int>(dofs * dofs), matrix.data(), mpi::op::sum<double>());
  mpi_comm.all_reduce(static_cast<int>(dofs), rhs.data(), mpi::op::sum<double>());
  return InverseGEPivoting(matrix).Mult(rhs);
}

struct ChainHead
{
  std::uint32_t chain;
  std::uint32_t receive;
};

struct ChainRows
{
  std::vector<ChainHead> heads;
  std::vector<cbcd_rows::Word> rooted_readers;
};

// Find chain heads and rooted readers in the uploaded rows.
ChainRows
ReadChainRows(const CBCD_FLUDSCommonData& common, const Mesh& grid)
{
  namespace rows = cbcd_rows;
  const auto table = CopyFaceRows(common, grid);
  ChainRows chains;
  for (const auto& cell : grid.GetLocalCells())
  {
    const auto* row = rows::Cell(table.data(), cell->local_id);
    for (std::size_t f = 0; f < cell->faces.size(); ++f)
    {
      const auto word = row[f];
      if (not rows::MatchesDirection<false>(word))
        continue;
      const auto value = word & rows::value_mask;
      const auto kind = static_cast<rows::FaceKind>(word >> rows::kind_shift);
      if (kind == rows::FaceKind::WIRE and (value & rows::head_bit))
        chains.heads.push_back({static_cast<std::uint32_t>(value >> rows::node_bits),
                                common.GetIncomingNonlocalFaceBegin(cell->local_id) +
                                  static_cast<std::uint32_t>(value & rows::node_mask)});
      else if (kind == rows::FaceKind::ROOTED)
        chains.rooted_readers.push_back(value);
    }
  }
  return chains;
}

void
CompareLagged(const std::vector<double>& actual,
              const std::vector<double>& expected,
              const char* version)
{
  ASSERT_EQ(actual.size(), expected.size()) << version;
  for (std::size_t i = 0; i < expected.size(); ++i)
    EXPECT_NEAR(actual[i], expected[i], 2.e-11) << version << " entry " << i;
}

void
CheckCyclicSweep(DiscreteOrdinatesProblem& problem, unsigned int sweep, ReferenceFlux& previous)
{
  const auto& grid = *problem.GetGrid();
  const auto& sdm = problem.GetSpatialDiscretization();
  auto& source = problem.GetQMomentsLocal();
  for (const auto& cell : grid.GetLocalCells())
    for (unsigned int i = 0; i < sdm.GetCellMapping(*cell).GetNumNodes(); ++i)
      for (unsigned int g = 0; g < cyclic_groups; ++g)
        source.Data()[problem.GetFluxMomentLayout().MapDOF(sdm.MapDOFLocal(*cell, i), 0, g)] =
          CycleSource(sweep, cell->global_id, i, g);

  ReferenceFlux reference(cyclic_groups);
  std::map<std::size_t, const std::uint64_t*> shared_rows;
  for (const auto& groupset : problem.GetGroupsets())
  {
    SCOPED_TRACE(testing::Message() << "sweep " << sweep << ", groupset " << groupset.id);
    auto& aggregation = *groupset.angle_agg;
    const auto& quad = *groupset.quadrature;
    auto& context = dynamic_cast<SweepWGSContext&>(problem.GetWGSContext(groupset.id));
    auto& chunk = dynamic_cast<CBCDSweepChunk&>(*context.sweep_chunk);
    EXPECT_EQ(chunk.NumFusedLanes(), 2U);

    const auto old = ExpectedLagged(groupset, grid, previous);
    if (previous.empty())
      aggregation.SetOldDelayedAngularDOFsFromSTLVector(old);
    const auto before = aggregation.GetOldDelayedAngularDOFsAsSTLVector();
    CompareLagged(before, old, "OLD before sweep");
    aggregation.SetNewDelayedAngularDOFsFromSTLVector(std::vector<double>(old.size(), -2.0));

    context.ApplyInverseTransportOperator(APPLY_FIXED_SOURCES);
    EXPECT_EQ(aggregation.GetOldDelayedAngularDOFsAsSTLVector(), before);
    const auto exchanged = aggregation.GetNewDelayedAngularDOFsAsSTLVector();

    // The bits mark a local cut, a remote cut, and chain bindings on each lane.
    constexpr unsigned int local_cut = 1;
    constexpr unsigned int remote_cut = 2;
    constexpr unsigned int first_lane = 4;
    constexpr unsigned int both_lanes = first_lane | (first_lane << 1);
    std::map<int, unsigned int> coverage;
    int cut_before_receive = 0;
    const auto& saved = problem.GetPsiNewLocal().at(groupset.id);
    for (const auto& set : aggregation)
    {
      const auto& spds = dynamic_cast<const CBC_SPDS&>(set->GetSPDS());
      auto& flud = dynamic_cast<CBCD_FLUDS&>(set->GetFLUDS());
      const auto& common = flud.GetCommonData();
      const auto& layout = common.GetLaggedLayout();
      if (groupset.id == 0)
        shared_rows.emplace(set->GetID(), common.GetDeviceIndex());
      else
        EXPECT_EQ(shared_rows.at(set->GetID()), common.GetDeviceIndex());
      auto& ordering = coverage[spds.GetId()];
      if (not layout.local.empty())
        ordering |= local_cut;
      if (not layout.incoming.empty())
        ordering |= remote_cut;

      for (const auto& cut : layout.incoming)
      {
        const auto& cell = grid.GetLocalCell(cut.cell);
        for (auto f = cut.face + 1; f < cell.faces.size(); ++f)
        {
          const auto& face = cell.faces[f];
          if (face.has_neighbor and not face.IsNeighborLocal(&grid) and
              spds.GetCellFaceOrientations()[cut.cell][f] == FaceOrientation::INCOMING and
              not spds.IsDelayedRemoteFace(cut.cell, f))
            ++cut_before_receive;
        }
      }

      const auto chains = ReadChainRows(common, grid);
      EXPECT_EQ(chains.heads.size(), common.GetNumReceivedChains());
      if (not chains.heads.empty())
      {
        EXPECT_EQ(flud.GetStrideSize(), (groupset.id == 0 ? 1U : 6U) * set->GetNumAngles());
        std::vector<double> addresses(common.GetNumReceivedChains());
        crb::copy_d2h(addresses.data(), flud.GetDeviceChainAddresses(), addresses.size());
        const auto bound = [&](const ChainHead& head)
        {
          return head.chain < addresses.size() and
                 head.receive < common.GetNumIncomingNonlocalFaces() and
                 std::bit_cast<std::uint64_t>(addresses[head.chain]) ==
                   flud.GetIncomingPayloadOffsets()[head.receive];
        };
        const bool all_bound = std::ranges::all_of(chains.heads, bound);
        EXPECT_TRUE(all_bound) << "Wrong chain address in angle set " << set->GetID();
        const auto has_reader = [&](const ChainHead& head)
        {
          return std::ranges::find(chains.rooted_readers, head.chain) !=
                 chains.rooted_readers.end();
        };
        if (all_bound and std::ranges::any_of(chains.heads, has_reader))
          ordering |= first_lane << CBCD_AngleSetWorker(set->GetID(), 2);
      }

      for (auto g = groupset.first_group; g <= groupset.last_group; ++g)
      {
        auto& values = reference[g];
        values.resize(quad.GetNumAngles());
        for (const auto angle : set->GetAngleIndices())
        {
          auto& expected = values[angle];
          expected = ReferenceCycle(problem, spds, quad, angle, g, sweep, previous);
          for (const auto& cell : grid.GetLocalCells())
            for (unsigned int i = 0; i < cell->vertex_ids.size(); ++i)
            {
              const auto index =
                sdm.MapDOFLocal(*cell, i, groupset.psi_uk_man_, angle, g - groupset.first_group);
              EXPECT_NEAR(
                saved.at(index), expected(cell->global_id * reference_cell_stride + i), 2.e-11)
                << "cell " << cell->global_id << ", angle " << angle << ", node " << i << ", group "
                << g;
            }
        }
      }
    }
    unsigned int covered_lanes = 0;
    for (auto& [id, flags] : coverage)
    {
      mpi_comm.all_reduce(flags, mpi::op::bitwise_or<unsigned int>());
      if ((flags & (local_cut | remote_cut)) == (local_cut | remote_cut))
        covered_lanes |= flags & both_lanes;
    }
    EXPECT_EQ(covered_lanes, both_lanes)
      << "Each lane must run a chain in an ordering with both cuts. "
      << testing::PrintToString(coverage);
    mpi_comm.all_reduce(cut_before_receive, mpi::op::sum<int>());
    EXPECT_GT(cut_before_receive, 0);
    CompareLagged(exchanged, ExpectedLagged(groupset, grid, reference), "NEW");
    aggregation.SetOldDelayedAngularDOFsFromSTLVector(exchanged);
  }
  previous = std::move(reference);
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
  auto problem = MakeCyclicProblem(grid, 2);
  ReferenceFlux previous;
  CheckCyclicSweep(*problem, 0, previous);

  problem->SetBlockID2XSMap(problem->GetBlockID2XSMap());
  CheckCyclicSweep(*problem, 1, previous);

  const auto plist = H5Pcreate(H5P_FILE_ACCESS);
  const bool memory_file = plist >= 0 and H5Pset_fapl_core(plist, 4096, false) >= 0;
  const H5FileHandle checkpoint(
    memory_file ? H5Fcreate("cbcd-chain-restart.h5", H5F_ACC_TRUNC, H5P_DEFAULT, plist) : -1);
  if (plist >= 0)
    H5Pclose(plist);
  bool checkpoint_ready = checkpoint.Id() >= 0;
  mpi_comm.all_reduce(checkpoint_ready, mpi::op::logical_and<bool>());
  ASSERT_TRUE(checkpoint_ready);
  bool checkpoint_written = DiscreteOrdinatesProblemIO::WriteRestartData(*problem, checkpoint.Id());
  mpi_comm.all_reduce(checkpoint_written, mpi::op::logical_and<bool>());
  ASSERT_TRUE(checkpoint_written);

  problem = MakeCyclicProblem(grid, 2);
  bool checkpoint_read =
    DiscreteOrdinatesProblemIO::ReadRestartData(*problem, checkpoint.Id(), false, false);
  mpi_comm.all_reduce(checkpoint_read, mpi::op::logical_and<bool>());
  ASSERT_TRUE(checkpoint_read);
  CheckCyclicSweep(*problem, 2, previous);
}

TEST(CBCDFaceRows, PrivateRowsWithoutReceivesMatchPlanner)
{
  if (mpi_comm.size() != 1 or GetVisibleGPUIDs().empty())
    GTEST_SKIP() << "This test requires one rank with a GPU.";

  const auto grid = MakeExtrudedGrid("cbc_mixed_receive.obj", 2, 0.5, nullptr);
  const auto problem = MakeCyclicProblem(grid);
  bool mixed = false;
  for (const auto& set : *problem->GetGroupset(0).angle_agg)
  {
    const auto& spds = dynamic_cast<const CBC_SPDS&>(set->GetSPDS());
    const auto& flud = dynamic_cast<const CBCD_FLUDS&>(set->GetFLUDS());
    const auto& common = flud.GetCommonData();
    EXPECT_EQ(common.GetNumIncomingNonlocalFaces(), 0U);
    EXPECT_EQ(common.GetNumReceivedChains(), 0U);
    const std::vector<std::uint32_t> offsets(grid->GetLocalCellCount() + 1, 0);
    auto inputs = detail::CollectCBCDFaceSlotInputs(spds, problem->GetNodalMappings(), {}, offsets);
    const auto& order = spds.GetLocalSubgrid();
    const auto tasks = static_cast<std::uint32_t>(order.size());
    const auto private_nodes = detail::BuildCBCDFacePrivateSlots(tasks, inputs);
    const auto plan = detail::BuildCBCDFaceSlotPlan(tasks, inputs, private_nodes);
    ASSERT_FALSE(inputs.empty());
    mixed |= std::ranges::any_of(
      inputs, [&](const auto& input) { return input.face.nodes != inputs.front().face.nodes; });
    EXPECT_TRUE(plan.received_chains.empty());
    EXPECT_EQ(common.GetLaggedLocalNodeOffset(true), plan.private_nodes);
    const auto table = CopyFaceRows(common, *grid);
    const auto& face_offsets = spds.GetCellFaceOffsets();
    const auto word = [&](std::uint32_t cell, std::uint32_t incidence)
    { return cbcd_rows::Cell(table.data(), cell)[incidence - face_offsets[cell]]; };
    // An ordering can take the reversed plan of its opposite ordering. That plan has the same
    // number of nodes but can put the faces in other slots. Thus check that the rows are a valid
    // plan: two faces that share a node are in one chain.
    const auto num_cells = grid->GetLocalCellCount();
    std::vector<std::vector<bool>> reach(num_cells, std::vector<bool>(num_cells, false));
    for (std::size_t c = 0; c < num_cells; ++c)
      reach[c][c] = true;
    struct Use
    {
      std::uint32_t writer, reader;
      cbcd_rows::Word begin, end;
    };
    std::vector<Use> uses;
    for (const auto& input : inputs)
    {
      const auto writer = order[input.face.producer];
      const auto incoming = word(input.reader_cell, input.reader_incidence);
      EXPECT_EQ(incoming >> cbcd_rows::kind_shift,
                static_cast<cbcd_rows::Word>(cbcd_rows::FaceKind::LOCAL));
      EXPECT_EQ(word(writer, input.writer_incidence), incoming | cbcd_rows::outgoing_bit);
      const auto begin = incoming & cbcd_rows::value_mask;
      EXPECT_LE(begin + input.face.nodes, plan.private_nodes);
      uses.push_back({writer, input.reader_cell, begin, begin + input.face.nodes});
      reach[writer][input.reader_cell] = true;
    }
    for (std::size_t k = 0; k < num_cells; ++k)
      for (std::size_t i = 0; i < num_cells; ++i)
        for (std::size_t j = 0; j < num_cells; ++j)
          reach[i][j] = reach[i][j] or (reach[i][k] and reach[k][j]);
    for (std::size_t x = 0; x < uses.size(); ++x)
      for (std::size_t y = x + 1; y < uses.size(); ++y)
        if (uses[x].begin < uses[y].end and uses[y].begin < uses[x].end)
          EXPECT_TRUE(reach[uses[x].reader][uses[y].writer] or
                      reach[uses[y].reader][uses[x].writer]);
  }
  EXPECT_TRUE(mixed);
}

TEST(CBCDOutgoingFaceQueue, PublishesOnlyCompletedEntries)
{
  LockFreeSPSCQueue<int> queue(3);
  auto space = queue.GetAppendSpace();
  ASSERT_EQ(space.size(), 3U);
  space[0] = 1;
  space[1] = 2;
  EXPECT_TRUE(queue.Take().empty());

  queue.PublishThrough(space.data() + 2);
  const auto first = queue.Take();
  EXPECT_TRUE(std::ranges::equal(first, std::array{1, 2}));

  space = queue.GetAppendSpace();
  ASSERT_EQ(space.size(), 1U);
  space.front() = 3;
  EXPECT_TRUE(queue.Take().empty());
  queue.PublishThrough(space.data() + 1);
  EXPECT_TRUE(std::ranges::equal(queue.Take(), std::array{3}));
  EXPECT_TRUE(std::ranges::equal(first, std::array{1, 2}));

  queue.Reset();
  EXPECT_EQ(queue.GetAppendSpace().size(), 3U);
  EXPECT_TRUE(queue.Take().empty());
}

} // namespace opensn::test
