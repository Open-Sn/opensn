// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds_common_data.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{
class CuttableCBCSPDS : public CBC_SPDS
{
public:
  using CBC_SPDS::ApplyRemoteCycleFaces;
  using CBC_SPDS::CBC_SPDS;
};

using Edge = std::pair<std::uint32_t, std::uint32_t>;
std::shared_ptr<Mesh>
MakeFaceMesh(const std::vector<int>& owners, const std::vector<Edge>& edges)
{
  auto grid = Mesh::New();
  std::vector<std::shared_ptr<Cell>> cells;
  for (std::size_t id = 0; id < owners.size(); ++id)
  {
    auto cell = std::make_shared<Cell>(CellType::POLYHEDRON, CellType::POLYHEDRON);
    cell->global_id = id;
    cell->partition_id = owners[id];
    cells.push_back(cell);
    grid->AddGlobalCell(cell);
  }
  std::uint64_t vertex = 0;
  for (const auto& [u, v] : edges)
  {
    CellFace outgoing;
    outgoing.has_neighbor = true;
    outgoing.neighbor_id = v;
    outgoing.normal = Vector3{1, 0, 0};
    outgoing.vertex_ids = {vertex++};
    auto incoming = outgoing;
    incoming.neighbor_id = u;
    incoming.normal = Vector3{-1, 0, 0};
    cells[u]->faces.push_back(outgoing);
    cells[v]->faces.push_back(incoming);
  }
  return grid;
}

std::vector<CellFaceNodalMapping>
MakeMappings(const Mesh& grid)
{
  std::vector<CellFaceNodalMapping> mappings(grid.GetLocalCellCount());
  for (const auto& cell : grid.GetLocalCells())
    for (const auto& face : cell->faces)
      mappings[cell->local_id].emplace_back(
        face.GetNeighborAdjacentFaceIndex(&grid), std::vector<short>{0}, std::vector<short>{0});
  return mappings;
}

void
CheckPeerIndices(const CBC_FLUDSCommonData& common)
{
  const auto& spds = common.GetSPDS();
  const auto& grid = *spds.GetGrid();
  const auto& orientations = spds.GetCellFaceOrientations();
  for (const auto& cell : grid.GetLocalCells())
    for (unsigned int f = 0; f < cell->faces.size(); ++f)
    {
      const auto& face = cell->faces[f];
      if (face.IsNeighborLocal(&grid) or
          orientations[cell->local_id][f] != FaceOrientation::OUTGOING)
        continue;
      const bool delayed = common.IsDelayedNonlocalOutgoingFace(cell->local_id, f);
      if (delayed)
      {
        const auto& layout = common.GetLaggedLayout();
        const auto& info = common.GetDelayedNonlocalOutgoingFace(cell->local_id, f);
        ASSERT_LT(info.peer_index, layout.destinations.size());
        EXPECT_EQ(layout.destinations[info.peer_index].rank, face.GetNeighborPartitionID(&grid));
        EXPECT_EQ(common.OutgoingFaceSlot(cell->local_id, f),
                  CBC_FLUDSCommonData::INVALID_FACE_SLOT);
        continue;
      }
      const auto& peers = spds.GetLocationSuccessors();
      const auto index = common.OutgoingPeerIndex(cell->local_id, f);
      ASSERT_LT(index, peers.size());
      EXPECT_EQ(peers[index], face.GetNeighborPartitionID(&grid));
      EXPECT_NE(common.OutgoingFaceSlot(cell->local_id, f), CBC_FLUDSCommonData::INVALID_FACE_SLOT);
    }
}

} // namespace

TEST(CBCFaceSlotSetup, MixedSuccessorIndicesAndRebuiltCommonData)
{
  if (mpi_comm.size() < 3)
    GTEST_SKIP() << "Mixed ordinary and delayed successor locations require at least three ranks";
  const auto grid = MakeFaceMesh({0, 1, 2}, {{0, 1}, {0, 2}, {2, 0}});
  const auto info =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*grid));
  CuttableCBCSPDS spds(0, Vector3{1, 0, 0}, grid, info, true);
  const auto mappings = MakeMappings(*grid);
  // Location 2 is the first delayed successor of rank 0.
  for (const auto& fas : std::vector<std::vector<int>>{{0, 2}, {2, 0}, {0, 2}})
  {
    const auto rank = mpi_comm.rank();
    std::vector<std::uint32_t> cuts;
    if (rank == 0 or rank == 2)
      cuts.push_back(
        static_cast<std::uint32_t>(fas.front() == 0 ? (rank == 0 ? 1 : 0) : (rank == 0 ? 2 : 1)));
    spds.ApplyRemoteCycleFaces(std::move(cuts));
    auto common = CBC_FLUDSCommonData::MakeAlpha(spds, mappings);
    common->FinalizeBeta();
    CheckPeerIndices(*common);
    // On rank 0, face 1 goes to cell 2 and face 2 comes from cell 2. Each pass cuts one of them.
    if (mpi_comm.rank() == 0)
    {
      const bool cut_outgoing = fas.front() == 0;
      EXPECT_FALSE(common->IsDelayedNonlocalOutgoingFace(0, 0));
      EXPECT_EQ(common->IsDelayedNonlocalOutgoingFace(0, 1), cut_outgoing);
      EXPECT_EQ(common->IsDelayedNonlocalIncomingFace(0, 2), not cut_outgoing);
      if (cut_outgoing)
        EXPECT_EQ(common->GetDelayedNonlocalOutgoingFace(0, 1).peer_index, 0U);
    }
  }
}

TEST(CBCFaceSlotSetup, LocalOnlyCyclesHaveNoNonlocalPeers)
{
  const auto grid = MakeFaceMesh(std::vector<int>(3, mpi_comm.rank()), {{0, 1}, {1, 2}, {2, 0}});
  const auto info =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*grid));
  CBC_SPDS spds(0, Vector3{1, 0, 0}, grid, info, true);
  const auto mappings = MakeMappings(*grid);
  // Use a nonfatal check so that every rank gets to the collective setup in FinalizeBeta.
  EXPECT_FALSE(spds.GetLocalSweepFAS().empty());
  EXPECT_TRUE(spds.GetRemoteCycleFaces().empty());
  for (int repeat = 0; repeat < 2; ++repeat)
  {
    auto common = CBC_FLUDSCommonData::MakeAlpha(spds, mappings);
    common->FinalizeBeta();
    for (const auto& cell : grid->GetLocalCells())
      for (unsigned int f = 0; f < cell->faces.size(); ++f)
        EXPECT_EQ(common->OutgoingPeerIndex(cell->local_id, f),
                  CBC_FLUDSCommonData::INVALID_PEER_INDEX);
  }
}

TEST(CBCBreakCycles, RejectsDifferentFaceCachesCollectively)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "CBC rank-graph validation requires at least two ranks";
  const auto grid = MakeFaceMesh({0, 1}, {{0, 1}});
  const auto info =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*grid));
  const auto copy =
    mpi_comm.rank() == 0 ? std::make_shared<const SPDSFaceNeighborInfoVec>(*info) : info;
  const auto spds = std::make_shared<CBC_SPDS>(
    0, Vector3{1, 0, 0}, grid, info, true);
  const std::vector<std::shared_ptr<CBC_SPDS>> orderings{spds};
  const std::vector<int> owners{0};
  EXPECT_THROW(CBC_SPDS::BreakCycles(orderings, *copy, owners), std::logic_error);
  EXPECT_TRUE(spds->GetRemoteCycleFaces().empty());
}

TEST(CBCBreakCycles, KeepsEarlierRemoteCuts)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "A cross-rank cycle requires at least two ranks";
  const auto grid = MakeFaceMesh({0, 1, 0, 1}, {{0, 1}, {1, 0}, {2, 3}, {3, 2}});
  const auto info =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*grid));
  auto spds = std::make_shared<CuttableCBCSPDS>(0, Vector3{1, 0, 0}, grid, info, true);
  const bool has_cells = mpi_comm.rank() < 2;
  spds->ApplyRemoteCycleFaces(has_cells ? std::vector<std::uint32_t>{0}
                                        : std::vector<std::uint32_t>{});
  const std::vector<std::shared_ptr<CBC_SPDS>> orderings{spds};
  const std::vector<int> owners{0};
  // The first call must preserve the earlier cut and the second must be idempotent.
  CBC_SPDS::BreakCycles(orderings, *info, owners);
  const std::vector<std::uint32_t> cuts(spds->GetRemoteCycleFaces().begin(),
                                        spds->GetRemoteCycleFaces().end());
  EXPECT_EQ(cuts.size(), has_cells ? 2U : 0U);
  // The faces of the second cell pair are flat indices 2 and 3 on either rank.
  std::uint32_t later_cut = std::numeric_limits<std::uint32_t>::max();
  if (has_cells and cuts.size() == 2)
  {
    EXPECT_EQ(cuts.front(), 0U);
    later_cut = cuts.back();
    EXPECT_TRUE(later_cut == 2 or later_cut == 3);
  }
  auto root_cut = later_cut;
  mpi_comm.broadcast(root_cut, 0);
  if (has_cells)
    EXPECT_EQ(later_cut, root_cut);
  CBC_SPDS::BreakCycles(orderings, *info, owners);
  EXPECT_TRUE(std::ranges::equal(spds->GetRemoteCycleFaces(), cuts));
}

TEST(CBCFaceSlotSetup, RejectDuplicateRemoteCut)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "This test requires a remote receiving cell.";
  if (mpi_comm.rank() != 0)
    return;
  // Flat face 0 is the remote face from cell 0 to cell 1. Only the duplicate is invalid.
  const auto grid = MakeFaceMesh({0, 1}, {{0, 1}});
  const auto info =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*grid));
  CuttableCBCSPDS spds(0, Vector3{1, 0, 0}, grid, info, true);
  EXPECT_NO_THROW(spds.ApplyRemoteCycleFaces({0}));
  EXPECT_THROW(spds.ApplyRemoteCycleFaces({0, 0}), std::logic_error);
}

namespace
{
void
ExpectRejectedSlots(const std::vector<std::uint64_t>& records, bool delayed)
{
  const auto grid = MakeFaceMesh({0, 1}, {{0, 1}, {0, 1}});
  const auto info =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*grid));
  CuttableCBCSPDS spds(0, Vector3{1, 0, 0}, grid, info, true);
  if (delayed)
  {
    spds.ApplyRemoteCycleFaces({0, 1});
  }
  const auto mappings = MakeMappings(*grid);
  auto common = CBC_FLUDSCommonData::MakeAlpha(spds, mappings);
  EXPECT_THROW(common->InitializeBetaElements({{1, records}}), std::logic_error);
  EXPECT_THROW(common->CheckFinalized(), std::logic_error);
  const std::uint64_t flag = delayed ? 1 : 0;
  const std::map<int, std::vector<std::uint64_t>> valid{{1, {1, 0, 0, flag, 1, 1, 1, flag}}};
  EXPECT_NO_THROW(common->InitializeBetaElements(valid));
  EXPECT_NO_THROW(common->CheckFinalized());
  CheckPeerIndices(*common);
  EXPECT_THROW(common->InitializeBetaElements(valid), std::logic_error);
}
} // namespace

TEST(CBCFaceSlotSetup, MalformedReceivedSlotRecords)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "This test requires a remote receiving cell.";
  if (mpi_comm.rank() != 0)
    return;
  ExpectRejectedSlots({1, 0, 0, 2, 1, 1, 1, 1}, true);
  ExpectRejectedSlots({1, 0, 0, 1, 1, 1, 1, 0}, false);
  ExpectRejectedSlots({1, 0, 0, 0, 1, 1, 1, 1}, true);
  ExpectRejectedSlots({1, 2, 0, 0, 1, 1, 1, 0}, false);
  if constexpr (std::numeric_limits<unsigned int>::max() <
                std::numeric_limits<std::uint64_t>::max())
  {
    constexpr auto face_wrap =
      static_cast<std::uint64_t>(std::numeric_limits<unsigned int>::max()) + 1;
    ExpectRejectedSlots({1, face_wrap, 0, 0, 1, 1, 1, 0}, false);
  }
  ExpectRejectedSlots({1, 0, 0, 0, 1, 0, 1, 0}, false); // Duplicate receiving endpoint.
  ExpectRejectedSlots({std::numeric_limits<std::uint64_t>::max(), 0, 0, 0, 1, 1, 1, 0}, false);
  ExpectRejectedSlots({1, 0, CBC_FLUDSCommonData::INVALID_FACE_SLOT, 0, 1, 1, 1, 0}, false);
  ExpectRejectedSlots({1, 0, 0, 0, 1, 1, 1}, false); // Truncated record.
  ExpectRejectedSlots({}, false);                    // Missing records.
}
