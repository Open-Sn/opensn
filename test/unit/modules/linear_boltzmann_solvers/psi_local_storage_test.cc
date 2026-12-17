// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/cpu_psi_local_storage.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/math/unknown_manager/unknown_manager.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "framework/gpu/device_binding.h"
#include "test/unit/common/mesh_builders.h"
#include <gtest/gtest.h>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using namespace opensn;

namespace
{

using Layout = PsiLocalStorage::GroupsetLayout;

/// Position of a direction in the layout: S, the directions before its angle set, k, its position
/// in the angle set, and n, the size of the angle set.
struct DirectionPosition
{
  std::size_t S = 0;
  std::size_t k = 0;
  std::size_t n = 0;
};

std::vector<DirectionPosition>
DirectionPositions(const Layout& layout)
{
  std::size_t num_directions = 0;
  for (const auto& angle_set : layout.angle_sets)
    num_directions += angle_set.size();
  std::vector<DirectionPosition> positions(num_directions);
  std::size_t S = 0;
  for (const auto& angle_set : layout.angle_sets)
  {
    for (std::size_t k = 0; k < angle_set.size(); ++k)
      positions[angle_set[k]] = {S, k, angle_set.size()};
    S += angle_set.size();
  }
  return positions;
}

/// Expected position of an element, from the documented layouts.
std::size_t
ExpectedIndex(bool gpu_layout,
              const DirectionPosition& p,
              std::size_t A,
              std::size_t G,
              std::size_t O_c,
              std::size_t N_c,
              std::size_t g,
              std::size_t i)
{
  if (gpu_layout)
    return O_c * A * G + p.S * G * N_c + i * p.n * G + p.k * G + g;
  return O_c * A * G + ((p.S + p.k) * G + g) * N_c + i;
}

/**
 * Whether GPU storage can be tested: OpenSn was built with GPU support and this process sees a
 * GPU. GetVisibleGPUIDs returns an empty list without GPU support. BindDevice alone does not
 * establish this, since it succeeds on a rank that sees no GPU.
 */
bool
HasUsableGPU()
{
  return not GetVisibleGPUIDs().empty();
}

/// The storages to test: CPU always, and GPU when HasUsableGPU().
std::vector<std::pair<std::string, std::unique_ptr<PsiLocalStorage>>>
MakeStorages()
{
  std::vector<std::pair<std::string, std::unique_ptr<PsiLocalStorage>>> storages;
  storages.emplace_back("cpu", MakePsiLocalStorage(false));
  if (HasUsableGPU())
    storages.emplace_back("gpu", MakePsiLocalStorage(true));
  return storages;
}

/// Whether host values of `psi` are a separate copy of its device values.
bool
HasSeparateHostCopy(const std::string& kind)
{
  return kind == "gpu" and not LBSProblem::HasIntegratedMemory();
}

/// Check every element's address against the documented layout, and that the elements of a
/// groupset fill its values exactly once.
void
CheckLayout(PsiLocalStorage& psi,
            bool gpu_layout,
            const Mesh& grid,
            const SpatialDiscretization& sdm,
            const std::vector<Layout>& layouts)
{
  for (std::size_t gs = 0; gs < layouts.size(); ++gs)
  {
    const auto& layout = layouts[gs];
    const auto positions = DirectionPositions(layout);
    const std::size_t A = positions.size();
    const std::size_t G = layout.num_groups;
    ASSERT_TRUE(psi.IsAllocated(gs));
    ASSERT_EQ(psi.Size(gs), sdm.GetNumLocalNodes() * A * G);
    if (psi.Size(gs) == 0)
      continue;

    // The element with expected index 0: node 0 of the cell numbered first, group 0 of the first
    // direction of the first angle set.
    std::uint32_t first_cell = 0;
    for (const auto& cell : grid.GetLocalCells())
      if (sdm.MapDOFLocal(*cell, 0) == 0)
        first_cell = cell->local_id;
    const double* base = &psi.Get(first_cell, layout.angle_sets.front().front(), gs, 0, 0);

    std::set<std::size_t> seen;
    for (const auto& cell : grid.GetLocalCells())
    {
      const auto c = cell->local_id;
      const std::size_t N_c = sdm.GetCellMapping(*cell).GetNumNodes();
      const std::size_t O_c = sdm.MapDOFLocal(*cell, 0);
      EXPECT_EQ(psi.GetCellNumNodes(c), N_c);
      EXPECT_EQ(psi.GetCellNodeOffset(c), O_c);
      for (std::uint32_t d = 0; d < A; ++d)
        for (unsigned int g = 0; g < G; ++g)
          for (std::uint32_t i = 0; i < N_c; ++i)
          {
            const auto expected = ExpectedIndex(gpu_layout, positions[d], A, G, O_c, N_c, g, i);
            const auto actual = static_cast<std::size_t>(&psi.Get(c, d, gs, g, i) - base);
            EXPECT_EQ(actual, expected) << "groupset " << gs << " cell " << c << " direction " << d
                                        << " group " << g << " node " << i;
            seen.insert(actual);
          }
    }
    EXPECT_EQ(seen.size(), psi.Size(gs));
    EXPECT_EQ(*seen.rbegin(), psi.Size(gs) - 1);
  }
}

/// Nodal reference index: the discretization's NODAL map of A unknowns of G components.
std::size_t
NodalIndex(const SpatialDiscretization& sdm,
           const Cell& cell,
           std::size_t A,
           unsigned int G,
           std::uint32_t d,
           unsigned int g,
           std::uint32_t i)
{
  UnknownManager uk_man;
  for (std::size_t n = 0; n < A; ++n)
    uk_man.AddUnknown(UnknownType::VECTOR_N, G);
  return sdm.MapDOFLocal(cell, i, uk_man, d, g);
}

std::vector<double>
Ramp(std::size_t size, double shift)
{
  std::vector<double> values(size);
  for (std::size_t n = 0; n < size; ++n)
    values[n] = shift + static_cast<double>(n);
  return values;
}

const std::vector<Layout> two_groupsets = {
  {3, {{2, 0}, {1}, {3, 5, 4}}},
  {2, {{1, 3}, {0, 2}}},
};

} // namespace

TEST(PsiLocalStorageTest, RejectsOversizedSavedAngularFlux)
{
  const auto grid = BuildBoxMesh(2.0, 8, 0.0);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  const auto num_nodes = sdm->GetNumLocalNodes();
  ASSERT_GT(num_nodes, 1U);

  // Use enough directions to reach the byte limit with an unsigned int group count.
  constexpr auto max_values = std::numeric_limits<std::size_t>::max() / sizeof(double);
  constexpr auto max_groups = std::numeric_limits<unsigned int>::max();
  const auto num_directions = max_values / max_groups / num_nodes + 1;
  const auto values_per_group = num_nodes * num_directions;
  const auto max_groups_for_layout = static_cast<unsigned int>(max_values / values_per_group);

  std::vector<Layout> layouts{{max_groups_for_layout, {}}};
  auto& directions = layouts.front().angle_sets.emplace_back(num_directions);
  std::iota(directions.begin(), directions.end(), std::uint32_t{0});

  // Configure builds the maps without allocating the angular flux.
  CpuPsiLocalStorage psi;
  ASSERT_NO_THROW(psi.Configure(*grid, *sdm, layouts));
  const auto size_at_limit = values_per_group * max_groups_for_layout;
  EXPECT_EQ(psi.Size(0), size_at_limit);

  ++layouts.front().num_groups;
  EXPECT_THROW(psi.Configure(*grid, *sdm, layouts), std::length_error);
  EXPECT_EQ(psi.Size(0), size_at_limit);
}

// Both layouts on hexahedra, where every cell has the same number of nodes, for two groupsets of
// different angle sets and group counts.
TEST(PsiLocalStorageTest, LayoutMatchesTheDocumentedFormulas)
{
  const auto grid = BuildBoxMesh(2.0, 2, 0.0);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  for (auto& [kind, psi] : MakeStorages())
  {
    SCOPED_TRACE(kind);
    psi->Configure(*grid, *sdm, two_groupsets);
    for (std::size_t gs = 0; gs < two_groupsets.size(); ++gs)
      psi->Allocate(gs);
    CheckLayout(*psi, kind == "gpu", *grid, *sdm, two_groupsets);
  }
}

// Hexahedra, tetrahedra, pyramids, and prisms: the cell offsets follow the node counts.
TEST(PsiLocalStorageTest, LayoutMatchesWithMixedCellNodeCounts)
{
  const auto mfile =
    std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "gmsh_hybrid_v41.msh";
  const auto grid = BuildMeshFromFile(mfile);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  std::set<std::size_t> node_counts;
  for (const auto& cell : grid->GetLocalCells())
    node_counts.insert(sdm->GetCellMapping(*cell).GetNumNodes());
  int local_mixed = node_counts.size() > 1 ? 1 : 0;
  int any_mixed = 0;
  mpi_comm.all_reduce(local_mixed, any_mixed, mpi::op::max<int>());
  ASSERT_EQ(any_mixed, 1) << "the mesh no longer has cells of different node counts";

  for (auto& [kind, psi] : MakeStorages())
  {
    SCOPED_TRACE(kind);
    psi->Configure(*grid, *sdm, two_groupsets);
    for (std::size_t gs = 0; gs < two_groupsets.size(); ++gs)
      psi->Allocate(gs);
    CheckLayout(*psi, kind == "gpu", *grid, *sdm, two_groupsets);
  }
}

// GetNodalVector and SetNodalVector use the discretization's nodal order, node > direction >
// group, and write through to the device copy.
TEST(PsiLocalStorageTest, NodalVectorRoundTripsInNodalOrder)
{
  const auto mfile =
    std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "gmsh_hybrid_v41.msh";
  const auto grid = BuildMeshFromFile(mfile);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  for (auto& [kind, psi] : MakeStorages())
  {
    SCOPED_TRACE(kind);
    psi->Configure(*grid, *sdm, two_groupsets);
    std::vector<std::vector<double>> nodal(two_groupsets.size());
    for (std::size_t gs = 0; gs < two_groupsets.size(); ++gs)
    {
      nodal[gs] = Ramp(psi->Size(gs), 1000.0 * static_cast<double>(gs + 1));
      psi->SetNodalVector(gs, nodal[gs]);
      EXPECT_TRUE(psi->IsAllocated(gs));
    }
    for (std::size_t gs = 0; gs < two_groupsets.size(); ++gs)
    {
      const auto A = DirectionPositions(two_groupsets[gs]).size();
      const auto G = two_groupsets[gs].num_groups;
      for (const auto& cell : grid->GetLocalCells())
        for (std::uint32_t i = 0; i < sdm->GetCellMapping(*cell).GetNumNodes(); ++i)
          for (std::uint32_t d = 0; d < A; ++d)
            for (unsigned int g = 0; g < G; ++g)
              EXPECT_EQ(psi->Get(cell->local_id, d, gs, g, i),
                        nodal[gs][NodalIndex(*sdm, *cell, A, G, d, g, i)]);
      EXPECT_EQ(psi->GetNodalVector(gs), nodal[gs]);
    }

    // The device copy holds the values: overwrite the host copy, then copy the device back.
    if (HasSeparateHostCopy(kind) and psi->Size(0) > 0)
    {
      for (const auto& cell : grid->GetLocalCells())
        psi->Get(cell->local_id, 0, 0, 0, 0) = -1.0;
      psi->CopyToHost(0);
      EXPECT_EQ(psi->GetNodalVector(0), nodal[0]);
    }

    // A vector of the wrong size is rejected and leaves the values.
    if (psi->Size(0) > 0)
    {
      EXPECT_THROW(psi->SetNodalVector(0, std::vector<double>(psi->Size(0) + 1, 0.0)),
                   std::invalid_argument);
      EXPECT_EQ(psi->GetNodalVector(0), nodal[0]);
    }

    // An empty vector releases a groupset that holds values.
    if (psi->Size(1) > 0)
    {
      psi->SetNodalVector(1, {});
      EXPECT_FALSE(psi->IsAllocated(1));
    }
  }
}

// Zero, Release, and CopyFrom between storages of the same and of different layouts.
TEST(PsiLocalStorageTest, BulkOperations)
{
  const auto grid = BuildBoxMesh(2.0, 2, 0.0);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  auto storages = MakeStorages();
  std::vector<std::string> kinds;
  for (auto& [kind, psi] : storages)
  {
    psi->Configure(*grid, *sdm, two_groupsets);
    kinds.push_back(kind);
  }
  const auto values = Ramp(storages.front().second->Size(1), 0.5);

  for (auto& [source_kind, source] : storages)
    for (const auto& destination_kind : kinds)
    {
      SCOPED_TRACE(source_kind);
      SCOPED_TRACE("to " + destination_kind);
      auto destination = MakePsiLocalStorage(destination_kind == "gpu");
      destination->Configure(*grid, *sdm, two_groupsets);
      source->SetNodalVector(1, values);
      destination->CopyFrom(*source, 1);
      EXPECT_TRUE(destination->IsAllocated(1));
      EXPECT_FALSE(destination->IsAllocated(0));
      EXPECT_EQ(destination->GetNodalVector(1), values);
      if (HasSeparateHostCopy(destination_kind))
      {
        // CopyFrom writes through to the device copy.
        destination->Get(0, 0, 1, 0, 0) = -1.0;
        destination->CopyToHost(1);
        EXPECT_EQ(destination->GetNodalVector(1), values);
      }

      // Copying an unallocated groupset releases the destination's.
      destination->Allocate(0);
      destination->CopyFrom(*source, 0);
      EXPECT_FALSE(destination->IsAllocated(0));

      destination->Zero(1);
      EXPECT_EQ(destination->GetNodalVector(1), std::vector<double>(values.size(), 0.0));
      if (HasSeparateHostCopy(destination_kind))
      {
        // Zero clears the device copy too.
        destination->Get(0, 0, 1, 0, 0) = -1.0;
        destination->CopyToHost(1);
        EXPECT_EQ(destination->GetNodalVector(1), std::vector<double>(values.size(), 0.0));
      }

      destination->Release(1);
      EXPECT_FALSE(destination->IsAllocated(1));
      EXPECT_TRUE(destination->GetNodalVector(1).empty());
    }
}

// A host write through Get reaches the device copy through CopyToDeviceIfHostChanged.
TEST(PsiLocalStorageTest, CopyToDeviceIfHostChangedUploadsHostWrites)
{
  const auto grid = BuildBoxMesh(2.0, 2, 0.0);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  for (auto& [kind, psi] : MakeStorages())
  {
    SCOPED_TRACE(kind);
    psi->Configure(*grid, *sdm, two_groupsets);
    if (psi->Size(1) == 0)
      continue;
    const auto values = Ramp(psi->Size(1), 0.5);
    psi->SetNodalVector(1, values);

    psi->Get(0, 0, 1, 0, 0) = -7.0;
    psi->CopyToDeviceIfHostChanged(1);
    auto expected = psi->GetNodalVector(1);
    if (HasSeparateHostCopy(kind))
    {
      // The device copy holds the edit: overwrite the host copy, then copy the device back.
      psi->Get(0, 0, 1, 0, 0) = -1.0;
      psi->CopyToHost(1);
    }
    EXPECT_EQ(psi->GetNodalVector(1), expected);
    EXPECT_EQ(psi->Get(0, 0, 1, 0, 0), -7.0);
  }
}

// The BDF2 starting state is (1 + w) psi^n - w psi^{n-1}, and the history then holds psi^n, for
// every pair of storage kinds. The weight and the values are exact in binary.
TEST(PsiLocalStorageTest, BDF2StartingStateKeepsFormerValuesInHistory)
{
  const auto grid = BuildBoxMesh(2.0, 2, 0.0);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  for (const double weight : {0.0, 0.5})
    for (auto& [kind, current] : MakeStorages())
      for (auto& [history_kind, history] : MakeStorages())
      {
        SCOPED_TRACE(testing::Message() << kind << ", history " << history_kind);
        current->Configure(*grid, *sdm, two_groupsets);
        history->Configure(*grid, *sdm, two_groupsets);
        const auto values = Ramp(current->Size(1), 0.5);
        const auto former = Ramp(history->Size(1), -1.0);
        current->SetNodalVector(1, values);
        history->SetNodalVector(1, former);

        current->FormBDF2StartingState(*history, 1, weight);

        auto expected = values;
        for (std::size_t i = 0; i < expected.size(); ++i)
          expected[i] = (1.0 + weight) * values[i] - weight * former[i];
        EXPECT_EQ(current->GetNodalVector(1), expected);
        EXPECT_EQ(history->GetNodalVector(1), values);
        // The device copies hold the same values.
        current->CopyToHost(1);
        history->CopyToHost(1);
        EXPECT_EQ(current->GetNodalVector(1), expected);
        EXPECT_EQ(history->GetNodalVector(1), values);
      }
}

#ifdef __OPENSN_WITH_GPU__
// The BDF2 starting state needs a separate, allocated history with the same layout. Two groups in
// the current store and one in history would make the kernel write past the history values.
TEST(PsiLocalStorageTest, BDF2StartingStateRejectsMismatchedHistory)
{
  if (not HasUsableGPU())
    GTEST_SKIP() << "Requires a GPU";
  const auto grid = BuildBoxMesh(2.0, 2, 0.0);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  const std::vector<Layout> one_group = {{3, {{2, 0}, {1}, {3, 5, 4}}}, {1, {{1, 3}, {0, 2}}}};
  auto current = MakePsiLocalStorage(true);
  auto history = MakePsiLocalStorage(true);
  current->Configure(*grid, *sdm, two_groupsets);
  history->Configure(*grid, *sdm, one_group);
  current->Allocate(1);
  if (current->Size(1) == 0)
    GTEST_SKIP() << "This rank owns no angular flux";
  const auto values = Ramp(current->Size(1), 0.5);
  current->SetNodalVector(1, values);
  current->CopyToDevice(1);

  // History not allocated.
  EXPECT_THROW(current->FormBDF2StartingState(*history, 1, 0.5), std::invalid_argument);
  // History with fewer groups.
  history->Allocate(1);
  const auto history_values = Ramp(history->Size(1), -1.0);
  history->SetNodalVector(1, history_values);
  history->CopyToDevice(1);
  EXPECT_THROW(current->FormBDF2StartingState(*history, 1, 0.5), std::invalid_argument);
  EXPECT_THROW(current->FormBDF2StartingState(*history, 1, 0.0), std::invalid_argument);
  // The same store as its own history.
  EXPECT_THROW(current->FormBDF2StartingState(*current, 1, 0.5), std::invalid_argument);

  // A rejected call changes neither store: copy the device values back to compare them.
  current->CopyToHost(1);
  history->CopyToHost(1);
  EXPECT_EQ(current->GetNodalVector(1), values);
  EXPECT_EQ(history->GetNodalVector(1), history_values);
}
#endif

// A new angle-set partition of the same directions keeps each value by cell, node, direction,
// and group; a new group count releases the groupset.
TEST(PsiLocalStorageTest, ConfigureKeepsValuesAcrossAngleSetChanges)
{
  const auto grid = BuildBoxMesh(2.0, 2, 0.0);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  for (auto& [kind, psi] : MakeStorages())
  {
    SCOPED_TRACE(kind);
    psi->Configure(*grid, *sdm, two_groupsets);
    const auto values0 = Ramp(psi->Size(0), 3.0);
    const auto values1 = Ramp(psi->Size(1), 7.0);
    psi->SetNodalVector(0, values0);
    psi->SetNodalVector(1, values1);

    const std::vector<Layout> reordered = {
      {3, {{5}, {4, 3, 2, 1, 0}}},
      {4, {{0, 1, 2, 3}}},
    };
    psi->Configure(*grid, *sdm, reordered);
    EXPECT_TRUE(psi->IsAllocated(0));
    EXPECT_EQ(psi->GetNodalVector(0), values0);
    CheckLayout(*psi, kind == "gpu", *grid, *sdm, {reordered[0]});
    EXPECT_FALSE(psi->IsAllocated(1));
  }
}

// Invalid layouts are rejected.
TEST(PsiLocalStorageTest, RejectsInvalidLayouts)
{
  const auto grid = BuildBoxMesh(2.0, 2, 0.0);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  auto psi = MakePsiLocalStorage(false);
  EXPECT_THROW(psi->Configure(*grid, *sdm, std::vector<Layout>{{2, {{0, 1}, {1}}}}),
               std::logic_error);
  EXPECT_THROW(psi->Configure(*grid, *sdm, std::vector<Layout>{{2, {{0, 3}}}}), std::logic_error);
}

// A rank without cells holds no values, but its groupsets are allocated like every other rank's.
TEST(PsiLocalStorageTest, EmptyPartition)
{
  // The mesh generators refuse empty partitions, so this rank's mesh is built without cells.
  const auto grid = Mesh::New();
  grid->SetDimension(3);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  ASSERT_EQ(grid->GetLocalCellCount(), 0U);
  for (auto& [kind, psi] : MakeStorages())
  {
    SCOPED_TRACE(kind);
    psi->Configure(*grid, *sdm, two_groupsets);
    psi->Allocate(0);
    EXPECT_TRUE(psi->IsAllocated(0));
    EXPECT_EQ(psi->GetNumLocalNodes(), sdm->GetNumLocalNodes());
    EXPECT_EQ(psi->Size(0), 0U);
    EXPECT_TRUE(psi->GetNodalVector(0).empty());
    // The empty vector is this rank's whole groupset: it stays allocated.
    psi->SetNodalVector(0, {});
    EXPECT_TRUE(psi->IsAllocated(0));
    psi->Zero(0);
    psi->CopyToHost(0);
    psi->CopyToDevice(0);
    auto other = MakePsiLocalStorage(false);
    other->Configure(*grid, *sdm, two_groupsets);
    other->CopyFrom(*psi, 0);
    EXPECT_TRUE(other->IsAllocated(0));
    EXPECT_FALSE(other->IsAllocated(1));
  }
}
