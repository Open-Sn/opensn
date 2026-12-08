// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_slot_planner.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <random>
#include <span>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>

using namespace opensn::detail;

namespace
{
void
CheckChains(unsigned int tasks,
            std::span<const CBCOrdinaryFace> faces,
            const CBCOrdinaryFacePlan& plan,
            std::uint64_t capacity_bound)
{
  ASSERT_EQ(plan.slots.size(), faces.size());
  ASSERT_EQ(plan.predecessors.size(), faces.size());
  ASSERT_FALSE(plan.slot_node_offsets.empty());
  EXPECT_EQ(plan.slot_node_offsets.front(), 0U);
  EXPECT_LE(plan.slot_node_offsets.back(), capacity_bound);
  const auto slots = plan.slot_node_offsets.size() - 1;

  std::vector<std::vector<bool>> reach(tasks, std::vector<bool>(tasks, false));
  for (unsigned int task = 0; task < tasks; ++task)
    reach[task][task] = true;
  for (const auto& face : faces)
    if (face.producer != CBC_NO_FACE)
      reach[face.producer][face.reader] = true;
  for (unsigned int k = 0; k < tasks; ++k)
    for (unsigned int i = 0; i < tasks; ++i)
      for (unsigned int j = 0; j < tasks; ++j)
        reach[i][j] = reach[i][j] or (reach[i][k] and reach[k][j]);

  std::vector<unsigned int> heads(slots), widths(slots);
  std::vector<bool> linked(faces.size());
  for (std::size_t i = 0; i < faces.size(); ++i)
  {
    const auto slot = plan.slots[i];
    ASSERT_LT(slot, slots);
    widths[slot] = std::max<unsigned int>(widths[slot], faces[i].nodes);
    const auto before = plan.predecessors[i];
    if (before == CBC_NO_FACE)
      ++heads[slot];
    else
    {
      ASSERT_LT(before, faces.size());
      ASSERT_NE(faces[i].producer, CBC_NO_FACE);
      EXPECT_EQ(plan.slots[before], slot);
      EXPECT_FALSE(linked[before]);
      linked[before] = true;
      EXPECT_TRUE(reach[faces[before].reader][faces[i].producer]);
    }
  }
  for (std::size_t slot = 0; slot < slots; ++slot)
  {
    EXPECT_EQ(heads[slot], 1U);
    EXPECT_GT(widths[slot], 0U);
    EXPECT_EQ(plan.slot_node_offsets[slot] + widths[slot], plan.slot_node_offsets[slot + 1]);
  }
}

// Find the maximum count of live faces over all valid sets of completed tasks.
std::size_t
MaximumLiveFaces(unsigned int tasks, std::span<const CBCOrdinaryFace> faces)
{
  std::size_t maximum = 0;
  for (unsigned int mask = 0; mask < (1U << tasks); ++mask)
  {
    const auto complete = [mask](std::uint32_t task)
    { return task == CBC_NO_FACE or (mask & (1U << task)) != 0; };
    std::size_t live = 0;
    bool legal = true;
    for (const auto& face : faces)
    {
      const bool written = complete(face.producer), read = complete(face.reader);
      legal = legal and (written or not read);
      live += written and not read;
    }
    if (legal)
      maximum = std::max(maximum, live);
  }
  return maximum;
}
} // namespace

TEST(CBCOrdinaryFacePlan, ExhaustiveUniformGraphs)
{
  constexpr unsigned int tasks = 3;
  constexpr std::uint16_t width = 2;
  constexpr unsigned int edges = tasks * (tasks - 1) / 2;
  for (unsigned int dag = 0; dag < (1U << edges); ++dag)
    for (unsigned int inputs = 0; inputs < (1U << tasks); ++inputs)
    {
      SCOPED_TRACE(::testing::Message() << dag << "/" << inputs);
      std::vector<CBCOrdinaryFace> faces;
      unsigned int edge = 0;
      for (unsigned int u = 0; u < tasks; ++u)
        for (unsigned int v = u + 1; v < tasks; ++v)
          if (dag & (1U << edge++))
            faces.push_back({u, v, width});
      const auto local = MaximumLiveFaces(tasks, faces);
      const auto local_faces = faces.size();
      for (unsigned int u = 0; u < tasks; ++u)
        if (inputs & (1U << u))
          faces.push_back({CBC_NO_FACE, u, width});

      const auto plan = BuildCBCIncomingLocalFaceSlotPlan(tasks, faces);
      CheckChains(tasks, faces, plan, width * (local + faces.size() - local_faces));
      EXPECT_EQ(plan.slot_node_offsets.size() - 1, MaximumLiveFaces(tasks, faces));
    }
}

TEST(CBCOrdinaryFacePlan, MixedWidthsUseTheMinimumSlotCount)
{
  const std::vector<CBCOrdinaryFace> faces{
    {0, 1, 7}, {0, 1, 2}, {1, 2, 5}, {CBC_NO_FACE, 0, 3}, {CBC_NO_FACE, 0, 9}, {CBC_NO_FACE, 1, 4}};
  const auto plan = BuildCBCIncomingLocalFaceSlotPlan(3, faces);
  CheckChains(3, faces, plan, 21);
  EXPECT_EQ(plan.slot_node_offsets.size() - 1, MaximumLiveFaces(3, faces));
}

TEST(CBCOrdinaryFacePlan, OutputCanShareInputStorage)
{
  const std::vector<std::uint32_t> offsets{0, 3, 5, 6, 7, 7}, ranks{1, 2, 2, 3, 4, 4, 4};
  std::vector<std::uint32_t> slots;
  const auto num_slots = BuildMinimumLocalFaceSlotPlan(offsets, ranks, slots);
  auto shared_ranks = ranks;
  EXPECT_EQ(BuildMinimumLocalFaceSlotPlan(offsets, shared_ranks, shared_ranks), num_slots);
  EXPECT_EQ(shared_ranks, slots);
  auto shared_offsets = offsets;
  EXPECT_EQ(BuildMinimumLocalFaceSlotPlan(shared_offsets, ranks, shared_offsets), num_slots);
  EXPECT_EQ(shared_offsets, slots);
}

TEST(CBCOrdinaryFacePlan, EmptyInput)
{
  const auto plan = BuildCBCIncomingLocalFaceSlotPlan(0, {});
  CheckChains(0, {}, plan, 0);
  EXPECT_EQ(plan.slot_node_offsets, (std::vector<std::uint64_t>{0}));
}

TEST(CBCOrdinaryFacePlan, RejectsNetworkOutsideIndexRange)
{
  const auto tasks = std::numeric_limits<std::uint32_t>::max();
  const std::vector<CBCOrdinaryFace> local{{0, 1, 2}};
  const std::vector<CBCOrdinaryFace> joint{{CBC_NO_FACE, 0, 2}, {0, 1, 2}};
  EXPECT_THROW(BuildCBCIncomingLocalFaceSlotPlan(tasks, local), std::length_error);
  EXPECT_THROW(BuildCBCIncomingLocalFaceSlotPlan(tasks, joint), std::length_error);
}

TEST(CBCOrdinaryFacePlan, NetworkSizeCountsArcsNotFaces)
{
  // Two tasks with 715,827,883 parallel faces have one source arc, one sink arc and one
  // dependency arc. The six residual arcs fit their 32-bit indices, although six times the
  // face count does not.
  EXPECT_NO_THROW(CheckCBCFlowNetworkSize(4, 3));
  constexpr auto max = std::numeric_limits<std::uint32_t>::max();
  EXPECT_NO_THROW(CheckCBCFlowNetworkSize(max - 1, max / 2));
  EXPECT_THROW(CheckCBCFlowNetworkSize(max, 0), std::length_error);
  EXPECT_THROW(CheckCBCFlowNetworkSize(4, max / 2 + 1), std::length_error);
}

TEST(CBCOrdinaryFacePlan, ConcurrentCallsGiveTheSamePlans)
{
  // Each call owns its scratch storage, so the thread count cannot change a plan.
  std::mt19937 generator(20261207); // NOLINT(bugprone-random-generator-seed)
  std::uniform_int_distribution<unsigned int> task_count(2, 40), width(1, 4);
  std::bernoulli_distribution edge(0.2), receive(0.3);
  std::vector<std::pair<unsigned int, std::vector<CBCOrdinaryFace>>> graphs(32);
  for (auto& [tasks, faces] : graphs)
  {
    tasks = task_count(generator);
    for (unsigned int u = 0; u < tasks; ++u)
    {
      if (receive(generator))
        faces.push_back({CBC_NO_FACE, u, static_cast<std::uint16_t>(width(generator))});
      for (unsigned int v = u + 1; v < tasks; ++v)
        if (edge(generator))
          faces.push_back({u, v, static_cast<std::uint16_t>(width(generator))});
    }
  }
  std::vector<CBCOrdinaryFacePlan> serial;
  serial.reserve(graphs.size());
  for (const auto& [tasks, faces] : graphs)
    serial.push_back(BuildCBCIncomingLocalFaceSlotPlan(tasks, faces));

  constexpr std::size_t num_threads = 4;
  std::vector<std::vector<CBCOrdinaryFacePlan>> parallel(num_threads);
  {
    std::vector<std::jthread> workers;
    workers.reserve(num_threads);
    for (std::size_t t = 0; t < num_threads; ++t)
      workers.emplace_back(
        [&, t]
        {
          for (std::size_t g = t; g < graphs.size() * num_threads; g += num_threads)
          {
            const auto& [tasks, faces] = graphs[g % graphs.size()];
            parallel[t].push_back(BuildCBCIncomingLocalFaceSlotPlan(tasks, faces));
          }
        });
  }
  for (std::size_t t = 0; t < num_threads; ++t)
    for (std::size_t i = 0; i < parallel[t].size(); ++i)
    {
      const auto& expected = serial[(t + i * num_threads) % graphs.size()];
      EXPECT_EQ(parallel[t][i].slots, expected.slots);
      EXPECT_EQ(parallel[t][i].predecessors, expected.predecessors);
      EXPECT_EQ(parallel[t][i].slot_node_offsets, expected.slot_node_offsets);
    }
}
