// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_slot_planner.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <span>
#include <random>
#include <stdexcept>
#include <vector>

using namespace opensn::detail;

namespace
{
void
CheckChains(unsigned int tasks,
            std::span<const CBCOrdinaryFace> faces,
            const CBCOrdinaryFacePlan& plan)
{
  ASSERT_EQ(plan.slots.size(), faces.size());
  ASSERT_EQ(plan.predecessors.size(), faces.size());
  ASSERT_FALSE(plan.slot_node_offsets.empty());
  EXPECT_EQ(plan.slot_node_offsets.front(), 0U);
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
      ASSERT_LT(before, i);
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
      for (unsigned int u = 0; u < tasks; ++u)
        if (inputs & (1U << u))
          faces.push_back({CBC_NO_FACE, u, width});
      unsigned int edge = 0;
      for (unsigned int u = 0; u < tasks; ++u)
        for (unsigned int v = u + 1; v < tasks; ++v)
          if (dag & (1U << edge++))
            faces.push_back({u, v, width});

      const auto plan = BuildCBCIncomingLocalFaceSlotPlan(tasks, faces);
      CheckChains(tasks, faces, plan);
      EXPECT_EQ(plan.slot_node_offsets.size() - 1, MaximumLiveFaces(tasks, faces));
    }
}

TEST(CBCOrdinaryFacePlan, SeededMixedWidthDAGs)
{
  // A fixed seed reproduces the same graphs on all ranks.
  std::mt19937 random; // NOLINT(bugprone-random-generator-seed)
  for (unsigned int tasks = 4; tasks <= 8; ++tasks)
    for (unsigned int trial = 0; trial < 64; ++trial)
    {
      SCOPED_TRACE(::testing::Message() << tasks << "/" << trial);
      std::vector<CBCOrdinaryFace> faces;
      const auto width = [&] { return static_cast<std::uint16_t>(1 + random() % 8); };
      for (unsigned int u = 0; u < tasks; ++u)
        if (random() % 2)
          faces.push_back({CBC_NO_FACE, u, width()});
      for (unsigned int u = 0; u < tasks; ++u)
        for (unsigned int v = u + 1; v < tasks; ++v)
          if (random() % 3 == 0)
            faces.push_back({u, v, width()});

      const auto plan = BuildCBCIncomingLocalFaceSlotPlan(tasks, faces);
      CheckChains(tasks, faces, plan);
      EXPECT_EQ(plan.slot_node_offsets.size() - 1, MaximumLiveFaces(tasks, faces));
    }
}

TEST(CBCOrdinaryFacePlan, MixedWidthsUseTheMinimumSlotCount)
{
  const std::vector<CBCOrdinaryFace> faces{
    {CBC_NO_FACE, 0, 3}, {CBC_NO_FACE, 0, 9}, {CBC_NO_FACE, 1, 4}, {0, 1, 7}, {0, 1, 2}, {1, 2, 5}};
  const auto plan = BuildCBCIncomingLocalFaceSlotPlan(3, faces);
  CheckChains(3, faces, plan);
  EXPECT_EQ(plan.slot_node_offsets.size() - 1, MaximumLiveFaces(3, faces));
}

TEST(CBCOrdinaryFacePlan, TransfersSlotsAcrossASharedCorridor)
{
  constexpr std::uint32_t leaves = 256;
  constexpr std::uint32_t spine = 3 * leaves;
  constexpr std::uint32_t last_spine = leaves + spine - 1;
  std::vector<CBCOrdinaryFace> faces;
  for (std::uint32_t task = leaves; task < last_spine; ++task)
    faces.push_back({task, task + 1, 1});
  for (std::uint32_t leaf = 0; leaf < leaves; ++leaf)
  {
    faces.push_back({leaf, leaves + leaf, 1});
    faces.push_back({spine + leaf, leaves + spine + leaf, 1});
  }

  std::ranges::stable_sort(faces, {}, &CBCOrdinaryFace::producer);

  // All incoming leaves can be live at once. Spine faces can reuse released slots.
  const auto plan = BuildCBCIncomingLocalFaceSlotPlan(spine + 2 * leaves, faces);
  EXPECT_EQ(plan.slot_node_offsets.size(), leaves + 1);
  EXPECT_EQ(plan.slot_node_offsets.back(), leaves);
}

TEST(CBCOrdinaryFacePlan, EmptyInput)
{
  const auto plan = BuildCBCIncomingLocalFaceSlotPlan(0, {});
  CheckChains(0, {}, plan);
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
  // Parallel faces share one dependency arc, even when six times the face count overflows.
  EXPECT_NO_THROW(CheckCBCFlowNetworkSize(4, 3));
  constexpr auto max = std::numeric_limits<std::uint32_t>::max();
  EXPECT_NO_THROW(CheckCBCFlowNetworkSize(max - 1, max / 2));
  EXPECT_THROW(CheckCBCFlowNetworkSize(max, 0), std::length_error);
  EXPECT_THROW(CheckCBCFlowNetworkSize(4, max / 2 + 1), std::length_error);
}
