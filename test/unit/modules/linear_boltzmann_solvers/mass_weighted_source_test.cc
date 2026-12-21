// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/mass_weighted_source.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_view.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/flux_moment_layout.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <tuple>
#include <vector>

using namespace opensn;

namespace
{

struct Fixture
{
  static constexpr unsigned int num_moments = 3;
  static constexpr unsigned int num_problem_groups = 5;
  static constexpr std::size_t num_nodes = 2 + 3 + 4;
  FluxMomentLayout layout;
  MultiGroupXS xs;
  std::vector<bool> face_flags;
  std::vector<int> face_locality;
  std::vector<const Cell*> neighbors;
  std::vector<UnitCellMatrices> matrices;
  std::vector<CellLBSView> views;
  std::vector<double> source;

  explicit Fixture(const std::vector<FluxMomentLayout::GroupRange>& groupsets,
                   std::size_t repetitions = 1)
    : layout(repetitions * num_nodes, num_moments, num_problem_groups, groupsets)
  {
    std::uint64_t first_node = 0;
    for (std::size_t pass = 0; pass < repetitions; ++pass)
      for (const int n : {2, 3, 4})
      {
        UnitCellMatrices cell_matrices;
        cell_matrices.intV_shapeI_shapeJ = DenseMatrix<double>(n, n);
        for (int i = 0; i < n; ++i)
          for (int j = 0; j < n; ++j)
            cell_matrices.intV_shapeI_shapeJ(i, j) = 1.0 / (3.0 + i + 2.0 * j + n);
        matrices.push_back(cell_matrices);
        views.emplace_back(layout, first_node, n, xs, 1.0, face_flags, face_locality, neighbors);
        first_node += n;
      }
    source.resize(layout.GetStorageSize());
    for (std::size_t k = 0; k < source.size(); ++k)
      source[k] =
        0.25 + 0.5 * static_cast<double>((7 * k) % 11) - 0.125 * static_cast<double>(k % 3);
  }

  Fixture(const Fixture&) = delete;
  Fixture& operator=(const Fixture&) = delete;

  std::span<const double> SourceBlock(unsigned int first_group) const
  {
    const auto block = layout.GetGroupBlock(first_group);
    return std::span<const double>(source).subspan(layout.GetBlockOffset(block),
                                                   layout.GetBlockSize(block));
  }
};

const std::vector<FluxMomentLayout::GroupRange> two_groupsets{{0, 2}, {2, 3}};
const std::vector<FluxMomentLayout::GroupRange> one_groupset{{0, 5}};

} // namespace

TEST(MassWeightedSource, MatchesTheDirectSumForEachGroupset)
{
  for (const auto& [groupsets, first_group, num_groups] : std::vector<
         std::tuple<std::vector<FluxMomentLayout::GroupRange>, unsigned int, std::size_t>>{
         {two_groupsets, 0, 2}, {two_groupsets, 2, 3}, {one_groupset, 0, 5}})
  {
    const Fixture fixture(groupsets);
    std::vector<double> weighted(Fixture::num_nodes * Fixture::num_moments * num_groups, -1.0);
    const auto compute = [&](std::span<double> output)
    {
      ComputeMassWeightedSource(fixture.matrices,
                                fixture.views,
                                fixture.SourceBlock(first_group),
                                Fixture::num_moments,
                                first_group,
                                num_groups,
                                output,
                                1);
    };
    EXPECT_THROW(compute(std::span(weighted).first(weighted.size() - 1)), std::logic_error);
    compute(weighted);
    std::size_t first_node = 0;
    for (std::size_t c = 0; c < fixture.views.size(); ++c)
    {
      const auto& view = fixture.views[c];
      const auto& mass = fixture.matrices[c].intV_shapeI_shapeJ;
      const auto n = static_cast<std::size_t>(view.GetNumNodes());
      for (std::size_t i = 0; i < n; ++i)
        for (unsigned int m = 0; m < Fixture::num_moments; ++m)
          for (std::size_t g = 0; g < num_groups; ++g)
          {
            // The reference reads the whole vector at MapDOF, not the block at MapBlockDOF.
            double expected = 0.0;
            double sum_abs_products = 0.0;
            for (std::size_t j = 0; j < n; ++j)
            {
              const double product =
                mass(i, j) * fixture.source[view.MapDOF(j, m, first_group + g)];
              expected += product;
              sum_abs_products += std::abs(product);
            }
            const auto k = ((first_node + i) * Fixture::num_moments + m) * num_groups + g;
            // Allow the rounding error of both dot products, including contraction in either one.
            const double tolerance = 4.0 * static_cast<double>(n) *
                                     std::numeric_limits<double>::epsilon() * sum_abs_products;
            EXPECT_NEAR(weighted[k], expected, tolerance);
          }
      first_node += n;
    }
  }
}

TEST(MassWeightedSource, ThreadCountDoesNotChangeTheResult)
{
  // Only the larger case exceeds the parallel cutoff.
  for (const std::size_t repetitions : {1U, 4096U})
  {
    const Fixture fixture(two_groupsets, repetitions);
    const std::size_t size = repetitions * Fixture::num_nodes * Fixture::num_moments * 3;
    std::vector<double> reference(size);
    ComputeMassWeightedSource(fixture.matrices,
                              fixture.views,
                              fixture.SourceBlock(2),
                              Fixture::num_moments,
                              2,
                              3,
                              reference,
                              1);
    for (const std::size_t num_threads : {0U, 2U, 3U, 4U})
    {
      std::vector<double> weighted(size, -1.0);
      ComputeMassWeightedSource(fixture.matrices,
                                fixture.views,
                                fixture.SourceBlock(2),
                                Fixture::num_moments,
                                2,
                                3,
                                weighted,
                                num_threads);
      EXPECT_EQ(weighted, reference) << num_threads << " threads";
    }
  }
}

TEST(MassWeightedSource, StorageHasOneHolderAtATime)
{
  MassWeightedSourceStorage storage(1);
  const int first = 0;
  const int second = 0;
  EXPECT_EQ(storage.Acquire(&first, 10).size(), 10U);
  EXPECT_EQ(storage.Acquire(&first, 4).size(), 4U);
  EXPECT_THROW(storage.Acquire(&second, 4), std::logic_error);
  storage.Release(&second);
  EXPECT_THROW(storage.Acquire(&second, 4), std::logic_error);
  EXPECT_EQ(storage.FreeUnused(), 0U);
  storage.Release(&first);
  EXPECT_GE(storage.FreeUnused(), 10U);
  EXPECT_EQ(storage.FreeUnused(), 0U);
  EXPECT_EQ(storage.Acquire(&second, 20).size(), 20U);
  storage.Release(&second);
  EXPECT_THROW(storage.Acquire(nullptr, 1), std::logic_error);
}

TEST(MassWeightedSource, StorageFreesItsMemoryBetweenSweeps)
{
  MassWeightedSourceStorage storage(1);
  const int holder = 0;
  storage.Free();
  EXPECT_EQ(storage.Acquire(&holder, 10).size(), 10U);
  EXPECT_THROW(storage.Free(), std::logic_error);
  storage.Release(&holder);
  EXPECT_EQ(storage.GetSize(), 10U);
  storage.Free();
  EXPECT_EQ(storage.GetSize(), 0U);
  EXPECT_EQ(storage.Acquire(&holder, 4).size(), 4U);
  storage.Release(&holder);
}

TEST(MassWeightedSource, StorageWorkersGiveTheSameResultUntilFreed)
{
  const Fixture fixture(two_groupsets, 4096);
  const std::size_t size = fixture.layout.GetNumLocalNodes() * Fixture::num_moments * 3;
  std::vector<double> reference(size);
  ComputeMassWeightedSource(fixture.matrices,
                            fixture.views,
                            fixture.SourceBlock(2),
                            Fixture::num_moments,
                            2,
                            3,
                            reference,
                            1);
  MassWeightedSourceStorage storage(4);
  const int holder = 0;
  for (int sweep = 0; sweep < 3; ++sweep)
  {
    const auto values = storage.Acquire(&holder, size);
    ComputeMassWeightedSource(fixture.matrices,
                              fixture.views,
                              fixture.SourceBlock(2),
                              Fixture::num_moments,
                              2,
                              3,
                              values,
                              storage.GetNumThreads(),
                              &storage.GetWorkers());
    EXPECT_TRUE(std::equal(values.begin(), values.end(), reference.begin())) << "sweep " << sweep;
    storage.Release(&holder);
  }
  EXPECT_GE(storage.GetWorkers().GetSize(), 1U);
  EXPECT_GE(storage.FreeUnused(), size);
  EXPECT_EQ(storage.GetWorkers().GetSize(), 0U);
}
