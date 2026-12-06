// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/multi_group_xs/xs_view.h"
#include <gtest/gtest.h>
#include <memory>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

template <typename V>
concept HasData = requires(V&& v) { std::forward<V>(v).data(); };
template <typename V>
concept HasBegin = requires(V&& v) { std::forward<V>(v).begin(); };
template <typename V>
concept HasEnd = requires(V&& v) { std::forward<V>(v).end(); };

// Element access on an rvalue view returns by value, and the members that expose the storage are
// not available on an rvalue view.
static_assert(std::is_same_v<decltype(std::declval<XSSpan<double>>()[0]), double>);
static_assert(std::is_same_v<decltype(std::declval<XSSpan<double>&>()[0]), const double&>);
static_assert(std::is_same_v<decltype(std::declval<const XSSpan<double>&>().at(0)), const double&>);
static_assert(std::is_same_v<decltype(std::declval<XSSpan<double>>().front()), double>);
static_assert(not HasData<XSSpan<double>>);
static_assert(not HasBegin<XSSpan<double>>);
static_assert(not HasEnd<XSSpan<double>>);
static_assert(not HasBegin<const XSSpan<double>>);
static_assert(HasBegin<XSSpan<double>&>);
static_assert(HasData<const XSSpan<double>&>);
static_assert(not std::is_convertible_v<XSSpan<double>, std::span<const double>>);
static_assert(not std::is_convertible_v<const XSSpan<double>, std::span<const double>>);
static_assert(std::is_convertible_v<const XSSpan<double>&, std::span<const double>>);
static_assert(std::is_convertible_v<XSSpan<double>&, std::span<const double>>);
static_assert(not std::is_constructible_v<XSSpan<double>, std::vector<double>>);
static_assert(std::is_constructible_v<XSSpan<double>, std::vector<double>&>);

// The transfer matrix of the tests, in insertion order per row:
//   row 0: (0, 1) = 2.0, (0, 0) = 1.0
//   row 1: (1, 2) = 3.0
//   row 2: (none)
SparsityPattern
MakePattern()
{
  return {3, 3, {{1, 0}, {2}, {}}};
}

} // namespace

TEST(XSSpanTest, NonOwningViewReadsTheVector)
{
  const std::vector<double> values = {1.0, 2.0, 3.0};
  const XSSpan<double> view(values);
  EXPECT_FALSE(view.IsOwning());
  EXPECT_EQ(view.size(), 3U);
  EXPECT_FALSE(view.empty());
  EXPECT_EQ(view.data(), values.data());
  EXPECT_EQ(view[1], 2.0);
  EXPECT_EQ(view.front(), 1.0);
  EXPECT_EQ(view.back(), 3.0);
  EXPECT_EQ(view, values);
  EXPECT_EQ(values, view);
  EXPECT_THROW(static_cast<void>(view.at(3)), std::out_of_range);
}

TEST(XSSpanTest, EmptyView)
{
  const XSSpan<double> view;
  EXPECT_TRUE(view.empty());
  EXPECT_EQ(view.size(), 0U);
  EXPECT_EQ(view.begin(), view.end());
  EXPECT_EQ(view, std::vector<double>{});
  EXPECT_THROW(static_cast<void>(view.front()), std::out_of_range);
}

TEST(XSSpanTest, OwningViewKeepsItsValuesAlive)
{
  XSSpan<double> copy;
  {
    const auto view = XSSpan<double>::Owning({4.0, 5.0});
    EXPECT_TRUE(view.IsOwning());
    copy = view;
  }
  ASSERT_EQ(copy.size(), 2U);
  EXPECT_EQ(copy[0], 4.0);
  EXPECT_EQ(copy[1], 5.0);
  EXPECT_EQ(copy.GetOwner().use_count(), 1);
}

TEST(XSSpanTest, IndexingATemporaryOwningViewReturnsAValue)
{
  const auto make = [] { return XSSpan<double>::Owning({7.0, 8.0}); };
  const double value = make()[1];
  EXPECT_EQ(value, 8.0);
  EXPECT_EQ(make().at(0), 7.0);

  // A range-for over a temporary binds it for the whole loop.
  double sum = 0.0;
  for (const double x : make())
    sum += x;
  EXPECT_EQ(sum, 15.0);
}

TEST(XSSpanTest, SubspanSharesTheOwner)
{
  XSSpan<double> tail;
  {
    const auto view = XSSpan<double>::Owning({1.0, 2.0, 3.0, 4.0});
    tail = view.subspan(2, 2);
    EXPECT_THROW(static_cast<void>(view.subspan(3, 2)), std::out_of_range);
  }
  EXPECT_EQ(tail, (std::vector<double>{3.0, 4.0}));
  EXPECT_EQ(tail.ToVector(), (std::vector<double>{3.0, 4.0}));
}

TEST(XSSpanTest, ConvertsToSpanFromALvalue)
{
  const std::vector<double> values = {1.0, 2.0};
  const XSSpan<double> view(values);
  const std::span<const double> span = view;
  EXPECT_EQ(span.data(), values.data());
  EXPECT_EQ(span.size(), 2U);
}

TEST(DenseMatrixViewTest, RowsOutliveAnOwningMatrixView)
{
  XSSpan<double> row;
  {
    auto storage =
      std::make_shared<const std::vector<double>>(std::vector<double>{1, 2, 3, 4, 5, 6});
    const DenseMatrixView matrix(storage->data(), 2, 3, storage);
    storage.reset();
    EXPECT_TRUE(matrix.IsOwning());
    EXPECT_EQ(matrix.size(), 2U);
    EXPECT_EQ(matrix.GetNumCols(), 3U);
    EXPECT_EQ(matrix(1, 2), 6.0);
    EXPECT_EQ(matrix[0][1], 2.0);
    EXPECT_THROW(static_cast<void>(matrix.at(2)), std::out_of_range);
    row = matrix[1];
  }
  EXPECT_EQ(row, (std::vector<double>{4.0, 5.0, 6.0}));
}

TEST(DenseMatrixViewTest, EmptyMatrix)
{
  const DenseMatrixView matrix;
  EXPECT_TRUE(matrix.empty());
  EXPECT_EQ(matrix.size(), 0U);
}

TEST(SparsityPatternTest, KeepsTheGivenColumnOrder)
{
  const auto pattern = MakePattern();
  EXPECT_EQ(pattern.GetNumRows(), 3U);
  EXPECT_EQ(pattern.GetNumCols(), 3U);
  EXPECT_EQ(pattern.GetNNZ(), 3U);
  EXPECT_EQ(pattern.GetRowOffsets(), (std::vector<std::size_t>{0, 2, 3, 3}));
  EXPECT_EQ(pattern.GetColIndices(), (std::vector<std::size_t>{1, 0, 2}));
  EXPECT_EQ(pattern.Find(0, 0), 1U);
  EXPECT_EQ(pattern.Find(1, 2), 2U);
  EXPECT_EQ(pattern.Find(2, 0), SparsityPattern::npos);
  EXPECT_EQ(pattern.Find(3, 0), SparsityPattern::npos);
}

TEST(SparsityPatternTest, RejectsInvalidRows)
{
  EXPECT_THROW(SparsityPattern(2, 2, {{0}}), std::invalid_argument);
  EXPECT_THROW(SparsityPattern(1, 2, {{2}}), std::invalid_argument);
  EXPECT_THROW(SparsityPattern(1, 2, {{1, 1}}), std::invalid_argument);
}

TEST(SparsityPatternTest, UnionSortsTheColumns)
{
  const auto a = MakePattern();
  const SparsityPattern b(3, 3, {{2}, {0, 2}, {1}});
  const auto u = SparsityPattern::Union(a, b);
  EXPECT_EQ(u.GetRowOffsets(), (std::vector<std::size_t>{0, 3, 5, 6}));
  EXPECT_EQ(u.GetColIndices(), (std::vector<std::size_t>{0, 1, 2, 0, 2, 1}));
  EXPECT_TRUE(u.Contains(a));
  EXPECT_TRUE(u.Contains(b));
  EXPECT_FALSE(a.Contains(u));
  EXPECT_TRUE(a.Contains(a));
  EXPECT_FALSE(a.Contains(SparsityPattern(3, 2)));
  EXPECT_THROW(static_cast<void>(SparsityPattern::Union(a, SparsityPattern(3, 2))),
               std::invalid_argument);
}

TEST(SparsityPatternTest, TransposeListsRowsInAscendingOrder)
{
  const auto pattern = MakePattern();
  std::vector<std::size_t> permutation;
  const auto t = pattern.Transpose(&permutation);
  // Entries: (0,1) (0,0) (1,2) -> transposed rows: 0: {0}, 1: {0}, 2: {1}
  EXPECT_EQ(t.GetRowOffsets(), (std::vector<std::size_t>{0, 1, 2, 3}));
  EXPECT_EQ(t.GetColIndices(), (std::vector<std::size_t>{0, 0, 1}));
  EXPECT_EQ(permutation, (std::vector<std::size_t>{1, 0, 2}));
  EXPECT_EQ(t.Transpose(), SparsityPattern(3, 3, {{0, 1}, {2}, {}}));

  const SparsityPattern rectangular(2, 3, {{2, 0}, {1}});
  const auto rt = rectangular.Transpose();
  EXPECT_EQ(rt.GetNumRows(), 3U);
  EXPECT_EQ(rt.GetNumCols(), 2U);
  EXPECT_EQ(rt, SparsityPattern(3, 2, {{0}, {1}, {0}}));
}

TEST(SparseMatrixViewTest, RowsAndValues)
{
  const auto pattern = MakePattern();
  const std::vector<double> values = {2.0, 1.0, 3.0};
  const SparseMatrixView matrix(&pattern, values.data());

  EXPECT_EQ(matrix.GetNumRows(), 3U);
  EXPECT_EQ(matrix.GetNNZ(), 3U);
  EXPECT_EQ(matrix.RowIndices(0), (std::vector<std::size_t>{1, 0}));
  EXPECT_EQ(matrix.RowValues(0), (std::vector<double>{2.0, 1.0}));
  EXPECT_TRUE(matrix.RowIndices(2).empty());
  EXPECT_EQ(matrix.GetValueIJ(0, 0), 1.0);
  EXPECT_EQ(matrix.GetValueIJ(2, 2), 0.0);
  EXPECT_THROW(static_cast<void>(matrix.GetValueIJ(3, 0)), std::runtime_error);
  EXPECT_THROW(static_cast<void>(matrix.RowValues(3)), std::out_of_range);

  std::vector<std::size_t> rows, cols;
  std::vector<double> vals;
  for (std::size_t i = 0; i < 3; ++i)
    for (const auto& [row, col, value] : matrix.Row(i))
    {
      rows.push_back(row);
      cols.push_back(col);
      vals.push_back(value);
    }
  EXPECT_EQ(rows, (std::vector<std::size_t>{0, 0, 1}));
  EXPECT_EQ(cols, (std::vector<std::size_t>{1, 0, 2}));
  EXPECT_EQ(vals, values);
}

TEST(SparseMatrixViewTest, RowViewsOutliveAnOwningMatrixView)
{
  struct Storage
  {
    SparsityPattern pattern;
    std::vector<double> values;
  };

  XSSpan<double> row_values;
  XSSpan<std::size_t> row_indices;
  {
    auto storage = std::make_shared<Storage>(Storage{MakePattern(), {2.0, 1.0, 3.0}});
    const SparseMatrixView matrix(&storage->pattern, storage->values.data(), storage);
    storage.reset();
    row_values = matrix.RowValues(0);
    row_indices = matrix.RowIndices(0);
  }
  EXPECT_EQ(row_values, (std::vector<double>{2.0, 1.0}));
  EXPECT_EQ(row_indices, (std::vector<std::size_t>{1, 0}));
}

TEST(TransferMatricesViewTest, MomentsShareOneValueBuffer)
{
  const std::vector<std::shared_ptr<const SparsityPattern>> patterns = {
    std::make_shared<const SparsityPattern>(MakePattern()),
    std::make_shared<const SparsityPattern>(SparsityPattern(3, 3, {{0}, {}, {}}))};
  const std::vector<std::size_t> offsets = {0, 3, 4};
  const std::vector<double> values = {2.0, 1.0, 3.0, 0.5};
  const TransferMatricesView view(patterns.data(), offsets.data(), 2, values.data());

  ASSERT_EQ(view.size(), 2U);
  EXPECT_FALSE(view.empty());
  EXPECT_EQ(view[0].GetValueIJ(1, 2), 3.0);
  EXPECT_EQ(view.front().GetValueIJ(0, 1), 2.0);
  EXPECT_EQ(view.at(1).GetValueIJ(0, 0), 0.5);
  EXPECT_THROW(static_cast<void>(view.at(2)), std::out_of_range);

  std::size_t nnz = 0;
  for (const auto& matrix : view)
    nnz += matrix.GetNNZ();
  EXPECT_EQ(nnz, 4U);

  EXPECT_TRUE(TransferMatricesView().empty());
}
