// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/multi_group_xs/xs_view.h"
#include <algorithm>
#include <stdexcept>
#include <string>

namespace opensn
{

SparsityPattern::SparsityPattern(const std::size_t num_rows, const std::size_t num_cols)
  : num_rows_(num_rows), num_cols_(num_cols), row_offsets_(num_rows + 1, 0)
{
}

SparsityPattern::SparsityPattern(const std::size_t num_rows,
                                 const std::size_t num_cols,
                                 const std::vector<std::vector<std::size_t>>& rows)
  : num_rows_(num_rows), num_cols_(num_cols)
{
  if (rows.size() != num_rows)
    throw std::invalid_argument("SparsityPattern: " + std::to_string(rows.size()) +
                                " rows given for a pattern with " + std::to_string(num_rows) +
                                " rows.");

  row_offsets_.assign(1, 0);
  row_offsets_.reserve(num_rows + 1);
  std::size_t nnz = 0;
  for (const auto& row : rows)
    nnz += row.size();
  col_indices_.reserve(nnz);

  std::vector<bool> seen(num_cols, false);
  for (std::size_t i = 0; i < num_rows; ++i)
  {
    for (const auto j : rows[i])
    {
      if (j >= num_cols)
        throw std::invalid_argument("SparsityPattern: column " + std::to_string(j) + " of row " +
                                    std::to_string(i) + " is out of range for " +
                                    std::to_string(num_cols) + " columns.");
      if (seen[j])
        throw std::invalid_argument("SparsityPattern: column " + std::to_string(j) +
                                    " is repeated in row " + std::to_string(i) + ".");
      seen[j] = true;
      col_indices_.push_back(j);
    }
    for (const auto j : rows[i])
      seen[j] = false;
    row_offsets_.push_back(col_indices_.size());
  }
}

std::size_t
SparsityPattern::Find(const std::size_t i, const std::size_t j) const
{
  if (i >= num_rows_)
    return npos;
  const auto first = col_indices_.begin() + static_cast<std::ptrdiff_t>(row_offsets_[i]);
  const auto last = col_indices_.begin() + static_cast<std::ptrdiff_t>(row_offsets_[i + 1]);
  const auto it = std::find(first, last, j);
  return it == last ? npos : static_cast<std::size_t>(it - col_indices_.begin());
}

bool
SparsityPattern::Contains(const SparsityPattern& other) const
{
  if (num_rows_ != other.num_rows_ or num_cols_ != other.num_cols_)
    return false;
  for (std::size_t i = 0; i < num_rows_; ++i)
    for (std::size_t k = other.row_offsets_[i]; k < other.row_offsets_[i + 1]; ++k)
      if (Find(i, other.col_indices_[k]) == npos)
        return false;
  return true;
}

SparsityPattern
SparsityPattern::Union(const SparsityPattern& a, const SparsityPattern& b)
{
  if (a.num_rows_ != b.num_rows_ or a.num_cols_ != b.num_cols_)
    throw std::invalid_argument(
      "SparsityPattern::Union: patterns of " + std::to_string(a.num_rows_) + " x " +
      std::to_string(a.num_cols_) + " and " + std::to_string(b.num_rows_) + " x " +
      std::to_string(b.num_cols_) + " entries have different dimensions.");

  SparsityPattern result(a.num_rows_, a.num_cols_);
  result.col_indices_.reserve(std::max(a.GetNNZ(), b.GetNNZ()));
  std::vector<std::size_t> row;
  for (std::size_t i = 0; i < a.num_rows_; ++i)
  {
    row.assign(a.col_indices_.begin() + static_cast<std::ptrdiff_t>(a.row_offsets_[i]),
               a.col_indices_.begin() + static_cast<std::ptrdiff_t>(a.row_offsets_[i + 1]));
    row.insert(row.end(),
               b.col_indices_.begin() + static_cast<std::ptrdiff_t>(b.row_offsets_[i]),
               b.col_indices_.begin() + static_cast<std::ptrdiff_t>(b.row_offsets_[i + 1]));
    std::sort(row.begin(), row.end());
    row.erase(std::unique(row.begin(), row.end()), row.end());
    result.col_indices_.insert(result.col_indices_.end(), row.begin(), row.end());
    result.row_offsets_[i + 1] = result.col_indices_.size();
  }
  return result;
}

SparsityPattern
SparsityPattern::Transpose(std::vector<std::size_t>* permutation) const
{
  SparsityPattern result(num_cols_, num_rows_);

  // Count the entries of each column, then place them row by row. Rows are visited in ascending
  // order, so the columns of each transposed row are ascending.
  for (const auto j : col_indices_)
    ++result.row_offsets_[j + 1];
  for (std::size_t j = 0; j < num_cols_; ++j)
    result.row_offsets_[j + 1] += result.row_offsets_[j];

  result.col_indices_.resize(col_indices_.size());
  if (permutation)
    permutation->resize(col_indices_.size());
  std::vector<std::size_t> next(result.row_offsets_.begin(), result.row_offsets_.end() - 1);
  for (std::size_t i = 0; i < num_rows_; ++i)
    for (std::size_t k = row_offsets_[i]; k < row_offsets_[i + 1]; ++k)
    {
      const auto pos = next[col_indices_[k]]++;
      result.col_indices_[pos] = i;
      if (permutation)
        (*permutation)[pos] = k;
    }
  return result;
}

} // namespace opensn
