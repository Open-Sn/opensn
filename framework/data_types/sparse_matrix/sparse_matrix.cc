// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/data_types/sparse_matrix/sparse_matrix.h"
#include "framework/utils/error.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include <iomanip>
#include <algorithm>
#include <sstream>

namespace opensn
{

SparseMatrix::SparseMatrix(size_t num_rows, size_t num_cols)
  : row_size_(num_rows), col_size_(num_cols)
{
  rowI_values.resize(num_rows, std::vector<double>());
  rowI_indices.resize(num_rows, std::vector<size_t>());
}

SparseMatrix::SparseMatrix(const SparseMatrix& matrix)
  : row_size_(matrix.GetNumRows()), col_size_(matrix.GetNumCols())
{
  rowI_values.resize(row_size_, std::vector<double>());
  rowI_indices.resize(row_size_, std::vector<size_t>());

  for (size_t i = 0; i < matrix.rowI_values.size(); ++i)
  {
    rowI_values[i] = (matrix.rowI_values[i]);
    rowI_indices[i] = (matrix.rowI_indices[i]);
  }
}

void
SparseMatrix::Insert(size_t i, size_t j, double value)
{
  CheckInitialized();

  if ((i < 0) or (i >= row_size_) or (j < 0) or (j >= col_size_))
  {
    std::ostringstream oss;
    oss << "SparseMatrix: Entry (" << i << ", " << j << ") is outside the " << row_size_ << " x "
        << col_size_ << " matrix.";
    OpenSnRuntimeError(oss.str());
  }

  auto relative_location = std::find(rowI_indices[i].begin(), rowI_indices[i].end(), j);
  bool already_there = (relative_location != rowI_indices[i].end());

  if (already_there)
  {
    size_t jr = relative_location - rowI_indices[i].begin();
    rowI_values[i][jr] = value;
  }
  else
  {
    rowI_values[i].push_back(value);
    rowI_indices[i].push_back(j);
  }
}

void
SparseMatrix::InsertAdd(size_t i, size_t j, double value)
{
  CheckInitialized();

  if ((i < 0) or (i >= row_size_) or (j < 0) or (j >= col_size_))
  {
    std::ostringstream oss;
    oss << "SparseMatrix: Entry (" << i << ", " << j << ") is outside the " << row_size_ << " x "
        << col_size_ << " matrix.";
    OpenSnRuntimeError(oss.str());
  }

  auto relative_location = std::find(rowI_indices[i].begin(), rowI_indices[i].end(), j);
  bool already_there = (relative_location != rowI_indices[i].end());

  if (already_there)
  {
    size_t jr = relative_location - rowI_indices[i].begin();
    rowI_values[i][jr] += value;
  }
  else
  {
    rowI_values[i].push_back(value);
    rowI_indices[i].push_back(j);
  }
}

void
SparseMatrix::SetDiagonal(const std::vector<double>& diag)
{
  CheckInitialized();

  size_t num_rows = rowI_values.size();
  // Check size
  OpenSnRuntimeErrorIf(diag.size() != rowI_values.size(),
                       "SparseMatrix: The diagonal vector has " + std::to_string(diag.size()) +
                         " values, but the matrix has " + std::to_string(rowI_values.size()) +
                         " rows.");

  // Assign values
  for (size_t i = 0; i < num_rows; ++i)
  {
    auto relative_location = std::find(rowI_indices[i].begin(), rowI_indices[i].end(), i);
    bool already_there = (relative_location != rowI_indices[i].end());

    if (already_there)
    {
      size_t jr = relative_location - rowI_indices[i].begin();
      rowI_values[i][jr] = diag[i];
    }
    else
    {
      rowI_values[i].push_back(diag[i]);
      rowI_indices[i].push_back(i);
    }
  } // for i
}

double
SparseMatrix::GetValueIJ(size_t i, size_t j) const
{
  double retval = 0.0;
  if ((i < 0) or (i >= rowI_indices.size()))
  {
    std::ostringstream oss;
    oss << "SparseMatrix: Row index " << i << " is out of bounds. The matrix has "
        << rowI_indices.size() << " rows.";
    OpenSnRuntimeError(oss.str());
  }

  if (not rowI_indices[i].empty())
  {
    auto relative_location = std::find(rowI_indices[i].begin(), rowI_indices[i].end(), j);
    bool non_zero = (relative_location != rowI_indices[i].end());
    if (non_zero)
    {
      size_t jr = relative_location - rowI_indices[i].begin();
      retval = rowI_values[i][jr];
    }
  }
  return retval;
}

void
SparseMatrix::Compress()
{
  for (size_t i = 0; i < rowI_indices.size(); ++i)
  {
    auto& indices = rowI_indices[i];
    auto& values = rowI_values[i];

    // Copy row indexes and values into vector of pairs
    std::vector<std::pair<size_t, double>> target;
    target.reserve(indices.size());

    auto index = indices.begin();
    auto value = values.begin();
    for (; index != indices.end(); ++index, ++value)
    {
      target.emplace_back(*index, *value);
    }

    // Define compare operator
    struct
    {
      bool operator()(std::pair<size_t, double> a, std::pair<size_t, double> b)
      {
        return a.first < b.first;
      }
    } compare_index;

    // Sort
    std::stable_sort(target.begin(), target.end(), compare_index);

    // Copy back
    indices.clear();
    values.clear();
    for (auto& iv_pair : target)
    {
      indices.push_back(iv_pair.first);
      values.push_back(iv_pair.second);
    }
  }
}

std::string
SparseMatrix::PrintStr() const
{
  std::stringstream out;

  for (size_t i = 0; i < row_size_; ++i)
  {
    for (size_t j = 0; j < col_size_; ++j)
    {
      auto relative_location = std::find(rowI_indices[i].begin(), rowI_indices[i].end(), j);
      bool non_zero = (relative_location != rowI_indices[i].end());

      if (non_zero)
      {
        size_t jr = relative_location - rowI_indices[i].begin();
        out << std::setprecision(2) << std::scientific << std::setw(9) << rowI_values[i][jr] << " ";
      }
      else
      {
        out << std::setprecision(0) << std::fixed << std::setw(9) << 0.0 << " ";
      }
    }
    out << "\n";
  }

  return out.str();
}

void
SparseMatrix::CheckInitialized() const
{
  OpenSnRuntimeErrorIf(rowI_values.empty(), "SparseMatrix: The matrix is not initialized.");
}

//  Iterator routines

SparseMatrix::RowIteratorContext
SparseMatrix::Row(size_t row_id)
{
  return {*this, row_id};
}

SparseMatrix::ConstRowIteratorContext
SparseMatrix::Row(size_t row_id) const
{
  return {*this, row_id};
}

SparseMatrix::EntriesIterator
SparseMatrix::begin()
{
  // Find first non-empty row
  size_t nerow = row_size_; // nerow = non-empty row
  for (size_t r = 0; r < row_size_; ++r)
    if (not rowI_indices[r].empty())
    {
      nerow = r;
      break;
    }

  return EntriesIterator(*this, nerow);
}

SparseMatrix::EntriesIterator
SparseMatrix::end()
{
  return EntriesIterator(*this, row_size_);
}
} // namespace opensn
