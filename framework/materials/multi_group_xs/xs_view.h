// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <algorithm>
#include <cstddef>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace opensn
{

/**
 * Read-only view of contiguous cross-section data.
 *
 * A view either refers to storage that another object owns (a non-owning view) or shares
 * ownership of its storage (an owning view). The getters of a PointwiseXS return non-owning views
 * into the cross section's buffer; they stay valid while the cross section exists and its buffer
 * does not change (Scale, ReplaceContents, ExtendTransferSparsity and the first
 * SetAdjointMode(true) invalidate them). The getters of an InterpXS compute their values on each
 * call and return owning views, which keep the values alive for as long as any copy of the view
 * exists.
 *
 * A getter result is a temporary. To keep such a temporary from leaving a dangling reference,
 * element access on an rvalue view returns by value, and the members that expose the storage
 * (data, begin, end and the conversion to std::span) are deleted on rvalues. Bind a getter result
 * to a variable to iterate it or pass it as a span:
 *
 * \code
 * const auto sigma_t = xs.GetSigmaTotal();  // or const auto&
 * for (const double value : sigma_t) ...
 * const double first = xs.GetSigmaTotal()[0];  // by value
 * \endcode
 *
 * Range-for over a getter result works, because the range is bound to a variable for the loop.
 *
 * Views are not thread-safe against changes of the storage they refer to; concurrent reads are.
 */
template <typename T>
class XSSpan
{
public:
  using value_type = T;
  using size_type = std::size_t;
  using const_iterator = const T*;
  using iterator = const T*;

  /// An empty view.
  XSSpan() = default;

  /**
   * A view of `size` elements starting at `data`. With an empty `owner` the view does not own the
   * elements; otherwise `owner` keeps them alive.
   */
  XSSpan(const T* data, std::size_t size, std::shared_ptr<const void> owner = {})
    : data_(data), size_(size), owner_(std::move(owner))
  {
  }

  /// A non-owning view of the elements of `values`. Implicit, so a vector can stand for a view.
  // NOLINTNEXTLINE(cppcoreguidelines-explicit-constructor,misc-explicit-constructor)
  XSSpan(const std::vector<T>& values) : data_(values.data()), size_(values.size()) {}

  /// A view of a temporary vector would dangle. Use Owning to keep the values.
  XSSpan(const std::vector<T>&&) = delete;

  /// An owning view of `values`.
  static XSSpan Owning(std::vector<T> values)
  {
    auto storage = std::make_shared<const std::vector<T>>(std::move(values));
    const T* data = storage->data();
    const auto size = storage->size();
    return {data, size, std::move(storage)};
  }

  std::size_t size() const noexcept { return size_; }
  bool empty() const noexcept { return size_ == 0; }

  /// True when the view shares ownership of its elements.
  bool IsOwning() const noexcept { return owner_ != nullptr; }

  /// The object that keeps the elements alive, or an empty pointer for a non-owning view.
  const std::shared_ptr<const void>& GetOwner() const noexcept { return owner_; }

  const T& operator[](std::size_t i) const& noexcept { return data_[i]; }
  T operator[](std::size_t i) const&& { return data_[i]; }

  const T& at(std::size_t i) const&
  {
    CheckIndex(i);
    return data_[i];
  }
  T at(std::size_t i) const&&
  {
    CheckIndex(i);
    return data_[i];
  }

  const T& front() const& { return at(0); }
  T front() const&& { return at(0); }
  const T& back() const& { return at(size_ - 1); }
  T back() const&& { return at(size_ - 1); }

  const T* data() const& noexcept { return data_; }
  const T* data() const&& = delete;
  const T* begin() const& noexcept { return data_; }
  const T* begin() const&& = delete;
  const T* end() const& noexcept { return data_ + size_; }
  const T* end() const&& = delete;

  // NOLINTNEXTLINE(cppcoreguidelines-explicit-constructor,misc-explicit-constructor)
  operator std::span<const T>() const& noexcept { return {data_, size_}; }
  // Both rvalue forms are deleted: with only the const one, std::span's range constructor would
  // bind a non-const rvalue view better and accept it.
  operator std::span<const T>() && = delete;
  operator std::span<const T>() const&& = delete;

  /// A view of `count` elements starting at `offset`. It shares the owner of this view.
  XSSpan subspan(std::size_t offset, std::size_t count) const
  {
    if (offset > size_ or count > size_ - offset)
      throw std::out_of_range("XSSpan::subspan: range [" + std::to_string(offset) + ", " +
                              std::to_string(offset) + " + " + std::to_string(count) +
                              ") exceeds the view size " + std::to_string(size_) + ".");
    return {data_ + offset, count, owner_};
  }

  /// A copy of the elements.
  std::vector<T> ToVector() const { return std::vector<T>(data_, data_ + size_); }

private:
  void CheckIndex(std::size_t i) const
  {
    if (i >= size_)
      throw std::out_of_range("XSSpan: index " + std::to_string(i) + " is out of range for size " +
                              std::to_string(size_) + ".");
  }

  const T* data_ = nullptr;
  std::size_t size_ = 0;
  std::shared_ptr<const void> owner_;
};

/// Element-wise equality of two views.
template <typename T>
bool
operator==(const XSSpan<T>& lhs, const XSSpan<T>& rhs)
{
  return std::equal(lhs.begin(), lhs.end(), rhs.begin(), rhs.end());
}

/// Element-wise equality of a view and a vector.
template <typename T>
bool
operator==(const XSSpan<T>& lhs, const std::vector<T>& rhs)
{
  return std::equal(lhs.begin(), lhs.end(), rhs.begin(), rhs.end());
}

/**
 * Read-only view of a dense row-major matrix, such as a production matrix. Rows are returned as
 * XSSpan<double> views by value; they share the owner of this view, so a row outlives the matrix
 * view that produced it when the view is owning.
 */
class DenseMatrixView
{
public:
  /// An empty (0 x 0) view.
  DenseMatrixView() = default;

  DenseMatrixView(const double* data,
                  std::size_t num_rows,
                  std::size_t num_cols,
                  std::shared_ptr<const void> owner = {})
    : data_(data), num_rows_(num_rows), num_cols_(num_cols), owner_(std::move(owner))
  {
  }

  /// The number of rows.
  std::size_t size() const noexcept { return num_rows_; }
  bool empty() const noexcept { return num_rows_ == 0; }
  std::size_t GetNumRows() const noexcept { return num_rows_; }
  std::size_t GetNumCols() const noexcept { return num_cols_; }

  /// Row `g`.
  XSSpan<double> operator[](std::size_t g) const
  {
    return {data_ + g * num_cols_, num_cols_, owner_};
  }

  /// Row `g`, with a range check.
  XSSpan<double> at(std::size_t g) const
  {
    if (g >= num_rows_)
      throw std::out_of_range("DenseMatrixView: row " + std::to_string(g) +
                              " is out of range for " + std::to_string(num_rows_) + " rows.");
    return (*this)[g];
  }

  /// Entry `(g, gp)`.
  double operator()(std::size_t g, std::size_t gp) const { return data_[g * num_cols_ + gp]; }

  /// All entries, row-major.
  XSSpan<double> Values() const { return {data_, num_rows_ * num_cols_, owner_}; }

  bool IsOwning() const noexcept { return owner_ != nullptr; }

private:
  const double* data_ = nullptr;
  std::size_t num_rows_ = 0;
  std::size_t num_cols_ = 0;
  std::shared_ptr<const void> owner_;
};

/// Element-wise equality of a dense matrix view and a vector of rows.
inline bool
operator==(const DenseMatrixView& lhs, const std::vector<std::vector<double>>& rhs)
{
  if (lhs.size() != rhs.size())
    return false;
  for (std::size_t g = 0; g < rhs.size(); ++g)
    if (not(lhs[g] == rhs[g]))
      return false;
  return true;
}

/**
 * Compressed sparse row structure of a matrix, without values. Column indices of a row are kept in
 * the order in which they were given.
 */
class SparsityPattern
{
public:
  /// Marks a missing entry in Find.
  static constexpr std::size_t npos = std::numeric_limits<std::size_t>::max();

  /// An empty (0 x 0) pattern.
  SparsityPattern() = default;

  /// A pattern with no entries.
  SparsityPattern(std::size_t num_rows, std::size_t num_cols);

  /**
   * A pattern from the column indices of each row, in the given order.
   * \throws std::invalid_argument If `rows` does not have `num_rows` entries, or a column index is
   *         out of range or repeated within a row.
   */
  SparsityPattern(std::size_t num_rows,
                  std::size_t num_cols,
                  const std::vector<std::vector<std::size_t>>& rows);

  std::size_t GetNumRows() const noexcept { return num_rows_; }
  std::size_t GetNumCols() const noexcept { return num_cols_; }
  /// The number of stored entries.
  std::size_t GetNNZ() const noexcept { return col_indices_.size(); }

  /// Offset of the first entry of each row, plus the total number of entries (num_rows + 1 values).
  const std::vector<std::size_t>& GetRowOffsets() const noexcept { return row_offsets_; }
  /// Column index of each entry, row by row.
  const std::vector<std::size_t>& GetColIndices() const noexcept { return col_indices_; }

  std::size_t RowBegin(std::size_t i) const { return row_offsets_[i]; }
  std::size_t RowSize(std::size_t i) const { return row_offsets_[i + 1] - row_offsets_[i]; }

  /// The storage position of entry (i, j), or npos when the entry is not stored.
  std::size_t Find(std::size_t i, std::size_t j) const;

  /// True when every entry of `other` is an entry of this pattern and the dimensions are equal.
  bool Contains(const SparsityPattern& other) const;

  /**
   * The union of two patterns of equal dimensions, with the columns of every row in ascending
   * order.
   * \throws std::invalid_argument If the dimensions differ.
   */
  static SparsityPattern Union(const SparsityPattern& a, const SparsityPattern& b);

  /**
   * The transposed pattern. Row j of the result lists the rows i of entries (i, j) in ascending
   * order. When `permutation` is not null, it receives, for each entry of the result, the storage
   * position of the corresponding entry of this pattern.
   */
  SparsityPattern Transpose(std::vector<std::size_t>* permutation = nullptr) const;

  bool operator==(const SparsityPattern& other) const = default;

private:
  std::size_t num_rows_ = 0;
  std::size_t num_cols_ = 0;
  std::vector<std::size_t> row_offsets_{0};
  std::vector<std::size_t> col_indices_;
};

/**
 * Read-only view of a sparse matrix: a sparsity pattern and one value per stored entry. The
 * pattern and the values must outlive a non-owning view; an owning view keeps both alive.
 */
class SparseMatrixView
{
public:
  /// One stored entry, by value.
  struct Entry
  {
    std::size_t row_index;
    std::size_t column_index;
    double value;
  };

  /// The stored entries of one row, in storage order.
  class RowRange
  {
  public:
    class Iterator
    {
    public:
      Iterator(const RowRange& range, std::size_t k) : range_(&range), k_(k) {}
      Entry operator*() const { return {range_->row_, range_->cols_[k_], range_->vals_[k_]}; }
      Iterator& operator++()
      {
        ++k_;
        return *this;
      }
      bool operator==(const Iterator& other) const { return k_ == other.k_; }
      bool operator!=(const Iterator& other) const { return k_ != other.k_; }

    private:
      const RowRange* range_;
      std::size_t k_;
    };

    RowRange(std::size_t row,
             const std::size_t* cols,
             const double* vals,
             std::size_t size,
             std::shared_ptr<const void> owner = {})
      : row_(row), cols_(cols), vals_(vals), size_(size), owner_(std::move(owner))
    {
    }

    Iterator begin() const { return {*this, 0}; }
    Iterator end() const { return {*this, size_}; }
    std::size_t size() const noexcept { return size_; }

  private:
    std::size_t row_;
    const std::size_t* cols_;
    const double* vals_;
    std::size_t size_;
    std::shared_ptr<const void> owner_;
  };

  /// An empty (0 x 0) view.
  SparseMatrixView() = default;

  SparseMatrixView(const SparsityPattern* pattern,
                   const double* values,
                   std::shared_ptr<const void> owner = {})
    : pattern_(pattern), values_(values), owner_(std::move(owner))
  {
  }

  std::size_t GetNumRows() const noexcept { return pattern_ ? pattern_->GetNumRows() : 0; }
  std::size_t GetNumCols() const noexcept { return pattern_ ? pattern_->GetNumCols() : 0; }
  std::size_t GetNNZ() const noexcept { return pattern_ ? pattern_->GetNNZ() : 0; }

  /// The pattern, or null for an empty view.
  const SparsityPattern* GetPattern() const noexcept { return pattern_; }

  /// Column indices of the entries of row `i`. The view shares the owner of this view.
  XSSpan<std::size_t> RowIndices(std::size_t i) const
  {
    CheckRow(i);
    return {pattern_->GetColIndices().data() + pattern_->RowBegin(i), pattern_->RowSize(i), owner_};
  }

  /// Values of the entries of row `i`. The view shares the owner of this view.
  XSSpan<double> RowValues(std::size_t i) const
  {
    CheckRow(i);
    return {values_ + pattern_->RowBegin(i), pattern_->RowSize(i), owner_};
  }

  /// The entries of row `i`, yielded by value. The range shares the owner of this view.
  RowRange Row(std::size_t i) const
  {
    CheckRow(i);
    const auto begin = pattern_->RowBegin(i);
    return {
      i, pattern_->GetColIndices().data() + begin, values_ + begin, pattern_->RowSize(i), owner_};
  }

  /// All values, in storage order. The view shares the owner of this view.
  XSSpan<double> Values() const { return {values_, GetNNZ(), owner_}; }

  /**
   * The value of entry (i, j), or 0 when the entry is not stored.
   * \throws std::runtime_error If `i` is out of range.
   */
  double GetValueIJ(std::size_t i, std::size_t j) const
  {
    if (i >= GetNumRows())
      throw std::runtime_error("SparseMatrixView: Index i out of bounds in call to ValueIJ (i = " +
                               std::to_string(i) + ")");
    const auto k = pattern_->Find(i, j);
    return k == SparsityPattern::npos ? 0.0 : values_[k];
  }

  bool IsOwning() const noexcept { return owner_ != nullptr; }

private:
  void CheckRow(std::size_t i) const
  {
    if (i >= GetNumRows())
      throw std::out_of_range("SparseMatrixView: row " + std::to_string(i) +
                              " is out of range for " + std::to_string(GetNumRows()) + " rows.");
  }

  const SparsityPattern* pattern_ = nullptr;
  const double* values_ = nullptr;
  std::shared_ptr<const void> owner_;
};

/**
 * Read-only view of the transfer matrices of all Legendre moments. Moment `ell` uses pattern
 * `patterns[ell]` and the values `values[offsets[ell]]` to `values[offsets[ell + 1]]`.
 */
class TransferMatricesView
{
public:
  class Iterator
  {
  public:
    Iterator(const TransferMatricesView& view, std::size_t ell) : view_(&view), ell_(ell) {}
    SparseMatrixView operator*() const { return (*view_)[ell_]; }
    Iterator& operator++()
    {
      ++ell_;
      return *this;
    }
    bool operator==(const Iterator& other) const { return ell_ == other.ell_; }
    bool operator!=(const Iterator& other) const { return ell_ != other.ell_; }

  private:
    const TransferMatricesView* view_;
    std::size_t ell_;
  };

  /// An empty view (no moments).
  TransferMatricesView() = default;

  /**
   * \param patterns One pattern per moment.
   * \param offsets The offset of each moment's values in `values`, num_moments + 1 entries.
   * \param num_moments The number of moments.
   * \param values The values of all moments.
   * \param owner Keeps patterns, offsets and values alive, or empty for a non-owning view.
   */
  TransferMatricesView(const std::shared_ptr<const SparsityPattern>* patterns,
                       const std::size_t* offsets,
                       std::size_t num_moments,
                       const double* values,
                       std::shared_ptr<const void> owner = {})
    : patterns_(patterns),
      offsets_(offsets),
      num_moments_(num_moments),
      values_(values),
      owner_(std::move(owner))
  {
  }

  std::size_t size() const noexcept { return num_moments_; }
  bool empty() const noexcept { return num_moments_ == 0; }

  SparseMatrixView operator[](std::size_t ell) const
  {
    return {patterns_[ell].get(), values_ + offsets_[ell], owner_};
  }

  SparseMatrixView at(std::size_t ell) const
  {
    if (ell >= num_moments_)
      throw std::out_of_range("TransferMatricesView: moment " + std::to_string(ell) +
                              " is out of range for " + std::to_string(num_moments_) + " moments.");
    return (*this)[ell];
  }

  SparseMatrixView front() const { return at(0); }

  Iterator begin() const { return {*this, 0}; }
  Iterator end() const { return {*this, num_moments_}; }

  bool IsOwning() const noexcept { return owner_ != nullptr; }

private:
  const std::shared_ptr<const SparsityPattern>* patterns_ = nullptr;
  const std::size_t* offsets_ = nullptr;
  std::size_t num_moments_ = 0;
  const double* values_ = nullptr;
  std::shared_ptr<const void> owner_;
};

} // namespace opensn
