// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "hdf5.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>
#include <string>
#include <type_traits>
#include <utility>

namespace opensn
{
class H5FileHandle
{
public:
  /// Holds no file.
  H5FileHandle() = default;

  explicit H5FileHandle(const hid_t file_id) : file_id_(file_id) {}

  H5FileHandle(const H5FileHandle&) = delete;
  H5FileHandle& operator=(const H5FileHandle&) = delete;

  H5FileHandle(H5FileHandle&& other) noexcept : file_id_(other.file_id_)
  {
    other.file_id_ = H5I_INVALID_HID;
  }

  H5FileHandle& operator=(H5FileHandle&& other) noexcept
  {
    if (this != &other)
    {
      Close();
      file_id_ = other.file_id_;
      other.file_id_ = H5I_INVALID_HID;
    }
    return *this;
  }

  ~H5FileHandle() { Close(); }

  hid_t Id() const { return file_id_; }

  /// Closes the file, if it is open, and returns false if HDF5 failed to close it.
  bool Close()
  {
    bool closed = true;
    if (file_id_ >= 0)
      closed = H5Fclose(file_id_) >= 0;
    file_id_ = H5I_INVALID_HID;
    return closed;
  }

private:
  hid_t file_id_ = H5I_INVALID_HID;
};

/// Owns an HDF5 identifier and closes it with `close` when it goes out of scope.
class H5IdHandle
{
public:
  H5IdHandle(const hid_t id, herr_t (*close)(hid_t)) : id_(id), close_(close) {}

  H5IdHandle(const H5IdHandle&) = delete;
  H5IdHandle& operator=(const H5IdHandle&) = delete;
  H5IdHandle(H5IdHandle&&) = delete;
  H5IdHandle& operator=(H5IdHandle&&) = delete;

  ~H5IdHandle()
  {
    if (id_ >= 0)
      close_(id_);
  }

  hid_t Id() const { return id_; }

private:
  hid_t id_;
  herr_t (*close_)(hid_t);
};

template <typename T>
hid_t get_datatype();

/// Read a scalar attribute. Returns false if the attribute is missing, does not hold exactly one
/// element, or cannot be read.
template <typename T>
bool H5ReadAttribute(hid_t id, const std::string& name, T& value);

/// Return true if the open attribute holds exactly one element.
inline bool
H5AttributeHasOneElement(hid_t attribute)
{
  const hid_t dataspace = H5Aget_space(attribute);
  if (dataspace == H5I_INVALID_HID)
    return false;
  const bool one_element = H5Sget_simple_extent_npoints(dataspace) == 1;
  H5Sclose(dataspace);
  return one_element;
}

template <>
inline hid_t
get_datatype<char>()
{
  return H5T_NATIVE_CHAR;
}

template <>
inline hid_t
get_datatype<signed char>()
{
  return H5T_NATIVE_SCHAR;
}

template <>
inline hid_t
get_datatype<unsigned char>()
{
  return H5T_NATIVE_UCHAR;
}

template <>
inline hid_t
get_datatype<short>()
{
  return H5T_NATIVE_SHORT;
}

template <>
inline hid_t
get_datatype<unsigned short>()
{
  return H5T_NATIVE_USHORT;
}

template <>
inline hid_t
get_datatype<int>()
{
  return H5T_NATIVE_INT;
}

template <>
inline hid_t
get_datatype<unsigned int>()
{
  return H5T_NATIVE_UINT;
}

template <>
inline hid_t
get_datatype<long>()
{
  return H5T_NATIVE_LONG;
}

template <>
inline hid_t
get_datatype<unsigned long>()
{
  return H5T_NATIVE_ULONG;
}

template <>
inline hid_t
get_datatype<long long>()
{
  return H5T_NATIVE_LLONG;
}

template <>
inline hid_t
get_datatype<unsigned long long>()
{
  return H5T_NATIVE_ULLONG;
}

template <>
inline hid_t
get_datatype<float>()
{
  return H5T_NATIVE_FLOAT;
}

template <>
inline hid_t
get_datatype<double>()
{
  return H5T_NATIVE_DOUBLE;
}

template <>
inline hid_t
get_datatype<bool>()
{
  return H5T_NATIVE_UCHAR;
}

template <typename T>
bool
H5ReadOptionalAttribute(hid_t id, const std::string& name, T& value)
{
  if (H5Aexists(id, name.c_str()) <= 0)
    return true;
  return H5ReadAttribute<T>(id, name, value);
}

inline bool
H5Has(hid_t id, const std::string& name)
{
  return (H5Lexists(id, name.c_str(), H5P_DEFAULT) > 0);
}

inline bool
H5CreateGroup(hid_t id, const std::string& name)
{
  hid_t group = H5Gcreate2(id, name.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (group < 0)
    return false;
  H5Gclose(group);
  return true;
}

template <typename T>
bool
H5WriteDataset1D(hid_t id, const std::string& name, const std::vector<T>& data)
{
  static_assert(
    !std::is_same_v<T, bool>,
    "H5WriteDataset1D does not support std::vector<bool>. Use std::vector<unsigned char>.");

  bool success = false;

  hsize_t dim[1] = {static_cast<hsize_t>(data.size())};
  auto dataspace = H5Screate_simple(1, dim, nullptr);
  if (dataspace != H5I_INVALID_HID)
  {
    auto dataset = H5Dcreate2(
      id, name.c_str(), get_datatype<T>(), dataspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (dataset != H5I_INVALID_HID)
    {
      if (data.empty())
        success = true;
      else
      {
        if (H5Dwrite(dataset, get_datatype<T>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, data.data()) >= 0)
          success = true;
      }
      H5Dclose(dataset);
    }
    H5Sclose(dataspace);
  }

  return success;
}

template <typename T>
bool
H5CreateAttribute(hid_t id, const std::string& name, const T& data)
{
  static_assert(!std::is_same_v<T, std::string>, "H5CreateAttribute does not support std::string.");

  bool success = false;

  auto dataspace = H5Screate(H5S_SCALAR);
  if (dataspace != H5I_INVALID_HID)
  {
    auto attribute =
      H5Acreate2(id, name.c_str(), get_datatype<T>(), dataspace, H5P_DEFAULT, H5P_DEFAULT);
    if (attribute != H5I_INVALID_HID)
    {
      if (H5Awrite(attribute, get_datatype<T>(), &data) >= 0)
        success = true;
      H5Aclose(attribute);
    }
    H5Sclose(dataspace);
  }

  return success;
}

template <typename T>
bool
H5ReadDataset1D(hid_t id, const std::string& name, std::vector<T>& data)
{
  static_assert(
    !std::is_same_v<T, bool>,
    "H5ReadDataset1D does not support std::vector<bool>. Use std::vector<unsigned char>.");

  bool success = false;

  data.clear();

  auto dataset = H5Dopen2(id, name.c_str(), H5P_DEFAULT);
  if (dataset != H5I_INVALID_HID)
  {
    auto dataspace = H5Dget_space(dataset);
    if (dataspace != H5I_INVALID_HID)
    {
      const int rank = H5Sget_simple_extent_ndims(dataspace);
      if (rank == 1)
      {
        const auto npoints = H5Sget_simple_extent_npoints(dataspace);
        if (npoints >= 0)
        {
          data.resize(static_cast<size_t>(npoints));
          if (npoints == 0 or
              H5Dread(dataset, get_datatype<T>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, data.data()) >= 0)
          {
            success = true;
          }
          else
          {
            data.clear();
            data.shrink_to_fit();
          }
        }
      }
      H5Sclose(dataspace);
    }
    H5Dclose(dataset);

    if (success)
      return true;
  }

  if (H5Aexists(id, name.c_str()) > 0)
  {
    auto attribute = H5Aopen(id, name.c_str(), H5P_DEFAULT);
    if (attribute != H5I_INVALID_HID)
    {
      auto aspace = H5Aget_space(attribute);
      if (aspace != H5I_INVALID_HID)
      {
        const auto npoints = H5Sget_simple_extent_npoints(aspace);
        if (npoints >= 0)
        {
          data.resize(static_cast<size_t>(npoints));
          if (npoints == 0 or H5Aread(attribute, get_datatype<T>(), data.data()) >= 0)
          {
            success = true;
          }
          else
          {
            data.clear();
            data.shrink_to_fit();
          }
        }
        H5Sclose(aspace);
      }
      H5Aclose(attribute);
    }
  }

  return success;
}

/// Get the number of elements in the 1D dataset `name`. Returns false if it is not a 1D dataset.
inline bool
H5GetDataset1DSize(hid_t id, const std::string& name, std::uint64_t& size)
{
  bool success = false;

  auto dataset = H5Dopen2(id, name.c_str(), H5P_DEFAULT);
  if (dataset != H5I_INVALID_HID)
  {
    auto dataspace = H5Dget_space(dataset);
    if (dataspace != H5I_INVALID_HID)
    {
      const auto npoints = H5Sget_simple_extent_npoints(dataspace);
      if (H5Sget_simple_extent_ndims(dataspace) == 1 and npoints >= 0)
      {
        size = static_cast<std::uint64_t>(npoints);
        success = true;
      }
      H5Sclose(dataspace);
    }
    H5Dclose(dataset);
  }

  return success;
}

/**
 * Read parts of the 1D dataset `name`. Each range is a pair of the first element and the number
 * of elements. Ranges with no elements are ignored. The other ranges must be in increasing order,
 * must not overlap, and must lie within the dataset. `data` receives the elements of the ranges
 * one after the other, and only those, so a reader of a large dataset needs memory for its part
 * only. Returns false, with `data` empty, if `name` is not a 1D dataset, the ranges break these
 * rules, or the read fails.
 *
 * The ranges are read in batches of at most `max_ranges_per_read`. HDF5 merges each range added
 * to a selection with the ranges already in it, so one selection of n ranges costs O(n^2). The
 * batches bound this cost to O(n * max_ranges_per_read).
 */
template <typename T>
bool
H5ReadDataset1DRanges(hid_t id,
                      const std::string& name,
                      const std::vector<std::pair<std::uint64_t, std::uint64_t>>& ranges,
                      std::vector<T>& data)
{
  static_assert(
    !std::is_same_v<T, bool>,
    "H5ReadDataset1DRanges does not support std::vector<bool>. Use std::vector<unsigned char>.");
  constexpr size_t max_ranges_per_read = 1024;

  data.clear();
  const auto read = [&]()
  {
    const H5IdHandle dataset(H5Dopen2(id, name.c_str(), H5P_DEFAULT), H5Dclose);
    if (dataset.Id() == H5I_INVALID_HID)
      return false;
    const H5IdHandle file_space(H5Dget_space(dataset.Id()), H5Sclose);
    if (file_space.Id() == H5I_INVALID_HID)
      return false;
    const auto npoints = H5Sget_simple_extent_npoints(file_space.Id());
    if (H5Sget_simple_extent_ndims(file_space.Id()) != 1 or npoints < 0)
      return false;

    // Check the ranges and count their elements before allocating.
    const auto extent = static_cast<std::uint64_t>(npoints);
    std::uint64_t total = 0;
    std::uint64_t end_of_previous = 0;
    for (const auto& [first, count] : ranges)
    {
      if (count == 0)
        continue;
      if (first < end_of_previous or first > extent or count > extent - first)
        return false;
      end_of_previous = first + count;
      total += count;
    }
    if (total == 0)
      return true;
    if (total > data.max_size())
      return false;
    data.resize(static_cast<size_t>(total));

    // Each batch of ranges is one selection, read into the next part of `data`.
    size_t next = 0;
    std::uint64_t offset = 0;
    while (next < ranges.size())
    {
      if (H5Sselect_none(file_space.Id()) < 0)
        return false;
      std::uint64_t batch_total = 0;
      for (size_t num_selected = 0; next < ranges.size() and num_selected < max_ranges_per_read;
           ++next)
      {
        const auto& [first, count] = ranges[next];
        if (count == 0)
          continue;
        const hsize_t start = first;
        const hsize_t block = count;
        if (H5Sselect_hyperslab(file_space.Id(), H5S_SELECT_OR, &start, nullptr, &block, nullptr) <
            0)
          return false;
        batch_total += count;
        ++num_selected;
      }
      if (batch_total == 0)
        continue;
      const hsize_t memory_size = batch_total;
      const H5IdHandle memory_space(H5Screate_simple(1, &memory_size, nullptr), H5Sclose);
      if (memory_space.Id() == H5I_INVALID_HID or H5Dread(dataset.Id(),
                                                          get_datatype<T>(),
                                                          memory_space.Id(),
                                                          file_space.Id(),
                                                          H5P_DEFAULT,
                                                          data.data() + offset) < 0)
        return false;
      offset += batch_total;
    }
    return true;
  };

  if (not read())
  {
    data.clear();
    data.shrink_to_fit();
    return false;
  }
  return true;
}

/// Size in bytes of the buffer of an H5Dataset1DStream, unless its caller gives another size.
inline constexpr std::size_t H5_STREAM_BLOCK_BYTES = std::size_t{1} << 20U;

/**
 * Sequential access to a 1D dataset through one buffer, so that a dataset is written or read
 * without a copy of the whole of it. The buffer holds at most `block_size` elements, and never
 * more than the dataset has. Each buffer is transferred as one contiguous hyperslab.
 *
 * A stream made by Create writes: Append adds the next element, and Finish writes the elements
 * that do not fill a block. A stream made by Open reads: Next returns the next element, and Skip
 * passes over elements without reading the blocks that it passes whole. Where a block ends is
 * hidden from the caller.
 *
 * Position counts the elements appended, read, or skipped. A failed HDF5 call, an element beyond
 * the end of the dataset, or a read call on a writing stream or the reverse, makes the stream
 * fail. Ok then returns false from that call on, Next returns T{}, and nothing more is written.
 * A caller checks Finish, or Ok, before it relies on what it read or wrote.
 */
template <typename T>
class H5Dataset1DStream
{
  static_assert(!std::is_same_v<T, bool>,
                "H5Dataset1DStream does not support bool. Use unsigned char.");

public:
  /// The number of elements of a buffer of H5_STREAM_BLOCK_BYTES.
  static constexpr std::size_t DEFAULT_BLOCK_SIZE =
    std::max<std::size_t>(1, H5_STREAM_BLOCK_BYTES / sizeof(T));

  /**
   * Creates the 1D dataset `name` of `size` elements under `id`, with the type and contiguous
   * layout that H5WriteDataset1D gives it, and returns a stream that writes it. The stream fails
   * if the dataset cannot be created. A `block_size` of 0 is taken as 1.
   */
  static H5Dataset1DStream Create(hid_t id,
                                  const std::string& name,
                                  std::uint64_t size,
                                  std::size_t block_size = DEFAULT_BLOCK_SIZE)
  {
    H5Dataset1DStream stream(true, block_size);
    const hsize_t extent = size;
    const H5IdHandle dataspace(H5Screate_simple(1, &extent, nullptr), H5Sclose);
    if (dataspace.Id() == H5I_INVALID_HID)
      return stream;
    stream.dataset_ = H5Dcreate2(
      id, name.c_str(), get_datatype<T>(), dataspace.Id(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (stream.dataset_ == H5I_INVALID_HID)
      return stream;
    stream.size_ = size;
    stream.ok_ = true;
    stream.buffer_.reserve(
      static_cast<std::size_t>(std::min<std::uint64_t>(stream.block_size_, size)));
    return stream;
  }

  /**
   * Opens the dataset `name` under `id` and returns a stream that reads it. The stream fails if
   * `name` is not a 1D dataset. A `block_size` of 0 is taken as 1.
   */
  static H5Dataset1DStream
  Open(hid_t id, const std::string& name, std::size_t block_size = DEFAULT_BLOCK_SIZE)
  {
    H5Dataset1DStream stream(false, block_size);
    stream.dataset_ = H5Dopen2(id, name.c_str(), H5P_DEFAULT);
    if (stream.dataset_ == H5I_INVALID_HID)
      return stream;
    const H5IdHandle dataspace(H5Dget_space(stream.dataset_), H5Sclose);
    if (dataspace.Id() == H5I_INVALID_HID or H5Sget_simple_extent_ndims(dataspace.Id()) != 1)
      return stream;
    const auto npoints = H5Sget_simple_extent_npoints(dataspace.Id());
    if (npoints < 0)
      return stream;
    stream.size_ = static_cast<std::uint64_t>(npoints);
    stream.ok_ = true;
    return stream;
  }

  H5Dataset1DStream(const H5Dataset1DStream&) = delete;
  H5Dataset1DStream& operator=(const H5Dataset1DStream&) = delete;
  H5Dataset1DStream& operator=(H5Dataset1DStream&&) = delete;

  H5Dataset1DStream(H5Dataset1DStream&& other) noexcept
    : writing_(other.writing_),
      ok_(std::exchange(other.ok_, false)),
      dataset_(std::exchange(other.dataset_, H5I_INVALID_HID)),
      size_(other.size_),
      position_(other.position_),
      block_size_(other.block_size_),
      buffer_(std::move(other.buffer_)),
      cursor_(std::exchange(other.cursor_, 0))
  {
    other.buffer_.clear();
  }

  /// Closes the dataset. Elements appended since the last full block are written only by Finish.
  ~H5Dataset1DStream()
  {
    if (dataset_ >= 0)
      H5Dclose(dataset_);
  }

  /// False once any call has failed.
  bool Ok() const { return ok_; }

  /// The number of elements of the dataset.
  std::uint64_t Size() const { return size_; }

  /// The number of elements appended, read, or skipped so far.
  std::uint64_t Position() const { return position_; }

  /// Writes `value` as the next element. A full buffer is written to the file.
  void Append(const T& value)
  {
    if (not writing_ or position_ >= size_)
      ok_ = false;
    Advance(1);
    if (not ok_)
      return;
    buffer_.push_back(value);
    if (buffer_.size() == block_size_)
      Flush();
  }

  /// Returns the next element, reading the next block when the buffer is used up.
  T Next()
  {
    const auto index = position_;
    if (writing_ or index >= size_)
      ok_ = false;
    Advance(1);
    if (not ok_)
      return T{};
    if (cursor_ == buffer_.size())
    {
      const auto count =
        static_cast<std::size_t>(std::min<std::uint64_t>(block_size_, size_ - index));
      buffer_.resize(count);
      cursor_ = 0;
      ok_ = Transfer(index, count, buffer_.data());
      if (not ok_)
        return T{};
    }
    return buffer_[cursor_++];
  }

  /// Passes over the next `n` elements. A block that is passed whole is not read.
  void Skip(std::uint64_t n)
  {
    if (writing_ or position_ > size_ or n > size_ - position_)
      ok_ = false;
    Advance(n);
    if (not ok_)
      return;
    if (n <= buffer_.size() - cursor_)
      cursor_ += static_cast<std::size_t>(n);
    else
    {
      // The next read starts a new block at the new position.
      buffer_.clear();
      cursor_ = 0;
    }
  }

  /**
   * Writes the elements of a writing stream that are still in the buffer. Returns true if every
   * call succeeded and the position is at the end of the dataset, so that a writer appended, or a
   * reader read and skipped, exactly the elements of the dataset.
   */
  bool Finish()
  {
    if (writing_)
      Flush();
    return ok_ and position_ == size_;
  }

private:
  H5Dataset1DStream(bool writing, std::size_t block_size)
    : writing_(writing), block_size_(std::max<std::size_t>(1, block_size))
  {
  }

  void Advance(std::uint64_t n)
  {
    position_ = n > std::numeric_limits<std::uint64_t>::max() - position_
                  ? std::numeric_limits<std::uint64_t>::max()
                  : position_ + n;
  }

  /// Writes the buffer to the elements that precede the position.
  void Flush()
  {
    if (ok_ and not buffer_.empty())
      ok_ = Transfer(position_ - buffer_.size(), buffer_.size(), buffer_.data());
    buffer_.clear();
  }

  /// Writes or reads the `count` elements of the dataset that start at `first`.
  bool Transfer(std::uint64_t first, std::size_t count, T* data) const
  {
    const hsize_t start = first;
    const hsize_t block = count;
    const H5IdHandle file_space(H5Dget_space(dataset_), H5Sclose);
    const H5IdHandle memory_space(H5Screate_simple(1, &block, nullptr), H5Sclose);
    if (file_space.Id() == H5I_INVALID_HID or memory_space.Id() == H5I_INVALID_HID or
        H5Sselect_hyperslab(file_space.Id(), H5S_SELECT_SET, &start, nullptr, &block, nullptr) < 0)
      return false;
    const auto status =
      writing_
        ? H5Dwrite(
            dataset_, get_datatype<T>(), memory_space.Id(), file_space.Id(), H5P_DEFAULT, data)
        : H5Dread(
            dataset_, get_datatype<T>(), memory_space.Id(), file_space.Id(), H5P_DEFAULT, data);
    return status >= 0;
  }

  bool writing_;
  bool ok_ = false;
  hid_t dataset_ = H5I_INVALID_HID;
  std::uint64_t size_ = 0;
  std::uint64_t position_ = 0;
  std::size_t block_size_;
  std::vector<T> buffer_;
  /// The index in the buffer of the next element to read.
  std::size_t cursor_ = 0;
};

template <typename T>
bool
H5ReadDataset2D(hid_t id, const std::string& name, std::vector<std::vector<T>>& data)
{
  static_assert(
    !std::is_same_v<T, bool>,
    "H5ReadDataset2D does not support std::vector<std::vector<bool>>. Use unsigned char.");

  bool success = false;
  data.clear();

  auto dataset = H5Dopen2(id, name.c_str(), H5P_DEFAULT);
  if (dataset == H5I_INVALID_HID)
    return false;

  auto dataspace = H5Dget_space(dataset);
  if (dataspace != H5I_INVALID_HID)
  {
    const int rank = H5Sget_simple_extent_ndims(dataspace);
    if (rank == 2)
    {
      hsize_t dims[2] = {0, 0};
      if (H5Sget_simple_extent_dims(dataspace, dims, nullptr) >= 0)
      {
        auto n0 = static_cast<size_t>(dims[0]);
        auto n1 = static_cast<size_t>(dims[1]);
        std::vector<T> flat_data(n0 * n1);
        if (flat_data.empty() or
            H5Dread(dataset, get_datatype<T>(), H5S_ALL, H5S_ALL, H5P_DEFAULT, flat_data.data()) >=
              0)
        {
          data.assign(n0, std::vector<T>(n1));
          for (size_t i = 0; i < n0; ++i)
            for (size_t j = 0; j < n1; ++j)
              data[i][j] = flat_data[i * n1 + j];
          success = true;
        }
      }
    }
    H5Sclose(dataspace);
  }

  H5Dclose(dataset);
  return success;
}

template <typename T>
bool
H5ReadAttribute(hid_t id, const std::string& name, T& value)
{
  bool success = false;

  if (H5Aexists(id, name.c_str()) > 0)
  {
    auto attribute = H5Aopen(id, name.c_str(), H5P_DEFAULT);
    if (attribute != H5I_INVALID_HID)
    {
      // A larger attribute would be read past the end of value.
      if (H5AttributeHasOneElement(attribute) and
          H5Aread(attribute, get_datatype<T>(), &value) >= 0)
        success = true;
      H5Aclose(attribute);
    }
  }

  return success;
}

template <>
inline bool
H5ReadAttribute<std::string>(hid_t id, const std::string& name, std::string& value)
{
  // NOTE: This implementation assumes the attribute was written as a
  // fixed-length C string and pads with a NUL terminator.

  bool success = false;

  if (H5Aexists(id, name.c_str()) <= 0)
    return false;

  auto attribute = H5Aopen(id, name.c_str(), H5P_DEFAULT);
  if (attribute == H5I_INVALID_HID)
    return false;

  auto size = static_cast<size_t>(H5Aget_storage_size(attribute));
  hid_t string_type = H5Tcopy(H5T_C_S1);
  if (string_type >= 0)
  {
    if (size == 0)
    {
      value.clear();
      success = true;
    }
    else
    {
      H5Tset_size(string_type, size + 1);
      H5Tset_strpad(string_type, H5T_STR_NULLTERM);
      std::vector<char> buffer(size + 1, '\0');
      if (H5Aread(attribute, string_type, buffer.data()) >= 0)
      {
        value = buffer.data();
        success = true;
      }
    }
    H5Tclose(string_type);
  }
  H5Aclose(attribute);

  return success;
}

template <>
inline bool
H5ReadAttribute<bool>(hid_t id, const std::string& name, bool& value)
{
  bool success = false;

  if (H5Aexists(id, name.c_str()) <= 0)
    return false;

  auto attribute = H5Aopen(id, name.c_str(), H5P_DEFAULT);
  if (attribute == H5I_INVALID_HID)
    return false;

  unsigned char tmp = 0;
  if (H5AttributeHasOneElement(attribute) and H5Aread(attribute, H5T_NATIVE_UCHAR, &tmp) >= 0)
  {
    value = static_cast<bool>(tmp);
    success = true;
  }
  H5Aclose(attribute);

  return success;
}

template <typename T>
bool
H5ReadGroupAttribute(hid_t id, const std::string& group_id, const std::string& name, T& value)
{
  bool success = false;

  auto group = H5Gopen2(id, group_id.c_str(), H5P_DEFAULT);
  if (group != H5I_INVALID_HID)
  {
    success = H5ReadAttribute<T>(group, name, value);
    H5Gclose(group);
  }

  return success;
}

template <>
inline bool
H5ReadGroupAttribute<std::string>(hid_t id,
                                  const std::string& group_id,
                                  const std::string& name,
                                  std::string& value)
{
  bool success = false;

  auto group = H5Gopen2(id, group_id.c_str(), H5P_DEFAULT);
  if (group != H5I_INVALID_HID)
  {
    success = H5ReadAttribute<std::string>(group, name, value);
    H5Gclose(group);
  }

  return success;
}

template <>
inline bool
H5ReadGroupAttribute<bool>(hid_t id,
                           const std::string& group_id,
                           const std::string& name,
                           bool& value)
{
  bool success = false;

  auto group = H5Gopen2(id, group_id.c_str(), H5P_DEFAULT);
  if (group != H5I_INVALID_HID)
  {
    success = H5ReadAttribute<bool>(group, name, value);
    H5Gclose(group);
  }

  return success;
}

} // namespace opensn
