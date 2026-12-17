// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/runtime.h"
#include "framework/utils/hdf_utils.h"
#include "gtest/gtest.h"
#include <array>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <string>
#include <system_error>
#include <utility>
#include <vector>
#include <unistd.h>

using namespace opensn;

namespace
{

/// Removes a file when it goes out of scope, also when a test assertion returns early.
class TemporaryFile
{
public:
  explicit TemporaryFile(std::filesystem::path path) : path_(std::move(path)) {}
  TemporaryFile(const TemporaryFile&) = delete;
  TemporaryFile& operator=(const TemporaryFile&) = delete;
  TemporaryFile(TemporaryFile&&) = delete;
  TemporaryFile& operator=(TemporaryFile&&) = delete;
  ~TemporaryFile()
  {
    std::error_code error;
    std::filesystem::remove(path_, error);
  }

  std::string Name() const { return path_.string(); }

private:
  std::filesystem::path path_;
};

/// Write an attribute of the given number of unsigned int elements.
void
WriteArrayAttribute(hid_t id, const std::string& name, const std::array<unsigned int, 3>& values)
{
  const hsize_t size = values.size();
  const hid_t dataspace = H5Screate_simple(1, &size, nullptr);
  ASSERT_NE(dataspace, H5I_INVALID_HID);
  const hid_t attribute =
    H5Acreate2(id, name.c_str(), H5T_NATIVE_UINT, dataspace, H5P_DEFAULT, H5P_DEFAULT);
  ASSERT_NE(attribute, H5I_INVALID_HID);
  EXPECT_GE(H5Awrite(attribute, H5T_NATIVE_UINT, values.data()), 0);
  H5Aclose(attribute);
  H5Sclose(dataspace);
}

/// Write a one-element attribute with a simple, not scalar, dataspace.
void
WriteOneElementAttribute(hid_t id, const std::string& name, unsigned int value)
{
  const hsize_t size = 1;
  const hid_t dataspace = H5Screate_simple(1, &size, nullptr);
  ASSERT_NE(dataspace, H5I_INVALID_HID);
  const hid_t attribute =
    H5Acreate2(id, name.c_str(), H5T_NATIVE_UINT, dataspace, H5P_DEFAULT, H5P_DEFAULT);
  ASSERT_NE(attribute, H5I_INVALID_HID);
  EXPECT_GE(H5Awrite(attribute, H5T_NATIVE_UINT, &value), 0);
  H5Aclose(attribute);
  H5Sclose(dataspace);
}

} // namespace

/// A scalar attribute read must reject an attribute with more than one element instead of writing
/// past the end of the value.
TEST(HDFUtils, ReadAttributeRejectsArrays)
{
  const auto file_name =
    (std::filesystem::temp_directory_path() / ("opensn_hdf_utils_" + std::to_string(getpid()) +
                                               "_r" + std::to_string(mpi_comm.rank()) + ".h5"))
      .string();
  {
    const H5FileHandle file(H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
    ASSERT_GE(file.Id(), 0);
    ASSERT_TRUE(H5CreateAttribute<unsigned int>(file.Id(), "scalar", 7U));
    WriteOneElementAttribute(file.Id(), "one", 5U);
    WriteArrayAttribute(file.Id(), "array", {1U, 2U, 3U});
  }
  {
    const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
    ASSERT_GE(file.Id(), 0);

    unsigned int value = 0;
    EXPECT_TRUE(H5ReadAttribute<unsigned int>(file.Id(), "scalar", value));
    EXPECT_EQ(value, 7U);
    EXPECT_TRUE(H5ReadAttribute<unsigned int>(file.Id(), "one", value));
    EXPECT_EQ(value, 5U);

    // The value is the first element of a buffer of three, so a read of the whole attribute stays
    // in bounds and is detected by the return value and the untouched elements.
    std::array<unsigned int, 3> buffer = {0U, 0U, 0U};
    EXPECT_FALSE(H5ReadAttribute<unsigned int>(file.Id(), "array", buffer[0]));
    EXPECT_EQ(buffer, (std::array<unsigned int, 3>{0U, 0U, 0U}));
    EXPECT_FALSE(H5ReadOptionalAttribute<unsigned int>(file.Id(), "array", buffer[0]));
    EXPECT_EQ(buffer, (std::array<unsigned int, 3>{0U, 0U, 0U}));

    bool flag = false;
    EXPECT_FALSE(H5ReadAttribute<bool>(file.Id(), "array", flag));

    // A missing optional attribute leaves the value unchanged.
    value = 11U;
    EXPECT_TRUE(H5ReadOptionalAttribute<unsigned int>(file.Id(), "missing", value));
    EXPECT_EQ(value, 11U);
  }
  std::filesystem::remove(file_name);
}

/// A ranged read returns the elements of the ranges, in order, and rejects ranges that are out of
/// order, overlap, or extend past the end of the dataset. Ranges with no elements are ignored.
TEST(HDFUtils, ReadDataset1DRanges)
{
  const TemporaryFile temporary_file(std::filesystem::temp_directory_path() /
                                     ("opensn_hdf_ranges_" + std::to_string(getpid()) + "_r" +
                                      std::to_string(mpi_comm.rank()) + ".h5"));
  const auto file_name = temporary_file.Name();
  std::vector<double> values(10);
  for (size_t i = 0; i < values.size(); ++i)
    values[i] = 0.5 + static_cast<double>(i);
  {
    const H5FileHandle file(H5Fcreate(file_name.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
    ASSERT_GE(file.Id(), 0);
    ASSERT_TRUE(H5WriteDataset1D<double>(file.Id(), "values", values));
    ASSERT_TRUE(H5WriteDataset1D<double>(file.Id(), "empty", {}));
  }
  {
    const H5FileHandle file(H5Fopen(file_name.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
    ASSERT_GE(file.Id(), 0);
    using Ranges = std::vector<std::pair<std::uint64_t, std::uint64_t>>;
    std::vector<double> data;

    EXPECT_TRUE(
      H5ReadDataset1DRanges<double>(file.Id(), "values", Ranges{{1, 2}, {3, 1}, {7, 3}}, data));
    EXPECT_EQ(data, (std::vector<double>{1.5, 2.5, 3.5, 7.5, 8.5, 9.5}));

    // Empty ranges are skipped, and no ranges give no elements.
    EXPECT_TRUE(
      H5ReadDataset1DRanges<double>(file.Id(), "values", Ranges{{4, 0}, {0, 1}, {10, 0}}, data));
    EXPECT_EQ(data, (std::vector<double>{0.5}));
    EXPECT_TRUE(H5ReadDataset1DRanges<double>(file.Id(), "values", Ranges{{11, 0}, {0, 1}}, data));
    EXPECT_EQ(data, (std::vector<double>{0.5}));
    EXPECT_TRUE(H5ReadDataset1DRanges<double>(file.Id(), "values", Ranges{}, data));
    EXPECT_TRUE(data.empty());
    EXPECT_TRUE(H5ReadDataset1DRanges<double>(file.Id(), "empty", Ranges{}, data));
    EXPECT_TRUE(data.empty());

    EXPECT_TRUE(H5ReadDataset1DRanges<double>(file.Id(), "values", Ranges{{0, 10}}, data));
    EXPECT_EQ(data, values);

    // Out of order, overlapping, past the end, and missing datasets leave data empty.
    EXPECT_FALSE(H5ReadDataset1DRanges<double>(file.Id(), "values", Ranges{{5, 1}, {2, 1}}, data));
    EXPECT_TRUE(data.empty());
    EXPECT_FALSE(H5ReadDataset1DRanges<double>(file.Id(), "values", Ranges{{2, 3}, {4, 1}}, data));
    EXPECT_FALSE(H5ReadDataset1DRanges<double>(file.Id(), "values", Ranges{{8, 3}}, data));
    EXPECT_FALSE(
      H5ReadDataset1DRanges<double>(file.Id(), "values", Ranges{{11, 0}, {12, 1}}, data));
    EXPECT_FALSE(H5ReadDataset1DRanges<double>(
      file.Id(), "values", Ranges{{1, std::numeric_limits<std::uint64_t>::max()}}, data));
    EXPECT_FALSE(H5ReadDataset1DRanges<double>(file.Id(), "missing", Ranges{{0, 1}}, data));
    EXPECT_TRUE(data.empty());
  }
}

/// A read of more disjoint ranges than one selection holds, every other element of a long
/// dataset, returns all of them in order.
TEST(HDFUtils, ReadDataset1DRangesInBatches)
{
  const TemporaryFile temporary_file(std::filesystem::temp_directory_path() /
                                     ("opensn_hdf_batches_" + std::to_string(getpid()) + "_r" +
                                      std::to_string(mpi_comm.rank()) + ".h5"));
  constexpr std::uint64_t num_ranges = 5000;
  std::vector<std::uint64_t> values(2 * num_ranges);
  for (std::uint64_t i = 0; i < values.size(); ++i)
    values[i] = 3 * i + 1;
  {
    const H5FileHandle file(
      H5Fcreate(temporary_file.Name().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
    ASSERT_GE(file.Id(), 0);
    ASSERT_TRUE(H5WriteDataset1D<std::uint64_t>(file.Id(), "values", values));
  }
  const H5FileHandle file(H5Fopen(temporary_file.Name().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
  ASSERT_GE(file.Id(), 0);
  std::vector<std::pair<std::uint64_t, std::uint64_t>> ranges;
  std::vector<std::uint64_t> expected;
  for (std::uint64_t r = 0; r < num_ranges; ++r)
  {
    ranges.emplace_back(2 * r + 1, 1);
    expected.push_back(values[2 * r + 1]);
  }
  std::vector<std::uint64_t> data;
  EXPECT_TRUE(H5ReadDataset1DRanges<std::uint64_t>(file.Id(), "values", ranges, data));
  EXPECT_EQ(data, expected);
}

namespace
{

/// A file of this rank in the temporary directory, removed at the end of the test.
std::filesystem::path
StreamTestPath(const std::string& name)
{
  return std::filesystem::temp_directory_path() /
         ("opensn_hdf_stream_" + name + "_" + std::to_string(getpid()) + "_r" +
          std::to_string(mpi_comm.rank()) + ".h5");
}

/// Distinct, exactly representable values.
std::vector<double>
StreamValues(std::size_t size)
{
  std::vector<double> values(size);
  for (std::size_t i = 0; i < size; ++i)
    values[i] = 0.25 + 3.0 * static_cast<double>(i);
  return values;
}

/// Buffers of one element, of a divisor of the dataset size, of a non-divisor, and of more than
/// the dataset, for a dataset of 21 elements.
constexpr std::array<std::size_t, 4> stream_block_sizes = {1, 7, 4, 50};
constexpr std::size_t stream_size = 21;

} // namespace

/// The default buffer is 1 MiB.
TEST(HDFUtils, StreamDefaultBlockSize)
{
  EXPECT_EQ(H5Dataset1DStream<double>::DEFAULT_BLOCK_SIZE, std::size_t{1} << 17U);
  EXPECT_EQ(H5Dataset1DStream<std::uint64_t>::DEFAULT_BLOCK_SIZE, std::size_t{1} << 17U);
  EXPECT_EQ(H5Dataset1DStream<unsigned char>::DEFAULT_BLOCK_SIZE, std::size_t{1} << 20U);
}

/// A dataset written through a stream reads back whole with H5ReadDataset1D, and a dataset written
/// whole with H5WriteDataset1D reads back through a stream, for every block size.
TEST(HDFUtils, StreamRoundTrip)
{
  const TemporaryFile temporary_file(StreamTestPath("round_trip"));
  const auto values = StreamValues(stream_size);
  std::vector<std::uint64_t> ids(stream_size);
  for (std::size_t i = 0; i < ids.size(); ++i)
    ids[i] = (std::uint64_t{1} << 40U) + 5 * i;
  {
    const H5FileHandle file(
      H5Fcreate(temporary_file.Name().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
    ASSERT_GE(file.Id(), 0);
    ASSERT_TRUE(H5WriteDataset1D<double>(file.Id(), "whole", values));
    for (const auto block_size : stream_block_sizes)
    {
      const auto suffix = std::to_string(block_size);
      auto stream =
        H5Dataset1DStream<double>::Create(file.Id(), "streamed_" + suffix, stream_size, block_size);
      auto id_stream = H5Dataset1DStream<std::uint64_t>::Create(
        file.Id(), "ids_" + suffix, stream_size, block_size);
      ASSERT_TRUE(stream.Ok());
      EXPECT_EQ(stream.Size(), stream_size);
      for (std::size_t i = 0; i < stream_size; ++i)
      {
        EXPECT_EQ(stream.Position(), i);
        stream.Append(values[i]);
        id_stream.Append(ids[i]);
      }
      EXPECT_TRUE(stream.Ok());
      EXPECT_TRUE(stream.Finish());
      EXPECT_TRUE(id_stream.Finish());
    }
  }

  const H5FileHandle file(H5Fopen(temporary_file.Name().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
  ASSERT_GE(file.Id(), 0);
  for (const auto block_size : stream_block_sizes)
  {
    const auto suffix = std::to_string(block_size);
    std::vector<double> read_whole;
    EXPECT_TRUE(H5ReadDataset1D<double>(file.Id(), "streamed_" + suffix, read_whole));
    EXPECT_EQ(read_whole, values) << "block size " << block_size;
    std::vector<std::uint64_t> read_ids;
    EXPECT_TRUE(H5ReadDataset1D<std::uint64_t>(file.Id(), "ids_" + suffix, read_ids));
    EXPECT_EQ(read_ids, ids) << "block size " << block_size;

    auto stream = H5Dataset1DStream<double>::Open(file.Id(), "whole", block_size);
    ASSERT_TRUE(stream.Ok());
    EXPECT_EQ(stream.Size(), stream_size);
    std::vector<double> read_streamed(stream_size);
    for (auto& value : read_streamed)
      value = stream.Next();
    EXPECT_EQ(read_streamed, values) << "block size " << block_size;
    EXPECT_TRUE(stream.Finish());
  }
}

/// An empty dataset is created and read like any other, and has no element to read.
TEST(HDFUtils, StreamEmptyDataset)
{
  const TemporaryFile temporary_file(StreamTestPath("empty"));
  {
    const H5FileHandle file(
      H5Fcreate(temporary_file.Name().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
    ASSERT_GE(file.Id(), 0);
    auto stream = H5Dataset1DStream<double>::Create(file.Id(), "empty", 0);
    EXPECT_TRUE(stream.Ok());
    EXPECT_TRUE(stream.Finish());
  }
  const H5FileHandle file(H5Fopen(temporary_file.Name().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
  ASSERT_GE(file.Id(), 0);
  std::uint64_t size = 1;
  EXPECT_TRUE(H5GetDataset1DSize(file.Id(), "empty", size));
  EXPECT_EQ(size, 0U);

  auto stream = H5Dataset1DStream<double>::Open(file.Id(), "empty");
  EXPECT_TRUE(stream.Ok());
  EXPECT_EQ(stream.Size(), 0U);
  EXPECT_TRUE(stream.Finish());
  EXPECT_EQ(stream.Next(), 0.0);
  EXPECT_FALSE(stream.Ok());
  EXPECT_FALSE(stream.Finish());
}

/// A writer that appends fewer or more elements than the dataset has fails, for every block size.
TEST(HDFUtils, StreamWrongAppendCount)
{
  const TemporaryFile temporary_file(StreamTestPath("append_count"));
  const H5FileHandle file(
    H5Fcreate(temporary_file.Name().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  ASSERT_GE(file.Id(), 0);
  const auto values = StreamValues(stream_size + 1);
  for (const auto block_size : stream_block_sizes)
  {
    const auto suffix = std::to_string(block_size);
    auto too_few =
      H5Dataset1DStream<double>::Create(file.Id(), "few_" + suffix, stream_size, block_size);
    for (std::size_t i = 0; i + 1 < stream_size; ++i)
      too_few.Append(values[i]);
    EXPECT_TRUE(too_few.Ok());
    EXPECT_FALSE(too_few.Finish()) << "block size " << block_size;

    auto too_many =
      H5Dataset1DStream<double>::Create(file.Id(), "many_" + suffix, stream_size, block_size);
    for (std::size_t i = 0; i < stream_size + 1; ++i)
      too_many.Append(values[i]);
    EXPECT_FALSE(too_many.Ok());
    EXPECT_EQ(too_many.Position(), stream_size + 1);
    EXPECT_FALSE(too_many.Finish()) << "block size " << block_size;
  }
}

/// Skip passes over elements within a block, across blocks, and to the end, after which the
/// stream is finished. Skipping past the end fails.
TEST(HDFUtils, StreamSkip)
{
  const TemporaryFile temporary_file(StreamTestPath("skip"));
  const auto values = StreamValues(stream_size);
  {
    const H5FileHandle file(
      H5Fcreate(temporary_file.Name().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
    ASSERT_GE(file.Id(), 0);
    ASSERT_TRUE(H5WriteDataset1D<double>(file.Id(), "values", values));
  }
  const H5FileHandle file(H5Fopen(temporary_file.Name().c_str(), H5F_ACC_RDONLY, H5P_DEFAULT));
  ASSERT_GE(file.Id(), 0);
  for (const auto block_size : stream_block_sizes)
  {
    SCOPED_TRACE("block size " + std::to_string(block_size));
    auto stream = H5Dataset1DStream<double>::Open(file.Id(), "values", block_size);
    EXPECT_EQ(stream.Next(), values[0]);
    stream.Skip(0);
    EXPECT_EQ(stream.Next(), values[1]);
    stream.Skip(1);
    EXPECT_EQ(stream.Next(), values[3]);
    stream.Skip(9);
    EXPECT_EQ(stream.Position(), 13U);
    EXPECT_EQ(stream.Next(), values[13]);
    EXPECT_EQ(stream.Next(), values[14]);
    stream.Skip(stream_size - 15);
    EXPECT_EQ(stream.Position(), stream_size);
    EXPECT_TRUE(stream.Finish());

    // A skip from the start to the end, with nothing read.
    auto skip_all = H5Dataset1DStream<double>::Open(file.Id(), "values", block_size);
    skip_all.Skip(stream_size);
    EXPECT_TRUE(skip_all.Finish());

    auto past_end = H5Dataset1DStream<double>::Open(file.Id(), "values", block_size);
    EXPECT_EQ(past_end.Next(), values[0]);
    past_end.Skip(stream_size);
    EXPECT_FALSE(past_end.Ok());
    EXPECT_FALSE(past_end.Finish());

    auto huge_skip = H5Dataset1DStream<double>::Open(file.Id(), "values", block_size);
    huge_skip.Next();
    huge_skip.Skip(std::numeric_limits<std::uint64_t>::max());
    EXPECT_FALSE(huge_skip.Ok());
    EXPECT_EQ(huge_skip.Next(), 0.0);
  }
}

/// A read past the end fails and returns T{}, as do a read from a writing stream and a write to a
/// reading stream.
TEST(HDFUtils, StreamMisuse)
{
  const TemporaryFile temporary_file(StreamTestPath("misuse"));
  const H5FileHandle file(
    H5Fcreate(temporary_file.Name().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  ASSERT_GE(file.Id(), 0);
  ASSERT_TRUE(H5WriteDataset1D<double>(file.Id(), "values", StreamValues(3)));

  auto reader = H5Dataset1DStream<double>::Open(file.Id(), "values", 2);
  for (int i = 0; i < 3; ++i)
    reader.Next();
  EXPECT_TRUE(reader.Ok());
  EXPECT_EQ(reader.Next(), 0.0);
  EXPECT_FALSE(reader.Ok());

  auto writing_reader = H5Dataset1DStream<double>::Create(file.Id(), "written", 3);
  EXPECT_EQ(writing_reader.Next(), 0.0);
  EXPECT_FALSE(writing_reader.Ok());

  auto reading_writer = H5Dataset1DStream<double>::Open(file.Id(), "values");
  reading_writer.Append(1.0);
  EXPECT_FALSE(reading_writer.Ok());

  // A dataset cannot be created twice.
  auto duplicate = H5Dataset1DStream<double>::Create(file.Id(), "values", 3);
  EXPECT_FALSE(duplicate.Ok());
  EXPECT_FALSE(duplicate.Finish());
}

/// Open fails for a missing name, a 2D dataset, an attribute, and a group.
TEST(HDFUtils, StreamOpenRejectsOtherObjects)
{
  const TemporaryFile temporary_file(StreamTestPath("open"));
  const H5FileHandle file(
    H5Fcreate(temporary_file.Name().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  ASSERT_GE(file.Id(), 0);
  {
    const std::array<hsize_t, 2> dims = {2, 3};
    const H5IdHandle space(H5Screate_simple(2, dims.data(), nullptr), H5Sclose);
    ASSERT_GE(space.Id(), 0);
    const H5IdHandle dataset(
      H5Dcreate2(
        file.Id(), "matrix", H5T_NATIVE_DOUBLE, space.Id(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
      H5Dclose);
    ASSERT_GE(dataset.Id(), 0);
  }
  ASSERT_TRUE(H5CreateAttribute<double>(file.Id(), "attribute", 1.5));
  ASSERT_TRUE(H5CreateGroup(file.Id(), "group"));

  for (const auto* name : {"missing", "matrix", "attribute", "group"})
  {
    auto stream = H5Dataset1DStream<double>::Open(file.Id(), name);
    EXPECT_FALSE(stream.Ok()) << name;
    EXPECT_EQ(stream.Next(), 0.0) << name;
    EXPECT_FALSE(stream.Finish()) << name;
  }
}

/// A moved stream carries the dataset and its position, and the stream it was moved from fails.
TEST(HDFUtils, StreamMove)
{
  const TemporaryFile temporary_file(StreamTestPath("move"));
  const auto values = StreamValues(stream_size);
  const H5FileHandle file(
    H5Fcreate(temporary_file.Name().c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT));
  ASSERT_GE(file.Id(), 0);
  {
    auto first = H5Dataset1DStream<double>::Create(file.Id(), "values", stream_size, 4);
    for (std::size_t i = 0; i < 6; ++i)
      first.Append(values[i]);
    auto second = std::move(first);
    EXPECT_FALSE(first.Ok()); // NOLINT(bugprone-use-after-move)
    EXPECT_EQ(second.Position(), 6U);
    for (std::size_t i = 6; i < stream_size; ++i)
      second.Append(values[i]);
    EXPECT_TRUE(second.Finish());
  }
  std::vector<double> read;
  EXPECT_TRUE(H5ReadDataset1D<double>(file.Id(), "values", read));
  EXPECT_EQ(read, values);
}
