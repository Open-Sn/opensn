// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/data_types/parallel_vector/parallel_stl_vector.h"
#include "framework/data_types/byte_array.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/utils/error.h"
#include "framework/logging/log.h"
#include "framework/mpi/mpi_utils.h"
#include <petsc.h>
#include <sstream>
#include <stdexcept>
#include <cmath>
#include <algorithm>

namespace mpi = mpicpp_lite;

namespace opensn
{

ParallelSTLVector::ParallelSTLVector(const uint64_t local_size,
                                     const uint64_t global_size,
                                     const mpi::Communicator& communicator)
  : ParallelVector(local_size, global_size, communicator),
    extents_(DefineExtents(local_size, process_count_, communicator)),
    values_(local_size_, 0.0)
{
}

ParallelSTLVector::ParallelSTLVector(const ParallelSTLVector& other)
  : ParallelVector(other), extents_(other.extents_), values_(other.values_)
{
}

std::unique_ptr<ParallelVector>
ParallelSTLVector::MakeCopy() const
{
  return std::make_unique<ParallelSTLVector>(*this);
}

std::unique_ptr<ParallelVector>
ParallelSTLVector::MakeClone() const
{
  auto new_vec = std::make_unique<ParallelSTLVector>(*this);

  new_vec->Set(0.0);

  return new_vec;
}

double*
ParallelSTLVector::GetData()
{
  return values_.data();
}
const double*
ParallelSTLVector::GetData() const
{
  return values_.data();
}

const std::vector<double>&
ParallelSTLVector::GetLocalSTLData() const
{
  return values_;
}

std::vector<double>&
ParallelSTLVector::GetLocalSTLData()
{
  return values_;
}

std::vector<double>
ParallelSTLVector::MakeLocalVector()
{
  return {values_.begin(), values_.begin() + static_cast<int64_t>(local_size_)};
}

double
ParallelSTLVector::operator[](const uint64_t local_id) const
{
  OpenSnInvalidArgumentIf(local_id >= values_.size(),
                          "Parallel vector: Local index " + std::to_string(local_id) +
                            " is out of range. The local size is " +
                            std::to_string(values_.size()) + ".");

  return values_[local_id];
}

double&
ParallelSTLVector::operator[](const uint64_t local_id)
{
  OpenSnInvalidArgumentIf(local_id >= values_.size(),
                          "Parallel vector: Local index " + std::to_string(local_id) +
                            " is out of range. The local size is " +
                            std::to_string(values_.size()) + ".");

  return values_[local_id];
}

void
ParallelSTLVector::Set(const double value)
{
  values_.assign(values_.size(), value);
}

void
ParallelSTLVector::Set(const std::vector<double>& local_vector)
{
  OpenSnInvalidArgumentIf(
    local_vector.size() < local_size_,
    "Parallel vector: The local vector has " + std::to_string(local_vector.size()) +
      " values, fewer than the local size " + std::to_string(local_size_) + ".");

  // We cannot assign values = local_vector because this might
  // destroy the internals of a ghosted vector
  std::copy(local_vector.begin(),
            local_vector.begin() + static_cast<int64_t>(local_size_),
            values_.begin());
}

void
ParallelSTLVector::BlockSet(const std::vector<double>& y,
                            uint64_t local_offset,
                            uint64_t num_values)
{
  OpenSnInvalidArgumentIf(y.size() < num_values,
                          "Parallel vector: The source vector has " + std::to_string(y.size()) +
                            " values, fewer than the " + std::to_string(num_values) + " to set.");

  const auto local_end = local_offset + num_values;
  OpenSnInvalidArgumentIf(local_end > local_size_,
                          "Parallel vector: The destination block ends at local index " +
                            std::to_string(local_end) + ", beyond the local size " +
                            std::to_string(local_size_) + ".");

  std::copy(y.begin(),
            y.begin() + static_cast<long>(num_values),
            values_.begin() + static_cast<long>(local_offset));
}

void
ParallelSTLVector::CopyLocalValues(const ParallelVector& y)
{
  OpenSnLogicalErrorIf(y.GetLocalSize() != local_size_,
                       "Parallel vector: The vectors have different local sizes (" +
                         std::to_string(local_size_) + " and " + std::to_string(y.GetLocalSize()) +
                         ").");
  OpenSnLogicalErrorIf(y.GetGlobalSize() != global_size_,
                       "Parallel vector: The vectors have different global sizes (" +
                         std::to_string(global_size_) + " and " +
                         std::to_string(y.GetGlobalSize()) + ").");

  // This prevents us from unnecessarily going through the operator[]
  // of y, which again applies bounds checking
  const double* y_data = y.GetData();

  std::copy(y_data, y_data + local_size_, values_.begin());
}

void
ParallelSTLVector::CopyLocalValues(Vec y)
{
  PetscInt n = 0;
  OpenSnPETScCall(VecGetLocalSize(y, &n));

  OpenSnInvalidArgumentIf(std::cmp_less(n, local_size_),
                          "Parallel vector: The PETSc vector has " + std::to_string(n) +
                            " local values, fewer than the local size " +
                            std::to_string(local_size_) + ".");

  const PetscScalar* x = nullptr;
  OpenSnPETScCall(VecGetArrayRead(y, &x));
  std::copy(x, x + n, values_.begin());
  OpenSnPETScCall(VecRestoreArrayRead(y, &x));
}

void
ParallelSTLVector::BlockCopyLocalValues(const ParallelVector& y,
                                        uint64_t y_offset,
                                        uint64_t local_offset,
                                        uint64_t num_values)
{
  OpenSnInvalidArgumentIf(y_offset < 0,
                          "Parallel vector: The source offset of a block copy is negative.");
  OpenSnInvalidArgumentIf(local_offset < 0,
                          "Parallel vector: The destination offset of a block copy is negative.");

  const auto y_end = y_offset + num_values;
  const auto local_end = local_offset + num_values;

  OpenSnInvalidArgumentIf(y_end > y.GetLocalSize(),
                          "Parallel vector: The source block ends at local index " +
                            std::to_string(y_end) + ", beyond the source local size " +
                            std::to_string(y.GetLocalSize()) + ".");

  OpenSnInvalidArgumentIf(local_end > local_size_,
                          "Parallel vector: The destination block ends at local index " +
                            std::to_string(local_end) + ", beyond the local size " +
                            std::to_string(local_size_) + ".");

  // This prevents us from unnecessarily going through the operator[]
  // of y, which again applies bounds checking
  const double* y_data = y.GetData();

  std::copy(y_data + y_offset,
            y_data + y_offset + num_values,
            values_.begin() + static_cast<long>(local_offset));
}

void
ParallelSTLVector::BlockCopyLocalValues(Vec y,
                                        uint64_t y_offset,
                                        uint64_t local_offset,
                                        uint64_t num_values)
{
  OpenSnInvalidArgumentIf(y_offset < 0,
                          "Parallel vector: The source offset of a block copy is negative.");
  OpenSnInvalidArgumentIf(local_offset < 0,
                          "Parallel vector: The destination offset of a block copy is negative.");

  const auto y_end = static_cast<PetscInt>(y_offset + num_values);
  const auto local_end = local_offset + num_values;

  PetscInt y_local_size = 0;
  OpenSnPETScCall(VecGetLocalSize(y, &y_local_size));

  OpenSnInvalidArgumentIf(y_end > y_local_size,
                          "Parallel vector: The source block ends at local index " +
                            std::to_string(y_end) + ", beyond the source local size " +
                            std::to_string(y_local_size) + ".");

  OpenSnInvalidArgumentIf(local_end > local_size_,
                          "Parallel vector: The destination block ends at local index " +
                            std::to_string(local_end) + ", beyond the local size " +
                            std::to_string(local_size_) + ".");

  const PetscScalar* y_data = nullptr;
  OpenSnPETScCall(VecGetArrayRead(y, &y_data));

  std::copy(y_data + y_offset,
            y_data + y_offset + num_values,
            values_.begin() + static_cast<long>(local_offset));

  OpenSnPETScCall(VecRestoreArrayRead(y, &y_data));
}

void
ParallelSTLVector::SetValue(const uint64_t global_id, const double value, const VecOpType op_type)
{
  OpenSnInvalidArgumentIf(global_id >= global_size_,
                          "Parallel vector: Global index " + std::to_string(global_id) +
                            " is out of range. The global size is " + std::to_string(global_size_) +
                            ".");

  auto& op_cache = op_type == VecOpType::SET_VALUE ? set_cache_ : add_cache_;
  op_cache.emplace_back(global_id, value);
}

void
ParallelSTLVector::SetValues(const std::vector<uint64_t>& global_ids,
                             const std::vector<double>& values,
                             const VecOpType op_type)
{
  OpenSnInvalidArgumentIf(global_ids.size() != values.size(),
                          "Parallel vector: The numbers of indices (" +
                            std::to_string(global_ids.size()) + ") and values (" +
                            std::to_string(values.size()) + ") differ.");

  auto& op_cache = op_type == VecOpType::SET_VALUE ? set_cache_ : add_cache_;
  for (size_t i = 0; i < global_ids.size(); ++i)
  {
    const auto& global_id = global_ids[i];
    OpenSnInvalidArgumentIf(global_id >= global_size_,
                            "Parallel vector: Global index " + std::to_string(global_id) +
                              " is out of range. The global size is " +
                              std::to_string(global_size_) + ".");
    op_cache.emplace_back(global_id, values[i]);
  }
}

void
ParallelSTLVector::operator+=(const ParallelVector& y)
{
  OpenSnLogicalErrorIf(y.GetLocalSize() != local_size_,
                       "Parallel vector: The vectors have different local sizes (" +
                         std::to_string(local_size_) + " and " + std::to_string(y.GetLocalSize()) +
                         ").");
  OpenSnLogicalErrorIf(y.GetGlobalSize() != global_size_,
                       "Parallel vector: The vectors have different global sizes (" +
                         std::to_string(global_size_) + " and " +
                         std::to_string(y.GetGlobalSize()) + ").");

  // This prevents us from unnecessarily going through the operator[]
  // of y, which again applies bounds checking
  const double* y_data = y.GetData();

  for (uint64_t i = 0; i < local_size_; ++i)
    values_[i] += y_data[i];
}

void
ParallelSTLVector::PlusAY(const ParallelVector& y, double a)
{
  OpenSnLogicalErrorIf(y.GetLocalSize() != local_size_,
                       "Parallel vector: The vectors have different local sizes (" +
                         std::to_string(local_size_) + " and " + std::to_string(y.GetLocalSize()) +
                         ").");
  OpenSnLogicalErrorIf(y.GetGlobalSize() != global_size_,
                       "Parallel vector: The vectors have different global sizes (" +
                         std::to_string(global_size_) + " and " +
                         std::to_string(y.GetGlobalSize()) + ").");

  // This prevents us from unnecessarily going through the operator[]
  // of y, which again applies bounds checking
  const double* y_data = y.GetData();

  if (a == 1.0)
    for (uint64_t i = 0; i < local_size_; ++i)
      values_[i] += y_data[i];
  else if (a == -1.0)
    for (uint64_t i = 0; i < local_size_; ++i)
      values_[i] -= y_data[i];
  else
    for (uint64_t i = 0; i < local_size_; ++i)
      values_[i] += a * y_data[i];
}

void
ParallelSTLVector::AXPlusY(double a, const ParallelVector& y)
{
  OpenSnLogicalErrorIf(y.GetLocalSize() != local_size_,
                       "Parallel vector: The vectors have different local sizes (" +
                         std::to_string(local_size_) + " and " + std::to_string(y.GetLocalSize()) +
                         ").");
  OpenSnLogicalErrorIf(y.GetGlobalSize() != global_size_,
                       "Parallel vector: The vectors have different global sizes (" +
                         std::to_string(global_size_) + " and " +
                         std::to_string(y.GetGlobalSize()) + ").");

  // This prevents us from unnecessarily going through the operator[]
  // of y, which again applies bounds checking
  const double* y_data = y.GetData();

  for (uint64_t i = 0; i < local_size_; ++i)
    values_[i] = a * values_[i] + y_data[i];
}

void
ParallelSTLVector::Scale(double a)
{
  for (uint64_t i = 0; i < local_size_; ++i)
    values_[i] *= a;
}

void
ParallelSTLVector::Shift(double a)
{
  for (uint64_t i = 0; i < local_size_; ++i)
    values_[i] += a;
}

double
ParallelSTLVector::ComputeNorm(NormType norm_type) const
{
  switch (norm_type)
  {
    case NormType::L1_NORM:
    {
      double norm_val = 0.0;
      for (uint64_t i = 0; i < local_size_; ++i)
        norm_val += std::fabs(values_[i]);
      comm_.all_reduce(norm_val, mpi::op::sum<double>());
      return norm_val;
    }
    case NormType::L2_NORM:
    {
      double norm_val = 0.0;
      for (uint64_t i = 0; i < local_size_; ++i)
      {
        const double value = values_[i];
        norm_val += value * value;
      }
      comm_.all_reduce(norm_val, mpi::op::sum<double>());
      return std::sqrt(norm_val);
    }
    case NormType::LINF_NORM:
    {
      double norm_val = 0.0;
      for (uint64_t i = 0; i < local_size_; ++i)
        norm_val = std::max(norm_val, std::fabs(values_[i]));
      comm_.all_reduce(norm_val, mpi::op::max<double>());
      return norm_val;
    }
    default:
      return 0.0;
  }
}

void
ParallelSTLVector::Assemble()
{
  // Define the local operation mode.
  // 0=Do Nothing, 1=Set, 2=Add, 3=INVALID (mixed set/add ops)
  const int local_mode = static_cast<int>(not set_cache_.empty()) +
                         static_cast<int>(not add_cache_.empty()) * static_cast<short>(2);
  OpenSnLogicalErrorIf(local_mode == 3,
                       "Parallel vector: Cannot both set and add values in one assembly.");

  // Now, determine the global operation mode
  int global_mode = 0;
  comm_.all_reduce(local_mode, global_mode, mpi::op::max<int>());

  // If the mode is to do nothing, exit
  if (global_mode == 0)
    return;

  // Next, ensure that all operation types are compatible
  OpenSnLogicalErrorIf(local_mode != 0 and local_mode != global_mode,
                       "Parallel vector: Rank " + std::to_string(location_id_) +
                         " sets values while another rank adds values in the same assembly.");

  // Now, store the global operation type and get the appropriate cache
  using OpType = VecOpType;
  const auto global_op_type = static_cast<OpType>(global_mode);
  auto& op_cache = global_op_type == OpType ::SET_VALUE ? set_cache_ : add_cache_;

  // First, segregate the local and non-local operations
  std::vector<Operation> local_cache;
  std::vector<Operation> nonlocal_cache;
  for (const auto& op : op_cache)
  {
    const int op_pid = FindOwnerPID(op.first);
    if (op_pid == location_id_)
      local_cache.emplace_back(op);
    else
      nonlocal_cache.emplace_back(op);
  }

  // The local operations can be handled immediately
  for (const auto& [global_id, value] : local_cache)
  {
    OpenSnInternalErrorIf(extents_[location_id_] > global_id,
                          "A parallel vector global index maps outside the local range.");
    const auto local_id = global_id - extents_[location_id_];
    OpenSnInternalErrorIf(local_id >= local_size_,
                          "A parallel vector global index maps outside the local range.");

    if (global_op_type == OpType::SET_VALUE)
      values_[local_id] = value;
    else
      values_[local_id] += value;
  }

  // With this, the data that needs to be sent to other processes must be
  // determined. Here, a mapping is developed between the processes that
  // need to be sent information, and the serialized operations that need
  // to be sent. The operations are serialized by converting the
  // int64_t-double pair to bytes.
  std::map<int, ByteArray> pid_send_map;
  for (const auto& [global_id, value] : nonlocal_cache)
  {
    const int pid = FindOwnerPID(global_id);
    auto& byte_array = pid_send_map[pid];
    byte_array.Write(global_id);
    byte_array.Write(value);
  }

  // For use with MPI, the byte arrays from above is converted to an
  // STL vector of bytes.
  std::map<int, std::vector<std::byte>> pid_send_map_bytes;
  for (const auto& [pid, byte_array] : pid_send_map)
    pid_send_map_bytes[pid] = byte_array.Data();

  // With the information that needs to be sent to other processes obtained,
  // now, the information to be received from other processes is needed.
  // To do this, each process must send to each other process the information
  // that it needs. With each process knowing what each other process needs
  // from it, a map of information to be sent is obtained.
  std::map<int, std::vector<std::byte>> pid_recv_map_bytes = MapAllToAll(pid_send_map_bytes);

  // The received information is now processed, unpacked, and the
  // necessary operations performed
  for (const auto& [pid, byte_vector] : pid_recv_map_bytes)
  {
    const auto packet_size = sizeof(Operation);

    OpenSnInternalErrorIf(byte_vector.size() % packet_size != 0,
                          "Rank " + std::to_string(location_id_) +
                            " received a parallel vector assembly message from rank " +
                            std::to_string(pid) + " whose size is not a multiple of " +
                            std::to_string(packet_size) + " bytes.");

    const size_t num_ops = byte_vector.size() / packet_size;
    ByteArray byte_array(byte_vector);
    for (size_t k = 0; k < num_ops; ++k)
    {
      const auto global_id = byte_array.Read<uint64_t>();
      const auto value = byte_array.Read<double>();

      OpenSnInternalErrorIf(global_id < extents_[location_id_],
                            "A non-local global ID was received at rank " +
                              std::to_string(location_id_) + " (sent by rank " +
                              std::to_string(pid) + ") during vector assembly.");

      // Check that the global ID is in fact valid for this process
      const auto local_id = global_id - extents_[location_id_];

      OpenSnInternalErrorIf(local_id >= local_size_,
                            "A non-local global ID was received by rank " +
                              std::to_string(location_id_) + " (sent by rank " +
                              std::to_string(pid) + ") during vector assembly.");

      // Contribute to the local vector
      if (global_op_type == OpType ::SET_VALUE)
        values_[local_id] = value;
      else
        values_[local_id] += value;
    }
  }

  // Finally, clear the operation cache
  op_cache.clear();
}

std::vector<uint64_t>
ParallelSTLVector::DefineExtents(uint64_t local_size,
                                 int comm_size,
                                 const mpi::Communicator& communicator)
{
  // Get the local vector sizes per processor
  std::vector<uint64_t> local_sizes;
  communicator.all_gather(local_size, local_sizes);

  // With the vector sizes per processor, now the offsets for each
  // processor can be defined using a cumulative sum per processor.
  // This allows for the determination of whether a global index is
  // locally owned or not.
  std::vector<uint64_t> extents(comm_size + 1, 0);
  for (int p = 1; p < comm_size; ++p)
    extents[p] = extents[p - 1] + local_sizes[p - 1];
  extents[comm_size] = extents[comm_size - 1] + local_sizes.back();

  return extents;
}

int
ParallelSTLVector::FindOwnerPID(const uint64_t global_id) const
{
  OpenSnInvalidArgumentIf(global_id >= global_size_,
                          "Parallel vector: Global index " + std::to_string(global_id) +
                            " is out of range. The global size is " + std::to_string(global_size_) +
                            ".");

  for (int p = 0; p < process_count_; ++p)
    if (global_id >= extents_[p] and global_id < extents_[p + 1])
      return p;
  return -1;
}

std::string
ParallelSTLVector::PrintStr() const
{
  std::stringstream ss;
  for (size_t i = 0; i < values_.size(); ++i)
    ss << (i == 0 ? "[" : "") << values_[i] << (i < values_.size() - 1 ? " " : "]");
  return ss.str();
}

} // namespace opensn
