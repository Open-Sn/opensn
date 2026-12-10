// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/runtime.h"
#include "framework/utils/error.h"
#include "mpicpp-lite/mpicpp-lite.h"
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace mpi = mpicpp_lite;

namespace opensn
{

/// Private communication context for sweep messages.
class SweepCommunicator
{
public:
  SweepCommunicator(const mpi::Communicator& communicator, std::size_t num_groupsets)
    : communicator_(communicator.duplicate()), num_groupsets_(num_groupsets)
  {
    if (num_groupsets_ == 0)
    {
      communicator_.free();
      OpenSnInvalidArgument("SweepCommunicator: The number of groupsets must be positive.");
    }

    // MPI guarantees MPI_TAG_UB only on MPI_COMM_WORLD; communicators made by splitting it need not
    // carry the attribute, and the bound is the same for all communicators.
    const auto tag_upper_bound = mpi::Communicator().attr<int>(mpi::tag_ub);
    if (not tag_upper_bound or *tag_upper_bound < 0)
    {
      communicator_.free();
      OpenSnRuntimeError("SweepCommunicator: Failed to query MPI_TAG_UB.");
    }
    tag_upper_bound_ = *tag_upper_bound;
  }

  SweepCommunicator(const SweepCommunicator&) = delete;
  SweepCommunicator& operator=(const SweepCommunicator&) = delete;
  SweepCommunicator(SweepCommunicator&&) = delete;
  SweepCommunicator& operator=(SweepCommunicator&&) = delete;

  ~SweepCommunicator()
  {
    // Python may finalize MPI before destroying this object.
    if (not mpi::Environment::is_initialized() or mpi::Environment::is_finalized())
      return;

    if (communicator_.is_valid())
      communicator_.free();
  }

  const mpi::Communicator& GetCommunicator() const { return communicator_; }

  int GetPeerRank(int global_rank) const
  {
    OpenSnOutOfRangeIf(global_rank < 0 or global_rank >= communicator_.size(),
                       "SweepCommunicator: Peer rank " + std::to_string(global_rank) +
                         " is out of range. The communicator has " +
                         std::to_string(communicator_.size()) + " ranks.");
    return global_rank;
  }

  // Divide the MPI tag space evenly among groupsets. Large groupset or angle-set counts can
  // exhaust the MPI-standard minimum MPI_TAG_UB of 32767.
  mpi::Tag BuildMessageTag(std::size_t groupset_id,
                           std::size_t angle_set_id,
                           std::size_t stride = 1,
                           std::size_t offset = 0) const
  {
    OpenSnOutOfRangeIf(groupset_id >= num_groupsets_,
                       "SweepCommunicator: Groupset " + std::to_string(groupset_id) +
                         " is out of range. There are " + std::to_string(num_groupsets_) +
                         " groupsets.");
    OpenSnInvalidArgumentIf(stride == 0 or offset >= stride,
                            "SweepCommunicator: Message-tag offset " + std::to_string(offset) +
                              " is not valid for stride " + std::to_string(stride) + ".");

    const auto num_tags = static_cast<std::size_t>(tag_upper_bound_) + 1;
    const auto tags_per_groupset = num_tags / num_groupsets_;
    OpenSnOutOfRangeIf(
      offset >= tags_per_groupset or angle_set_id > (tags_per_groupset - offset - 1) / stride,
      "SweepCommunicator: The message tag for angle set " + std::to_string(angle_set_id) +
        " exceeds the range of " + std::to_string(tags_per_groupset) + " tags per groupset.");

    return mpi::Tag{
      static_cast<int>(groupset_id * tags_per_groupset + angle_set_id * stride + offset)};
  }

private:
  mpi::Communicator communicator_;
  int tag_upper_bound_ = std::numeric_limits<int>::min();
  std::size_t num_groupsets_;
};

} // namespace opensn
