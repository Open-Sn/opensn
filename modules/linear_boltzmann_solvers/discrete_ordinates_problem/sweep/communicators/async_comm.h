// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/mpi/sweep_communicator.h"
#include "framework/utils/error.h"
#include <vector>
#include <cstddef>
#include <cstdint>

namespace opensn
{

class FLUDS;

class AsynchronousCommunicator
{
public:
  AsynchronousCommunicator(FLUDS& fluds,
                           std::size_t groupset_id,
                           std::size_t angle_set_id,
                           const SweepCommunicator& sweep_communicator)
    : fluds_(fluds),
      groupset_id_(groupset_id),
      angle_set_id_(angle_set_id),
      sweep_communicator_(sweep_communicator)
  {
  }

  virtual ~AsynchronousCommunicator() = default;

protected:
  int GetMaxNumMessages() const { return max_num_messages_; }

  void SetMaxNumMessages(int count)
  {
    OpenSnInvalidArgumentIf(count < 0,
                            "Sweep communicator: The message count (" + std::to_string(count) +
                              ") must not be negative.");

    if (count == 0)
    {
      max_num_messages_ = 0;
      message_tag_base_ = 0;
      return;
    }

    // Each angle set reserves num_message_tag_blocks_ contiguous blocks of count tags.
    const auto stride = static_cast<std::size_t>(count) * num_message_tag_blocks_;
    const auto last_tag = BuildMessageTag(stride, stride - 1);
    max_num_messages_ = count;
    message_tag_base_ = last_tag.value() - static_cast<int>(stride) + 1;
  }

  mpi::Tag GetMessageTag(int offset = 0, int block = 0) const
  {
    OpenSnOutOfRangeIf(offset < 0 or offset >= max_num_messages_,
                       "Sweep communicator: Message offset " + std::to_string(offset) +
                         " is out of range. The angle set has " +
                         std::to_string(max_num_messages_) + " messages.");
    OpenSnOutOfRangeIf(block < 0 or block >= num_message_tag_blocks_,
                       "Sweep communicator: Message tag block " + std::to_string(block) +
                         " is out of range. The angle set has " +
                         std::to_string(num_message_tag_blocks_) + " blocks.");
    return mpi::Tag{message_tag_base_ + block * max_num_messages_ + offset};
  }

  mpi::Tag BuildMessageTag(std::size_t stride = 1, std::size_t offset = 0) const
  {
    return sweep_communicator_.BuildMessageTag(groupset_id_, angle_set_id_, stride, offset);
  }

  FLUDS& fluds_;
  std::size_t groupset_id_;
  std::size_t angle_set_id_;
  const SweepCommunicator& sweep_communicator_;
  int max_num_messages_ = 0;
  int message_tag_base_ = 0;
  /// Number of independent message streams (tag blocks) per angle set.
  int num_message_tag_blocks_ = 1;
};

} // namespace opensn
