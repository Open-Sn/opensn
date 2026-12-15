// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mpi/sweep_communicator.h"
#include "framework/runtime.h"
#include "gtest/gtest.h"
#include <limits>

using namespace opensn;

TEST(SweepCommunicatorTest, RankAndTagValidation)
{
  SweepCommunicator communicator(mpi_comm, 2);

  EXPECT_EQ(communicator.GetPeerRank(mpi_comm.rank()), mpi_comm.rank());
  EXPECT_THROW(communicator.GetPeerRank(-1), std::out_of_range);
  EXPECT_THROW(communicator.GetPeerRank(mpi_comm.size()), std::out_of_range);

  EXPECT_EQ(communicator.BuildMessageTag(0, 3, 8, 7), mpi::Tag{31});
  EXPECT_GT(communicator.BuildMessageTag(1, 0).value(),
            communicator.BuildMessageTag(0, 3, 8, 7).value());
  EXPECT_THROW(communicator.BuildMessageTag(2, 0), std::out_of_range);
  EXPECT_THROW(communicator.BuildMessageTag(0, 0, 0, 0), std::invalid_argument);
  EXPECT_THROW(communicator.BuildMessageTag(0, 0, 2, 2), std::invalid_argument);
  EXPECT_THROW(communicator.BuildMessageTag(0, std::numeric_limits<std::size_t>::max(), 2, 1),
               std::out_of_range);
  EXPECT_THROW(SweepCommunicator(mpi_comm, 0), std::invalid_argument);
}

TEST(SweepCommunicatorTest, HasPrivateMessageContext)
{
  if (mpi_comm.size() < 2)
    return;

  SweepCommunicator sweep_communicator(mpi_comm, 1);
  constexpr mpi::Tag tag{7};

  mpi_comm.barrier();
  if (mpi_comm.rank() == 0)
  {
    const int world_value = 11;
    const int sweep_value = 22;
    auto world_request = mpi_comm.isend(1, tag, &world_value, 1);
    auto sweep_request = sweep_communicator.GetCommunicator().isend(1, tag, &sweep_value, 1);
    mpi::wait(world_request);
    mpi::wait(sweep_request);
  }
  else if (mpi_comm.rank() == 1)
  {
    int sweep_value = 0;
    int world_value = 0;
    sweep_communicator.GetCommunicator().recv(0, tag, &sweep_value, 1);
    mpi_comm.recv(0, tag, &world_value, 1);
    EXPECT_EQ(sweep_value, 22);
    EXPECT_EQ(world_value, 11);
  }
  mpi_comm.barrier();
}

TEST(SweepCommunicatorTest, DelayedMessagesUseTheFullTagRange)
{
  const auto tag_upper_bound = mpi::Communicator().attr<int>(mpi::tag_ub);
  ASSERT_TRUE(tag_upper_bound);
  const auto num_tags = static_cast<std::size_t>(tag_upper_bound.value_or(0)) + 1;
  const auto groupsets = num_tags / 4096;
  SweepCommunicator communicator(mpi_comm, groupsets);
  communicator.EnableDelayedMessages();
  const auto last_angle_set = num_tags / groupsets - 1;
  EXPECT_THROW(communicator.BuildMessageTag(0, last_angle_set, 2, 0), std::out_of_range);
  const auto tag = communicator.BuildMessageTag(0, last_angle_set);
  EXPECT_EQ(tag.value(), static_cast<int>(last_angle_set));

  if (mpi_comm.size() < 2)
    return;
  const auto& ordinary = communicator.GetCommunicator();
  const auto& delayed = communicator.GetDelayedCommunicator();
  if (mpi_comm.rank() == 0)
  {
    const int ordinary_value = 11;
    const int delayed_value = 22;
    auto ordinary_request = ordinary.isend(1, tag, &ordinary_value, 1);
    auto delayed_request = delayed.isend(1, tag, &delayed_value, 1);
    mpi::wait(ordinary_request);
    mpi::wait(delayed_request);
  }
  else if (mpi_comm.rank() == 1)
  {
    int ordinary_value = 0;
    int delayed_value = 0;
    delayed.recv(0, tag, &delayed_value, 1);
    ordinary.recv(0, tag, &ordinary_value, 1);
    EXPECT_EQ(ordinary_value, 11);
    EXPECT_EQ(delayed_value, 22);
  }
  mpi_comm.barrier();
}
