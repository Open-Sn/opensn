// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/communicators/cbc_async_comm.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "gtest/gtest.h"
#include <algorithm>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

using namespace opensn;

namespace
{
class CuttableCBCSPDS : public CBC_SPDS
{
public:
  using CBC_SPDS::ApplyRemoteCycleFaces;
  using CBC_SPDS::CBC_SPDS;
};

constexpr unsigned int GROUPS = 8;
constexpr unsigned int FACE_VALUES = 2 * GROUPS;
constexpr int WHOLE_MESSAGE_BYTES = 1024;
constexpr int FRAGMENT_MESSAGE_BYTES =
  sizeof(std::uint8_t) + 4 * sizeof(std::size_t) + sizeof(double);

void
WaitForSweepProgress(const char* phase, const auto& complete)
{
  const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
  while (not complete())
    if (std::chrono::steady_clock::now() >= deadline)
    {
      ADD_FAILURE() << "Rank " << mpi_comm.rank() << " timed out during " << phase << ".";
      mpi_comm.abort(1);
    }
}

class TestCommunicator : public CBC_AsynchronousCommunicator
{
public:
  using CBC_AsynchronousCommunicator::CBC_AsynchronousCommunicator;
  using CBC_AsynchronousCommunicator::UnpackBuffer;
};

template <typename T>
void
Put(std::vector<char>& message, T value)
{
  const auto size = message.size();
  message.resize(size + sizeof(T));
  std::memcpy(message.data() + size, &value, sizeof(T));
}

std::vector<char>
Record(CBC_MessageKind kind,
       std::size_t slot = 0,
       std::size_t total = FACE_VALUES,
       std::size_t offset = 0,
       std::size_t count = FACE_VALUES)
{
  std::vector<char> message;
  Put(message, static_cast<std::uint8_t>(kind));
  Put(message, slot);
  if (kind == CBC_MessageKind::NORMAL_FACE_PSI_CHUNK)
  {
    Put(message, total);
    Put(message, offset);
    Put(message, count);
  }
  for (std::size_t i = 0; i < count; ++i)
    Put(message, static_cast<double>(i + offset + 1));
  return message;
}

class CBCAsyncComm : public testing::Test
{
protected:
  void SetUp() override { SetUpFaces(1); }

  void SetUpFaces(unsigned int ordinary_faces)
  {
    if (mpi_comm.size() < 2)
      GTEST_SKIP() << "The face-stream fixture requires at least two MPI ranks";
    grid_ = Mesh::New();
    for (unsigned int rank = 0; rank < 2; ++rank)
    {
      auto cell = std::make_shared<Cell>(CellType::SLAB, CellType::SLAB);
      cell->global_id = rank;
      cell->partition_id = static_cast<int>(rank);
      cell->vertex_ids = {0, 1};
      for (unsigned int f = 0; f < 2 + ordinary_faces; ++f)
      {
        CellFace face;
        face.normal = Vector3{0.0, 0.0, rank == (f == 0 ? 0U : 1U) ? -1.0 : 1.0};
        const auto node = 2 * static_cast<std::uint64_t>(f);
        face.vertex_ids = rank == 0 ? std::vector<std::uint64_t>{node, node + 1}
                                    : std::vector<std::uint64_t>{node + 1, node};
        face.has_neighbor = true;
        face.neighbor_id = 1 - rank;
        cell->faces.push_back(face);
      }
      grid_->AddGlobalCell(cell);
    }
    const auto face_info =
      std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*grid_));
    spds_ = std::make_unique<CuttableCBCSPDS>(0, Vector3{0.0, 0.0, 1.0}, grid_, face_info, true);
    if (Active())
      spds_->ApplyRemoteCycleFaces({1});
    mappings_.resize(grid_->GetLocalCellCount());
    for (auto& mapping : mappings_)
      for (unsigned int f = 0; f < 2 + ordinary_faces; ++f)
        mapping.emplace_back(f, std::vector<short>{1, 0}, std::vector<short>{0, 1});
    common_ = CBC_FLUDSCommonData::MakeAlpha(*spds_, mappings_);
    common_->FinalizeBeta();
    fluds_ = std::make_unique<CBC_FLUDS>(GROUPS, 1, *common_);
    sweep_comm_ = std::make_unique<SweepCommunicator>(mpi_comm, 1);
    sweep_comm_->EnableDelayedMessages();
    comm_ = std::make_unique<TestCommunicator>(
      0,
      0,
      *fluds_,
      CBCMessageLimits{.ordinary_bytes = WHOLE_MESSAGE_BYTES, .delayed_bytes = WHOLE_MESSAGE_BYTES},
      *sweep_comm_);
  }

  bool Active() const { return mpi_comm.rank() < 2; }
  int Source() const { return 1 - mpi_comm.rank(); }
  static CBC_MessageKind Whole() { return CBC_MessageKind::NORMAL_FACE_PSI; }
  static CBC_MessageKind Chunk() { return CBC_MessageKind::NORMAL_FACE_PSI_CHUNK; }
  void Reset()
  {
    comm_->Reset();
    fluds_->ClearLocalAndReceivePsi();
    cells_.clear();
  }
  void CheckValues(double first = 1.0, std::size_t slot = 0)
  {
    const auto* psi = fluds_->NLUpwindPsi(slot, 0, 0);
    ASSERT_NE(psi, nullptr);
    for (unsigned int i = 0; i < FACE_VALUES; ++i)
      EXPECT_EQ(psi[i], first + i);
  }

  std::shared_ptr<Mesh> grid_;
  std::vector<CellFaceNodalMapping> mappings_;
  std::unique_ptr<CuttableCBCSPDS> spds_;
  std::unique_ptr<CBC_FLUDSCommonData> common_;
  std::unique_ptr<CBC_FLUDS> fluds_;
  std::unique_ptr<SweepCommunicator> sweep_comm_;
  std::unique_ptr<TestCommunicator> comm_;
  std::vector<std::uint32_t> cells_;
};
class CBCAsyncCommUnequalLimits : public CBCAsyncComm,
                                  public testing::WithParamInterface<unsigned int>
{
protected:
  void SetUp() override { SetUpFaces(GetParam()); }
};
} // namespace

TEST_P(CBCAsyncCommUnequalLimits, OrdinaryMessagesUseSenderLimit)
{
  const auto rank = mpi_comm.rank();
  const int limit = rank == 0 ? WHOLE_MESSAGE_BYTES : FRAGMENT_MESSAGE_BYTES;
  comm_ =
    std::make_unique<TestCommunicator>(
      0,
      0,
      *fluds_,
      CBCMessageLimits{.ordinary_bytes = limit, .delayed_bytes = FRAGMENT_MESSAGE_BYTES},
      *sweep_comm_);

  if (rank == 0)
  {
    for (unsigned int i = 0; i < GetParam(); ++i)
    {
      std::vector<double> values(FACE_VALUES);
      for (unsigned int j = 0; j < FACE_VALUES; ++j)
        values[j] = 1.0 + i * FACE_VALUES + j;
      comm_->QueueDownwindMessage(
        common_->OutgoingPeerIndex(0, 2 + i), common_->OutgoingFaceSlot(0, 2 + i), values);
    }
    WaitForSweepProgress("unequal-limit send", [&] { return comm_->SendData(); });
  }
  if (rank == 1)
  {
    const auto& comm = sweep_comm_->GetCommunicator();
    const auto tag = sweep_comm_->BuildMessageTag(0, 0);
    mpi::Status status;
    WaitForSweepProgress("unequal-limit receive",
                         [&] { return comm.iprobe(sweep_comm_->GetPeerRank(0), tag, status); });
    EXPECT_GT(status.count<char>(), limit);
    EXPECT_EQ(status.count<char>(), GetParam() * Record(Whole()).size());

    // Each face belongs to cell 0, so each complete record adds cell ID 0.
    comm_->ReceiveData(cells_);
    EXPECT_EQ(cells_, (std::vector<std::uint32_t>(GetParam(), 0)));
    for (unsigned int i = 0; i < GetParam(); ++i)
      CheckValues(1.0 + i * FACE_VALUES, common_->IncomingFaceSlot(0, 2 + i));
  }
  mpi_comm.barrier();
}

INSTANTIATE_TEST_SUITE_P(CBCWholeAndPacked, CBCAsyncCommUnequalLimits, testing::Values(1U, 2U));

TEST_F(CBCAsyncComm, SupportsTheLastTagInTheGroupset)
{
  const auto tag_upper_bound = mpi::Communicator().attr<int>(mpi::tag_ub);
  ASSERT_TRUE(tag_upper_bound);
  const auto groupsets = (static_cast<std::size_t>(tag_upper_bound.value_or(0)) + 1) / 4096;
  SweepCommunicator communicator(mpi_comm, groupsets);
  communicator.EnableDelayedMessages();
  EXPECT_NO_THROW(TestCommunicator(
    0,
    4095,
    *fluds_,
    CBCMessageLimits{.ordinary_bytes = WHOLE_MESSAGE_BYTES, .delayed_bytes = WHOLE_MESSAGE_BYTES},
    communicator));
}

TEST_F(CBCAsyncComm, WholeFragmentsAndReset)
{
  if (mpi_comm.rank() != 0)
    return;
  for (int repeat = 0; repeat < 2; ++repeat)
  {
    Reset();
    EXPECT_NO_THROW(comm_->UnpackBuffer(Record(Whole()), Source(), cells_));
    CheckValues();
    EXPECT_EQ(cells_.size(), 1U);
    Reset();
    EXPECT_NO_THROW(comm_->UnpackBuffer(Record(Chunk(), 0, FACE_VALUES, 0, 2), Source(), cells_));
    EXPECT_TRUE(cells_.empty());
    EXPECT_NO_THROW(
      comm_->UnpackBuffer(Record(Chunk(), 0, FACE_VALUES, 2, FACE_VALUES - 2), Source(), cells_));
    CheckValues();
    EXPECT_EQ(cells_.size(), 1U);
  }
}

TEST_F(CBCAsyncComm, EveryTruncatedHeaderAndPayload)
{
  if (mpi_comm.rank() != 0)
    return;
  for (const auto kind : {Whole(), Chunk()})
  {
    const auto message = Record(kind);
    for (std::size_t length = 0; length < message.size(); ++length)
    {
      Reset();
      EXPECT_THROW(comm_->UnpackBuffer(std::span(message).first(length), Source(), cells_),
                   std::logic_error)
        << static_cast<int>(kind) << " length " << length;
      EXPECT_TRUE(cells_.empty());
    }
  }
}

TEST_F(CBCAsyncComm, InvalidKindsSourcesSlotsAndBounds)
{
  if (mpi_comm.rank() != 0)
    return;
  constexpr auto invalid_kind = std::uint8_t{1};
  // A complete record with an invalid kind. Only the kind check can reject it.
  auto invalid_kind_record = Record(Whole());
  invalid_kind_record.front() = static_cast<char>(invalid_kind);
  for (const auto& message :
       std::vector<std::vector<char>>{invalid_kind_record,
                                      Record(Whole(), 1),
                                      Record(Whole(), std::numeric_limits<std::size_t>::max()),
                                      Record(Chunk(), 0, FACE_VALUES - 1),
                                      Record(Chunk(), 0, FACE_VALUES, 1, FACE_VALUES - 1),
                                      Record(Chunk(), 0, FACE_VALUES, 0, 0),
                                      Record(Chunk(), 0, std::numeric_limits<std::size_t>::max()),
                                      Record(Chunk(), 0, FACE_VALUES, 0, FACE_VALUES + 1)})
  {
    Reset();
    EXPECT_THROW(comm_->UnpackBuffer(message, Source(), cells_), std::logic_error);
    EXPECT_TRUE(cells_.empty());
  }
  EXPECT_THROW(comm_->UnpackBuffer(Record(Whole()), -1, cells_), std::logic_error);
  EXPECT_THROW(comm_->UnpackBuffer(Record(Whole()), mpi_comm.size(), cells_), std::logic_error);
  EXPECT_THROW(comm_->UnpackBuffer(Record(Whole()), mpi_comm.rank(), cells_), std::logic_error);
}

TEST_F(CBCAsyncComm, DuplicateAndOverlap)
{
  if (mpi_comm.rank() != 0)
    return;
  EXPECT_NO_THROW(comm_->UnpackBuffer(Record(Chunk(), 0, FACE_VALUES, 0, 2), Source(), cells_));
  EXPECT_TRUE(cells_.empty());
  EXPECT_EQ(fluds_->NLUpwindPsi(0, 0, 0), nullptr);
  EXPECT_THROW(comm_->UnpackBuffer(Record(Chunk(), 0, FACE_VALUES, 0, 2), Source(), cells_),
               std::logic_error);
  EXPECT_THROW(
    comm_->UnpackBuffer(Record(Chunk(), 0, FACE_VALUES, 1, FACE_VALUES - 1), Source(), cells_),
    std::logic_error);
  EXPECT_NO_THROW(
    comm_->UnpackBuffer(Record(Chunk(), 0, FACE_VALUES, 2, FACE_VALUES - 2), Source(), cells_));
  EXPECT_EQ(cells_, (std::vector<std::uint32_t>{0}));
  CheckValues();
  EXPECT_THROW(comm_->UnpackBuffer(Record(Whole()), Source(), cells_), std::logic_error);
}

TEST_F(CBCAsyncComm, PackedRecordsAndMalformedSuffix)
{
  if (mpi_comm.rank() != 0)
    return;
  auto message = Record(Whole());
  message.push_back(static_cast<char>(Whole()));
  EXPECT_THROW(comm_->UnpackBuffer(message, Source(), cells_), std::logic_error);
  EXPECT_EQ(cells_, (std::vector<std::uint32_t>{0}));
  CheckValues();
}

TEST_F(CBCAsyncComm, RejectZeroSizedFaceMetadata)
{
  if (Active())
    EXPECT_THROW((CBC_FLUDS(0, 1, *common_)), std::logic_error);
  else
    EXPECT_NO_THROW((CBC_FLUDS(0, 1, *common_)));
}

TEST_F(CBCAsyncComm, TransportWholeAndFragmentedRepeatedSweeps)
{
  for (const int limit : {WHOLE_MESSAGE_BYTES, FRAGMENT_MESSAGE_BYTES})
  {
    comm_ = std::make_unique<TestCommunicator>(
      0,
      0,
      *fluds_,
      CBCMessageLimits{.ordinary_bytes = limit, .delayed_bytes = limit},
      *sweep_comm_);
    for (auto values : fluds_->DelayedPrelocIOutgoingPsiOld())
      std::ranges::fill(values, 0.0);
    for (int repeat = 0; repeat < 2; ++repeat)
    {
      fluds_->ClearLocalAndReceivePsi();
      const double first = repeat * 100.0 + 1.0;
      std::vector<double> values(FACE_VALUES);
      for (unsigned int i = 0; i < FACE_VALUES; ++i)
        values[i] = first + i;
      if (Active())
      {
        const auto face = mpi_comm.rank() == 0 ? 2U : 0U;
        comm_->QueueDownwindMessage(
          common_->OutgoingPeerIndex(0, face), common_->OutgoingFaceSlot(0, face), values);
      }
      if (mpi_comm.rank() == 0)
        std::ranges::copy(values, fluds_->GetDelayedRemoteSendFace(0, 1));

      bool normal_received = not Active();
      std::size_t notifications = 0;
      for (;;)
      {
        comm_->ReceiveData(cells_);
        notifications += cells_.size();
        normal_received = normal_received or not cells_.empty();
        const bool sent = comm_->FlushSendBuffers();
        const bool delayed_received = comm_->ReceiveDelayedData();
        if (sent and delayed_received and normal_received)
          break;
      }
      EXPECT_EQ(notifications, Active() ? 1U : 0U);
      if (Active())
        CheckValues(first);
      if (mpi_comm.rank() == 1)
      {
        const auto new_psi = fluds_->DelayedPrelocIOutgoingPsi().front();
        const auto old_psi = fluds_->DelayedPrelocIOutgoingPsiOld().front();
        // Use nonfatal checks so that this rank also gets to the barrier below.
        EXPECT_EQ(new_psi.size(), FACE_VALUES);
        EXPECT_EQ(old_psi.size(), FACE_VALUES);
        if (new_psi.size() == FACE_VALUES and old_psi.size() == FACE_VALUES)
        {
          for (std::size_t i = 0; i < new_psi.size(); ++i)
          {
            const auto producer = (1 - i / GROUPS) * GROUPS + i % GROUPS;
            EXPECT_EQ(new_psi[i], first + producer);
            EXPECT_EQ(old_psi[i], repeat == 0 ? 0.0 : 1.0 + producer);
          }
          fluds_->SetDelayedOutgoingPsiNewToOld();
        }
      }
      comm_->Reset();
      mpi_comm.barrier();
    }
  }
}

TEST_F(CBCAsyncComm, SmallDelayedLimitKeepsOrdinaryFaceWhole)
{
  if (mpi_comm.size() < 3)
    GTEST_SKIP() << "This test requires a third rank.";

  const int local_limit = mpi_comm.rank() == 2 ? sizeof(double) : WHOLE_MESSAGE_BYTES;
  int delayed_limit = 0;
  mpi_comm.all_reduce(local_limit, delayed_limit, mpi::op::min<int>());
  comm_ =
    std::make_unique<TestCommunicator>(
      0,
      0,
      *fluds_,
      CBCMessageLimits{.ordinary_bytes = local_limit, .delayed_bytes = delayed_limit},
      *sweep_comm_);
  if (mpi_comm.rank() == 0)
  {
    const std::vector<double> values(FACE_VALUES, 3.0);
    comm_->QueueDownwindMessage(
      common_->OutgoingPeerIndex(0, 2), common_->OutgoingFaceSlot(0, 2), values);
    std::ranges::copy(values, fluds_->GetDelayedRemoteSendFace(0, 1));
    WaitForSweepProgress("ordinary and delayed sends", [&] { return comm_->FlushSendBuffers(); });
  }
  if (mpi_comm.rank() == 1)
  {
    const auto& comm = sweep_comm_->GetCommunicator();
    const int producer = sweep_comm_->GetPeerRank(0);
    mpi::Status ordinary;
    const auto tag = sweep_comm_->BuildMessageTag(0, 0);
    WaitForSweepProgress("ordinary receive probe",
                         [&] { return comm.iprobe(producer, tag, ordinary); });
    EXPECT_EQ(ordinary.count<char>(), Record(Whole()).size());
    WaitForSweepProgress("ordinary face notification",
                         [&]
                         {
                           comm_->ReceiveData(cells_);
                           return not cells_.empty();
                         });
    mpi::Status delayed;
    WaitForSweepProgress(
      "delayed receive probe",
      [&] { return sweep_comm_->GetDelayedCommunicator().iprobe(producer, tag, delayed); });
    EXPECT_EQ(delayed.count<double>(), 1);
    WaitForSweepProgress("delayed face receive", [&] { return comm_->ReceiveDelayedData(); });
    EXPECT_TRUE(std::ranges::all_of(fluds_->DelayedPrelocIOutgoingPsi().front(),
                                    [](double value) { return value == 3.0; }));
  }
  mpi_comm.barrier();
}

TEST(CBCAsyncCommEmpty, ZeroWorkRank)
{
  const auto grid = Mesh::New();
  const auto face_info =
    std::make_shared<const SPDSFaceNeighborInfoVec>(BuildSPDSFaceNeighborInfo(*grid));
  CBC_SPDS spds(0, Vector3{0.0, 0.0, 1.0}, grid, face_info, true);
  const std::vector<CellFaceNodalMapping> mappings;
  auto common = CBC_FLUDSCommonData::MakeAlpha(spds, mappings);
  common->FinalizeBeta();
  CBC_FLUDS fluds(FACE_VALUES, 1, *common);
  SweepCommunicator sweep_comm(mpi_comm, 1);
  TestCommunicator comm(
    0,
    0,
    fluds,
    CBCMessageLimits{.ordinary_bytes = WHOLE_MESSAGE_BYTES, .delayed_bytes = WHOLE_MESSAGE_BYTES},
    sweep_comm);
  for (int repeat = 0; repeat < 2; ++repeat)
  {
    std::vector<std::uint32_t> cells;
    comm.ReceiveData(cells);
    EXPECT_TRUE(cells.empty());
    EXPECT_TRUE(comm.FlushSendBuffers());
    EXPECT_TRUE(comm.ReceiveDelayedData());
    EXPECT_THROW(
      comm.UnpackBuffer(Record(CBC_MessageKind::NORMAL_FACE_PSI), mpi_comm.rank(), cells),
      std::logic_error);
    comm.Reset();
  }
}
