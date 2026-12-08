// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbcd_face_rows.h"
#include "gtest/gtest.h"
#include <array>
#include <bit>
#include <cstdint>
#include <stdexcept>

using opensn::CBCD_BoundaryFaceAddress;
using opensn::CBCD_FLUDSPointerSet;
namespace rows = opensn::cbcd_rows;

TEST(CBCDFaceRows, MixedCellsHaveIndependentRows)
{
  // Slab, triangle and tetrahedron with one row offset per cell.
  constexpr std::array<std::uint64_t, 18> table{3,
                                                6,
                                                11,
                                                0x6000000000000000ULL,
                                                0x8000000000000004ULL,
                                                0,
                                                0xffffffffffffffffULL,
                                                0x000000000000000bULL,
                                                0xe000000000000001ULL,
                                                0x0000000100000000ULL,
                                                0x0000000000010000ULL,
                                                0x4000000000000000ULL,
                                                0x4000000000000001ULL,
                                                0x0000000000000008ULL,
                                                0x8000000000000005ULL,
                                                0x0001000200010000ULL,
                                                0x0000000200010002ULL,
                                                0x0002000100000001ULL};
  EXPECT_EQ(rows::Cell(table.data(), 0), table.data() + 3);
  EXPECT_EQ(rows::Cell(table.data(), 1), table.data() + 6);
  EXPECT_EQ(rows::Cell(table.data(), 2), table.data() + 11);

  EXPECT_EQ(rows::PermutationWords(0), 0U);
  EXPECT_EQ(rows::PermutationWords(2), 1U);
  EXPECT_EQ(rows::PermutationWords(6), 2U);
  EXPECT_EQ(rows::PermutationWords(12), 3U);
  EXPECT_EQ(rows::PermutationWords(24), 6U);
  const auto* slab = rows::Cell(table.data(), 0);
  EXPECT_TRUE(rows::MatchesDirection<false>(slab[0]));
  EXPECT_TRUE(rows::MatchesDirection<true>(slab[1]));
  const auto* triangle = rows::Cell(table.data(), 1);
  EXPECT_FALSE(rows::MatchesDirection<false>(triangle[0]));
  EXPECT_FALSE(rows::MatchesDirection<true>(triangle[0]));
}

TEST(CBCDFaceRows, PacksAcrossTheBoundaryBetweenTwoValues)
{
  // Four 16-bit node positions fit in one 64-bit value. Positions 3 and 4
  // start at bits 48 and 0 of consecutive values.
  std::array<std::uint64_t, 2> packed{};
  rows::PackPermutation(packed.data(), 3, 0x1234);
  rows::PackPermutation(packed.data(), 4, 0xabcd);
  rows::PackPermutation(packed.data(), 5, 0x4321);
  constexpr std::array<std::uint64_t, 2> expected{0x1234000000000000ULL, 0x000000004321abcdULL};
  EXPECT_EQ(packed, expected);
}

TEST(CBCDFaceRows, RejectValuesBeyondPackedFields)
{
  EXPECT_EQ(rows::Face(rows::FaceKind::LOCAL, 0x1fffffffffffffffULL, true), 0x9fffffffffffffffULL);
  EXPECT_THROW(rows::Face(rows::FaceKind::LOCAL, 0x2000000000000000ULL, false), std::length_error);
  // The largest outgoing boundary address has the same bits as a parallel face.
  EXPECT_EQ(rows::Face(rows::FaceKind::BOUNDARY, 0x1ffffffffffffffeULL, true),
            0xfffffffffffffffeULL);
  EXPECT_THROW(rows::Face(rows::FaceKind::BOUNDARY, 0x1fffffffffffffffULL, true),
               std::length_error);
  std::uint64_t packed = 0;
  rows::PackPermutation(&packed, 3, 65535);
  EXPECT_EQ(packed, 0xffff000000000000ULL);
  EXPECT_THROW(rows::PackPermutation(&packed, 0, 65536), std::length_error);
  EXPECT_THROW(rows::PackPermutation(&packed, 0, -1), std::length_error);
}

TEST(CBCDFaceRows, ResolveOrdinaryAndLaggedOffsets)
{
  std::array<double, 64> local{};
  std::array<double, 64> incoming{};
  std::array<double, 64> outgoing{};
  constexpr std::array<std::uint64_t, 2> in_offsets{8, 32};
  constexpr std::array<std::uint64_t, 2> out_offsets{12, 44};
  CBCD_FLUDSPointerSet fluds;
  fluds.stride_size = 4;
  fluds.local_psi = local.data();
  fluds.nonlocal_incoming_psi = incoming.data();
  fluds.nonlocal_outgoing_psi = outgoing.data();
  fluds.incoming_payload_offsets = in_offsets.data();
  fluds.outgoing_payload_offsets = out_offsets.data();

  const auto ordinary = rows::Face(rows::FaceKind::WIRE, 0, false);
  const auto lagged = rows::Face(rows::FaceKind::WIRE, 1, false);
  EXPECT_EQ(ordinary, 0x4000000000000000ULL);
  EXPECT_EQ(lagged, 0x4000000000000001ULL);
  EXPECT_EQ(rows::Node(rows::Resolve<false>(ordinary, fluds, 3, 3, 1, nullptr, nullptr, true), 2),
            incoming.data() + 19);
  EXPECT_EQ(rows::Node(rows::Resolve<false>(lagged, fluds, 3, 3, 1, nullptr, nullptr, true), 2),
            incoming.data() + 43);
  EXPECT_EQ(
    rows::Node(rows::Resolve<true>(0xc000000000000001ULL, fluds, 3, 3, 1, nullptr, nullptr, true),
               1),
    outgoing.data() + 51);
  EXPECT_EQ(
    rows::Node(rows::Resolve<false>(0x0000000000000005ULL, fluds, 3, 3, 1, nullptr, nullptr, true),
               2),
    local.data() + 31);
  EXPECT_EQ(
    rows::Node(rows::Resolve<true>(0x8000000000000009ULL, fluds, 3, 3, 1, nullptr, nullptr, true),
               0),
    local.data() + 39);
}

TEST(CBCDFaceRows, ResolveBoundaryTypes)
{
  std::array<double, 96> bank{};
  // Vacuum, isotropic, arbitrary, reflecting and opposing reflecting OLD input.
  constexpr std::array<CBCD_BoundaryFaceAddress, 5> inputs{{{0, 0},
                                                            {10, 0},
                                                            {20, 0x4000000000000000ULL},
                                                            {30, 0xc000000000000004ULL},
                                                            {60, 0xc000000000000004ULL}}};
  constexpr std::array<std::uint64_t, 4> outputs{0xffffffffffffffffULL, 20, 30, 4};
  constexpr std::array<std::size_t, 5> active{1, 11, 23, 41, 71};
  constexpr std::array<std::size_t, 5> inactive{1, 1, 1, 41, 71};
  CBCD_FLUDSPointerSet fluds;
  fluds.incoming_boundary_map = inputs.data();
  for (std::size_t i = 0; i < inputs.size(); ++i)
  {
    const auto word = rows::Face(rows::FaceKind::BOUNDARY, i, false);
    EXPECT_EQ(word, 0x6000000000000000ULL + i);
    EXPECT_EQ(rows::Node(rows::Resolve<false>(word, fluds, 3, 3, 1, nullptr, bank.data(), true), 2),
              bank.data() + active[i]);
    EXPECT_EQ(
      rows::Node(rows::Resolve<false>(word, fluds, 3, 3, 1, nullptr, bank.data(), false), 2),
      bank.data() + inactive[i]);
  }
  EXPECT_EQ(
    rows::Resolve<true>(0xe000000000000000ULL, fluds, 1, 3, 1, nullptr, bank.data(), true).address,
    nullptr);
  fluds.outgoing_boundary_map = outputs.data();
  EXPECT_EQ(
    rows::Resolve<true>(0xe000000000000000ULL, fluds, 1, 3, 1, nullptr, bank.data(), true).address,
    nullptr);
  EXPECT_EQ(rows::BoundaryOutputWords(1), 1U);
  EXPECT_EQ(rows::BoundaryOutputWords(2), 2U);
  EXPECT_EQ(rows::BoundaryOutputWords(4), 2U);
  const auto singleton =
    rows::Resolve<true>(0xe000000000000001ULL, fluds, 1, 3, 1, nullptr, bank.data(), true);
  EXPECT_EQ(singleton.stride, 0U);
  EXPECT_EQ(rows::Node(singleton, 0), bank.data() + 23);
  EXPECT_EQ(
    rows::Node(
      rows::Resolve<true>(0xe000000000000002ULL, fluds, 3, 3, 1, nullptr, bank.data(), true), 2),
    bank.data() + 41);
}

TEST(CBCDFaceRows, ChainAddressUsesAllBits)
{
  constexpr auto bits = 0xfedcba9876543210ULL;
  const auto head = rows::IncomingHead(1, 2);
  EXPECT_EQ(head, 0x5000000000010002ULL);
  EXPECT_EQ(rows::SameCellWriter(2), 0xc000000100000002ULL);
  EXPECT_EQ(rows::Face(rows::FaceKind::ROOTED, 1, true), 0xa000000000000001ULL);

  EXPECT_EQ(std::bit_cast<std::uint64_t>(std::bit_cast<double>(bits)), bits);
}
