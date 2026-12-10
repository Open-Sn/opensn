// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/cbc_sweep_orderings.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include "gtest/gtest.h"
#include <array>
#include <cmath>
#include <limits>
#include <span>
#include <vector>

using namespace opensn;

namespace
{

const std::array AXIS_NORMALS = {Vector3{0, 0, -1},
                                 Vector3{0, 0, 1},
                                 Vector3{0, -1, 0},
                                 Vector3{0, 1, 0},
                                 Vector3{-1, 0, 0},
                                 Vector3{1, 0, 0}};

UniqueSOGroupings
Group(std::span<const Vector3> normals, std::span<const Vector3> directions)
{
  auto mesh = Mesh::New();
  if (not normals.empty())
  {
    auto cell = std::make_shared<Cell>(CellType::POLYHEDRON, CellType::TETRAHEDRON);
    cell->global_id = mpi_comm.rank();
    cell->partition_id = mpi_comm.rank();
    for (const auto& normal : normals)
    {
      CellFace face;
      face.normal = normal;
      cell->faces.push_back(face);
    }
    mesh->AddGlobalCell(cell);
  }
  return detail::GroupCBCDirectionsByFaceOrientations(
    *mesh, BuildSPDSFaceNeighborInfo(*mesh), directions, 2);
}

} // namespace

TEST(CBCSweepOrderings, AxisAlignedFaces)
{
  const GLCProductQuadrature3DXYZ quadrature(4, 8, 0);
  const auto& directions = quadrature.GetOmegas();
  const std::span<const Vector3> normals = AXIS_NORMALS;
  for (const std::size_t dimension : {1, 2, 3})
  {
    const auto groups = Group(normals.first(2 * dimension), directions);
    ASSERT_EQ(groups.size(), std::size_t{1} << dimension);
    for (const auto& group : groups)
      EXPECT_EQ(group.size(), directions.size() / groups.size());
  }
}

TEST(CBCSweepOrderings, ParallelFacesUseSPDSTolerance)
{
  constexpr double tolerance = FACE_ORIENTATION_TOLERANCE;
  const double above = std::nextafter(tolerance, std::numeric_limits<double>::infinity());
  const std::array directions = {Vector3{0, 0, 1},
                                 Vector3{1, 0, above},
                                 Vector3{1, 0, 0},
                                 Vector3{1, 0, tolerance},
                                 Vector3{1, 0, -tolerance},
                                 Vector3{1, 0, -above}};
  const UniqueSOGroupings expected{{0, 1}, {2, 3, 4}, {5}};
  EXPECT_EQ(Group(std::span(AXIS_NORMALS).first<2>(), directions), expected);
}

TEST(CBCSweepOrderings, TetrahedralFacesSplitAnOctant)
{
  const std::array normals = {
    Vector3{-1, 0, 0}, Vector3{0, -1, 0}, Vector3{0, 0, -1}, Vector3{1, 1, 1}.Normalized()};
  const std::array directions = {Vector3{-1, -1, -1}.Normalized(),
                                 Vector3{-1, -1, 1}.Normalized(),
                                 Vector3{-1, 1, -1}.Normalized(),
                                 Vector3{-1, 1, 1}.Normalized(),
                                 Vector3{1, -1, -1}.Normalized(),
                                 Vector3{1, -1, 1}.Normalized(),
                                 Vector3{1, 1, -1}.Normalized(),
                                 Vector3{1, 1, 1}.Normalized(),
                                 Vector3{1, 1, -4}.Normalized()};
  const UniqueSOGroupings expected{{0}, {1}, {2}, {3}, {4}, {5}, {6}, {7}, {8}};
  EXPECT_EQ(Group(normals, directions), expected);
}

TEST(CBCSweepOrderings, AllRanksMustAgree)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "This test requires two ranks.";
  const std::array directions = {
    Vector3{1, -1, 0}.Normalized(), Vector3{1, 1, 0}.Normalized(), Vector3{1, -1, 0}.Normalized()};
  const std::span axis_normals = AXIS_NORMALS;
  // Rank zero sees one class. Rank one separates the second direction.
  // Additional ranks have zero cells and enter every collective.
  const auto normals =
    mpi_comm.rank() < 2 ? std::span<const Vector3>(axis_normals.subspan(5 - 2 * mpi_comm.rank(), 1))
                        : std::span<const Vector3>{};
  const UniqueSOGroupings expected{{0, 2}, {1}};
  EXPECT_EQ(Group(normals, directions), expected);
}

TEST(CBCSweepOrderings, AHashCollisionStillSplitsTheDirections)
{
  if (mpi_comm.size() < 2)
    GTEST_SKIP() << "This test requires two ranks.";
  const std::array directions = {Vector3{1, -1, 0}.Normalized(),
                                 Vector3{-1, 1, 0}.Normalized(),
                                 Vector3{1, 1, 0}.Normalized(),
                                 Vector3{-1, -1, 0}.Normalized()};
  const std::span axis_normals = AXIS_NORMALS;
  // The two local hashes trade places across ranks. Their global sums are equal.
  const auto normals = mpi_comm.rank() < 2
                         ? std::span<const Vector3>(axis_normals.subspan(4 + mpi_comm.rank(), 1))
                         : std::span<const Vector3>{};
  const UniqueSOGroupings expected{{0, 2}, {1, 3}};
  EXPECT_EQ(Group(normals, directions), expected);
}

TEST(CBCSweepOrderings, RemoteRanksSplitAHashCollision)
{
  if (mpi_comm.size() != 4)
    GTEST_SKIP() << "This test requires four ranks.";

  const std::array directions = {Vector3{1, 1, 0}.Normalized(), Vector3{1, -1, 0}.Normalized()};
  const std::array normals_by_rank = {Vector3{1, 0, 0}, Vector3{0, 1, 0}, Vector3{0, -1, 0}};
  const auto rank = static_cast<std::size_t>(mpi_comm.rank());
  // Ranks one and two exchange their hash contributions, so the global sums agree.
  // Only those ranks see a mismatch. Rank three has no cells.
  const auto normals = rank < normals_by_rank.size()
                         ? std::span<const Vector3>(normals_by_rank).subspan(rank, 1)
                         : std::span<const Vector3>{};
  const UniqueSOGroupings expected{{0}, {1}};
  EXPECT_EQ(Group(normals, directions), expected);
}
