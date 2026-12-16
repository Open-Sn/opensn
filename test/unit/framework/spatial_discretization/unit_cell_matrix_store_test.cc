// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

// Tests of UnitCellMatrixStore, which keeps the unit cell matrices of all local cells in a few
// contiguous arrays. Every value the store returns, through its views or its raw accessors, must
// be exactly the value ComputeUnitCellIntegrals gives for the cell, since the sweeps and the other
// consumers must compute exactly what they computed from separately stored matrices.

#include "test/unit/common/mesh_builders.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrix_store.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <cstddef>
#include <filesystem>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <type_traits>

using namespace opensn;

namespace
{

static_assert(not std::is_copy_constructible_v<UnitCellMatrixStore>);
static_assert(not std::is_copy_assignable_v<UnitCellMatrixStore>);
static_assert(not std::is_move_constructible_v<UnitCellMatrixStore>);
static_assert(not std::is_move_assignable_v<UnitCellMatrixStore>);

/// Hexahedra, tetrahedra, pyramids, and prisms, so cells and faces have different node counts.
std::shared_ptr<Mesh>
BuildHybridMesh()
{
  return BuildMeshFromFile(std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" /
                           "gmsh_hybrid_v41.msh");
}

/// Checks every value of the store against ComputeUnitCellIntegrals, exactly.
void
CheckStoreMatchesIntegrals(const UnitCellMatrixStore& store,
                           const SpatialDiscretization& sdm,
                           const CoordinateSystemType coord_sys,
                           const std::string& what)
{
  const auto& grid = *sdm.GetGrid();
  ASSERT_TRUE(store.IsBuilt()) << what;
  ASSERT_EQ(store.size(), grid.GetLocalCellCount()) << what;

  for (const auto& cell : grid.GetLocalCells())
  {
    const auto c = cell->local_id;
    const auto where = what + " cell " + std::to_string(c);
    const auto& mapping = sdm.GetCellMapping(*cell);
    const std::size_t n = mapping.GetNumNodes();
    const auto expected = ComputeUnitCellIntegrals(sdm, *cell, coord_sys);
    const auto view = store[c];

    ASSERT_EQ(view.intV_shapeI_gradshapeJ.Rows(), n) << where;
    ASSERT_EQ(view.intV_shapeI_gradshapeJ.Columns(), n) << where;
    ASSERT_EQ(view.intV_shapeI_shapeJ.Rows(), n) << where;
    ASSERT_EQ(view.intV_shapeI_shapeJ.Columns(), n) << where;
    ASSERT_EQ(view.intV_shapeI.size(), n) << where;
    ASSERT_EQ(view.intS_shapeFI_shapeFJ.size(), cell->faces.size()) << where;
    ASSERT_EQ(view.intS_shapeFI.size(), cell->faces.size()) << where;

    const Vector3* gradient = store.GetGradientMatrix(c);
    const double* mass = store.GetMassMatrix(c);
    EXPECT_EQ(gradient, view.intV_shapeI_gradshapeJ.data()) << where;
    EXPECT_EQ(mass, view.intV_shapeI_shapeJ.data()) << where;
    for (std::size_t i = 0; i < n; ++i)
    {
      EXPECT_EQ(view.intV_shapeI(i), expected.intV_shapeI(i)) << where;
      for (std::size_t j = 0; j < n; ++j)
      {
        const auto& G = expected.intV_shapeI_gradshapeJ(i, j);
        EXPECT_EQ(view.intV_shapeI_gradshapeJ(i, j).x, G.x) << where;
        EXPECT_EQ(view.intV_shapeI_gradshapeJ(i, j).y, G.y) << where;
        EXPECT_EQ(view.intV_shapeI_gradshapeJ(i, j).z, G.z) << where;
        EXPECT_EQ(gradient[i * n + j].x, G.x) << where;
        EXPECT_EQ(view.intV_shapeI_shapeJ(i, j), expected.intV_shapeI_shapeJ(i, j)) << where;
        EXPECT_EQ(mass[i * n + j], expected.intV_shapeI_shapeJ(i, j)) << where;
      }
    }

    // ToDenseMatrix is an exact copy.
    const auto mass_copy = view.intV_shapeI_shapeJ.ToDenseMatrix();
    ASSERT_EQ(mass_copy.Rows(), n) << where;
    ASSERT_EQ(mass_copy.Columns(), n) << where;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j)
        EXPECT_EQ(mass_copy(i, j), expected.intV_shapeI_shapeJ(i, j)) << where;

    for (std::size_t f = 0; f < cell->faces.size(); ++f)
    {
      const auto face_where = where + " face " + std::to_string(f);
      const std::size_t nf = mapping.GetNumFaceNodes(f);
      const auto face_mass = view.intS_shapeFI_shapeFJ[f];
      const auto face_shape = view.intS_shapeFI[f];
      ASSERT_EQ(face_mass.Rows(), nf) << face_where;
      ASSERT_EQ(face_mass.Columns(), nf) << face_where;
      ASSERT_EQ(face_shape.size(), nf) << face_where;
      EXPECT_EQ(store.GetFaceMassMatrix(c, f), face_mass.data()) << face_where;
      EXPECT_EQ(store.GetFaceShapeIntegrals(c, f), face_shape.data()) << face_where;
      // The face shape integrals follow the face mass matrix, as the AAH sweeps read them.
      EXPECT_EQ(face_shape.data(), face_mass.data() + nf * nf) << face_where;
      for (std::size_t fi = 0; fi < nf; ++fi)
      {
        EXPECT_EQ(face_shape(fi), expected.intS_shapeFI[f](fi)) << face_where;
        for (std::size_t fj = 0; fj < nf; ++fj)
          EXPECT_EQ(face_mass(fi, fj), expected.intS_shapeFI_shapeFJ[f](fi, fj)) << face_where;
      }
    }
  }
}

} // namespace

TEST(UnitCellMatrixStoreTest, UnbuiltStoreIsEmpty)
{
  const UnitCellMatrixStore store;
  EXPECT_FALSE(store.IsBuilt());
  EXPECT_EQ(store.size(), 0U);
  EXPECT_THROW(static_cast<void>(store.at(0)), std::out_of_range);
}

TEST(UnitCellMatrixStoreTest, MatchesTheIntegralsOfMixedCells)
{
  const auto grid = BuildHybridMesh();
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);

  // The mesh must have cells and faces of different node counts for this test to mean anything.
  // On several ranks, one rank can own cells of one type only, so this is checked on one rank.
  std::set<std::size_t> cell_node_counts, face_node_counts;
  for (const auto& cell : grid->GetLocalCells())
  {
    const auto& mapping = sdm->GetCellMapping(*cell);
    cell_node_counts.insert(mapping.GetNumNodes());
    for (std::size_t f = 0; f < cell->faces.size(); ++f)
      face_node_counts.insert(mapping.GetNumFaceNodes(f));
  }
  if (opensn::mpi_comm.size() == 1)
  {
    ASSERT_GE(cell_node_counts.size(), 2U);
    ASSERT_GE(face_node_counts.size(), 2U);
  }

  const UnitCellMatrixStore store(*sdm);
  CheckStoreMatchesIntegrals(store, *sdm, CoordinateSystemType::CARTESIAN, "hybrid");
  EXPECT_GT(store.GetNumBytes(), 0U);
}

TEST(UnitCellMatrixStoreTest, UsesTheCoordinateSystemWeight)
{
  const auto grid = BuildSquareMesh(1.0, 3, 0.25);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  UnitCellMatrixStore store;
  store.Build(*sdm, CoordinateSystemType::CYLINDRICAL);
  CheckStoreMatchesIntegrals(store, *sdm, CoordinateSystemType::CYLINDRICAL, "rz quads");
}

TEST(UnitCellMatrixStoreTest, SecondBuildThrowsAndLeavesTheStoreUnchanged)
{
  const auto grid = BuildBoxMesh(1.0, 2, 0.0);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  UnitCellMatrixStore store(*sdm);
  // A rank can own no cells when the test runs on several ranks.
  const bool has_cells = store.size() > 0;
  const double* mass = has_cells ? store.GetMassMatrix(0) : nullptr;
  const Vector3* gradient = has_cells ? store.GetGradientMatrix(0) : nullptr;

  EXPECT_THROW(store.Build(*sdm), std::logic_error);

  if (has_cells)
  {
    EXPECT_EQ(store.GetMassMatrix(0), mass);
    EXPECT_EQ(store.GetGradientMatrix(0), gradient);
  }
  CheckStoreMatchesIntegrals(store, *sdm, CoordinateSystemType::CARTESIAN, "after second build");
}

TEST(UnitCellMatrixStoreTest, AtChecksTheCellIndex)
{
  const auto grid = BuildLineMesh(1.0, 4, 0.0);
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  const UnitCellMatrixStore store(*sdm);
  ASSERT_EQ(store.size(), grid->GetLocalCellCount());
  if (store.size() > 0)
  {
    EXPECT_NO_THROW(static_cast<void>(store.at(store.size() - 1)));
  }
  EXPECT_THROW(static_cast<void>(store.at(store.size())), std::out_of_range);
}
