// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

// Tests of the unit cell integrals (UnitCellMatrices, UnitCellDiffusionMatrices).
//
// The face integrals are stored by face node. The tests check, for each cell type and for the
// Cartesian, RZ (w = x), and spherical (w = z^2) weights, that
//  (a) every stored face integral equals the full-size integral over all cell nodes, evaluated here
//      from the mapping's finite-element data, at the cell nodes of its face nodes;
//  (b) the entries of that full-size integral for cell nodes off the face are exactly zero, so
//      nothing is lost by not storing them;
//  (c) the integrals satisfy the partition of unity, sum_j b_j = 1 and sum_j grad b_j = 0: the face
//      shape integrals add up to the weighted face area, each row of the face mass matrix adds up
//      to the face shape integral of its row, and each row of the face gradient integrals and of
//      the stiffness matrix adds up to zero. The Cartesian face area is checked against the mesh
//      geometry, as are the RZ face area of 2D faces (segments) and the spherical one of 1D faces.

#include "test/unit/common/mesh_builders.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/math/spatial_discretization/finite_element/finite_element_data.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/math/spatial_weight_function.h"
#include "framework/mesh/mesh/mesh.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

constexpr double eps = std::numeric_limits<double>::epsilon();

/// Full-size face integrals of one face, over all cell nodes, as the unit integrals were stored
/// before they were stored by face node.
struct FullFaceIntegrals
{
  DenseMatrix<double> mass;
  Vector<double> shape;
  DenseMatrix<Vector3> shape_grad;
  double weighted_area = 0.0;
};

FullFaceIntegrals
ComputeFullFaceIntegrals(const CellMapping& mapping,
                         const size_t f,
                         const SpatialWeightFunction& swf)
{
  const auto fe = mapping.MakeSurfaceFiniteElementData(f);
  const size_t n = mapping.GetNumNodes();
  FullFaceIntegrals full{
    DenseMatrix<double>(n, n, 0.0), Vector<double>(n, 0.0), DenseMatrix<Vector3>(n, n), 0.0};
  for (size_t i = 0; i < n; ++i)
  {
    for (size_t j = 0; j < n; ++j)
      for (const auto qp : fe.GetQuadraturePointIndices())
      {
        full.mass(i, j) +=
          swf(fe.QPointXYZ(qp)) * fe.ShapeValue(i, qp) * fe.ShapeValue(j, qp) * fe.JxW(qp);
        full.shape_grad(i, j) +=
          swf(fe.QPointXYZ(qp)) * fe.ShapeValue(i, qp) * fe.ShapeGrad(j, qp) * fe.JxW(qp);
      }
    for (const auto qp : fe.GetQuadraturePointIndices())
      full.shape(i) += swf(fe.QPointXYZ(qp)) * fe.ShapeValue(i, qp) * fe.JxW(qp);
  }
  for (const auto qp : fe.GetQuadraturePointIndices())
    full.weighted_area += swf(fe.QPointXYZ(qp)) * fe.JxW(qp);
  return full;
}

/// The weighted area of a face from the mesh geometry, where it is exact without quadrature, or a
/// negative value where it is not checked.
double
GeometricWeightedArea(const Mesh& grid, const CellFace& face, const CoordinateSystemType coord_sys)
{
  switch (coord_sys)
  {
    case CoordinateSystemType::CARTESIAN:
      return face.area;
    case CoordinateSystemType::CYLINDRICAL:
      // A segment: the integral of x is its length times the mean of the end-point x values.
      if (face.vertex_ids.size() == 2 and grid.GetDimension() == 2)
      {
        const auto& v0 = grid.GlobalVertex(face.vertex_ids[0]);
        const auto& v1 = grid.GlobalVertex(face.vertex_ids[1]);
        return (v1 - v0).Norm() * 0.5 * (v0.x + v1.x);
      }
      return -1.0;
    case CoordinateSystemType::SPHERICAL:
      // A point at z: the weight is z^2.
      if (grid.GetDimension() == 1)
        return face.area * face.centroid.z * face.centroid.z;
      return -1.0;
    default:
      return -1.0;
  }
}

/// |a - b| within a few rounding errors of scale.
void
ExpectClose(const double a, const double b, const double scale, const std::string& what)
{
  EXPECT_LE(std::fabs(a - b), 16.0 * eps * scale) << what << ": " << a << " vs " << b;
}

double
MaxAbs(const DenseMatrix<double>& m)
{
  double v = 0.0;
  for (size_t i = 0; i < m.Rows(); ++i)
    for (size_t j = 0; j < m.Columns(); ++j)
      v = std::max(v, std::fabs(m(i, j)));
  return v;
}

double
MaxAbs(const DenseMatrix<Vector3>& m)
{
  double v = 0.0;
  for (size_t i = 0; i < m.Rows(); ++i)
    for (size_t j = 0; j < m.Columns(); ++j)
      v = std::max({v, std::fabs(m(i, j).x), std::fabs(m(i, j).y), std::fabs(m(i, j).z)});
  return v;
}

/// Checks (a), (b), and (c) of every local cell of a mesh, for every weight.
void
CheckMesh(const std::shared_ptr<Mesh>& grid, const std::string& name, size_t max_cells = 0)
{
  const auto sdm = PieceWiseLinearDiscontinuous::New(grid);
  for (const auto coord_sys : {CoordinateSystemType::CARTESIAN,
                               CoordinateSystemType::CYLINDRICAL,
                               CoordinateSystemType::SPHERICAL})
  {
    const auto swf = SpatialWeightFunction::FromCoordinateType(coord_sys);
    size_t num_cells = 0;
    for (const auto& cell : grid->GetLocalCells())
    {
      if (max_cells > 0 and num_cells++ == max_cells)
        break;
      const auto& mapping = sdm->GetCellMapping(*cell);
      const size_t n = mapping.GetNumNodes();
      const auto matrices = ComputeUnitCellIntegrals(*sdm, *cell, coord_sys);
      const auto diffusion = ComputeUnitCellDiffusionIntegrals(*sdm, *cell, coord_sys);
      const std::string where = name + " w=" + std::to_string(static_cast<int>(coord_sys)) +
                                " cell " + std::to_string(cell->global_id);

      // Shapes
      ASSERT_EQ(matrices.intS_shapeFI_shapeFJ.size(), cell->faces.size()) << where;
      ASSERT_EQ(matrices.intS_shapeFI.size(), cell->faces.size()) << where;
      ASSERT_EQ(diffusion.intS_shapeFI_gradshapeJ.size(), cell->faces.size()) << where;
      ASSERT_EQ(diffusion.intV_gradshapeI_gradshapeJ.Rows(), n) << where;
      ASSERT_EQ(diffusion.intV_gradshapeI_gradshapeJ.Columns(), n) << where;

      // Stiffness rows add up to zero.
      const auto& K = diffusion.intV_gradshapeI_gradshapeJ;
      const double K_scale = MaxAbs(K) * static_cast<double>(n);
      for (size_t i = 0; i < n; ++i)
      {
        double row = 0.0;
        for (size_t j = 0; j < n; ++j)
          row += K(i, j);
        ExpectClose(row, 0.0, K_scale, where + " K row");
      }

      for (size_t f = 0; f < cell->faces.size(); ++f)
      {
        const size_t nf = mapping.GetNumFaceNodes(f);
        const auto full = ComputeFullFaceIntegrals(mapping, f, *swf);
        const auto& M = matrices.intS_shapeFI_shapeFJ[f];
        const auto& S = matrices.intS_shapeFI[f];
        const auto& G = diffusion.intS_shapeFI_gradshapeJ[f];
        const std::string face_where = where + " face " + std::to_string(f);
        ASSERT_EQ(M.Rows(), nf) << face_where;
        ASSERT_EQ(M.Columns(), nf) << face_where;
        ASSERT_EQ(S.size(), nf) << face_where;
        ASSERT_EQ(G.Rows(), nf) << face_where;
        ASSERT_EQ(G.Columns(), n) << face_where;

        // (a) Stored entries equal the full-size integrals at the face nodes' cell nodes.
        const double M_scale = MaxAbs(full.mass);
        const double G_scale = MaxAbs(full.shape_grad);
        double S_scale = 0.0;
        for (size_t i = 0; i < n; ++i)
          S_scale = std::max(S_scale, std::fabs(full.shape(i)));
        const auto face_node_of = MapCellNodesToFaceNodes(mapping, f);
        ASSERT_EQ(face_node_of.size(), n) << face_where;
        for (size_t fi = 0; fi < nf; ++fi)
        {
          const int i = mapping.MapFaceNode(f, fi);
          EXPECT_EQ(face_node_of[i], static_cast<int>(fi)) << face_where;
          ExpectClose(S(fi), full.shape(i), S_scale, face_where + " shape");
          for (size_t fj = 0; fj < nf; ++fj)
            ExpectClose(
              M(fi, fj), full.mass(i, mapping.MapFaceNode(f, fj)), M_scale, face_where + " mass");
          for (size_t j = 0; j < n; ++j)
          {
            ExpectClose(G(fi, j).x, full.shape_grad(i, j).x, G_scale, face_where + " grad x");
            ExpectClose(G(fi, j).y, full.shape_grad(i, j).y, G_scale, face_where + " grad y");
            ExpectClose(G(fi, j).z, full.shape_grad(i, j).z, G_scale, face_where + " grad z");
          }
        }

        // (b) The full-size entries of cell nodes off the face are exactly zero.
        size_t num_off_face = 0;
        for (size_t i = 0; i < n; ++i)
        {
          if (face_node_of[i] >= 0)
            continue;
          ++num_off_face;
          EXPECT_EQ(full.shape(i), 0.0) << face_where << " node " << i;
          for (size_t j = 0; j < n; ++j)
          {
            EXPECT_EQ(full.mass(i, j), 0.0) << face_where << " node " << i;
            EXPECT_EQ(full.shape_grad(i, j).x, 0.0) << face_where << " node " << i;
            EXPECT_EQ(full.shape_grad(i, j).y, 0.0) << face_where << " node " << i;
            EXPECT_EQ(full.shape_grad(i, j).z, 0.0) << face_where << " node " << i;
          }
        }
        EXPECT_EQ(num_off_face, n - nf) << face_where;

        // (c) Partition of unity.
        double area = 0.0;
        for (size_t fi = 0; fi < nf; ++fi)
        {
          area += S(fi);
          double mass_row = 0.0;
          for (size_t fj = 0; fj < nf; ++fj)
            mass_row += M(fi, fj);
          ExpectClose(mass_row, S(fi), M_scale * static_cast<double>(nf), face_where + " mass row");
          Vector3 grad_row;
          for (size_t j = 0; j < n; ++j)
            grad_row += G(fi, j);
          const double grad_scale = G_scale * static_cast<double>(n);
          ExpectClose(grad_row.x, 0.0, grad_scale, face_where + " grad row x");
          ExpectClose(grad_row.y, 0.0, grad_scale, face_where + " grad row y");
          ExpectClose(grad_row.z, 0.0, grad_scale, face_where + " grad row z");
        }
        const double area_scale = S_scale * static_cast<double>(nf);
        ExpectClose(area, full.weighted_area, area_scale, face_where + " area");
        const double geometric = GeometricWeightedArea(*grid, cell->faces[f], coord_sys);
        if (geometric >= 0.0)
        {
          EXPECT_LE(std::fabs(area - geometric), 1.0e-13 * std::max(area_scale, 1.0))
            << face_where << " geometric area: " << area << " vs " << geometric;
        }
      }
    }
  }
}

} // namespace

TEST(UnitCellMatricesTest, Slab)
{
  CheckMesh(BuildLineMesh(1.0, 4, 0.5), "slab");
}

TEST(UnitCellMatricesTest, OrthogonalQuadrilaterals)
{
  CheckMesh(BuildSquareMesh(1.0, 3, 0.25), "quads");
}

TEST(UnitCellMatricesTest, DistortedPolygons)
{
  const auto mfile =
    std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "shestakov_quad_a0.05_n8.vtu";
  CheckMesh(BuildMeshFromFile(mfile), "distorted quads");
}

TEST(UnitCellMatricesTest, OrthogonalHexahedra)
{
  CheckMesh(BuildBoxMesh(1.0, 2, 0.25), "hexes");
}

TEST(UnitCellMatricesTest, Tetrahedra)
{
  const auto mfile =
    std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "gmsh_all_tets.vtu";
  CheckMesh(BuildMeshFromFile(mfile), "tets", 40);
}

TEST(UnitCellMatricesTest, ExtrudedPolyhedra)
{
  const auto mfile =
    std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" / "shestakov_quad_a0.05_n8.vtu";
  CheckMesh(BuildExtrudedMeshFromFile(mfile, 1.0, 2), "extruded", 40);
}
