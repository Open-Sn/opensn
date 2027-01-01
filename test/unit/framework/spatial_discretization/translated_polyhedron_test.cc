// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/spatial_discretization/cell_mappings/finite_element/piecewise_linear/piecewise_linear_polyhedron_mapping.h"
#include "framework/mesh/mesh/mesh.h"
#include "gtest/gtest.h"
#include <array>
#include <cfenv>
#include <limits>
#include <memory>
#include <stdexcept>

using namespace opensn;

TEST(PieceWiseLinearPolyhedronMapping, TranslatedFace)
{
  const TetrahedraQuadrature volume(QuadratureOrder::SECOND);
  const TriangleQuadrature surface(QuadratureOrder::SECOND);
  for (const double offset : {0., 32., 64., 16384.})
    for (const double scale : {0.125, 1., 8.})
    {
      SCOPED_TRACE(offset);
      SCOPED_TRACE(scale);
      const Vector3 origin(offset, offset, offset);
      const auto grid = std::make_shared<Mesh>();
      // The point is exactly on the sloped face z = x + y in local coordinates.
      const auto point = origin + Vector3(0.25, 0.25, 0.5) * scale;
      const double height = scale / 64.;
      grid->AddGlobalVertex(0, origin);
      grid->AddGlobalVertex(1, origin + Vector3(scale, 0., scale));
      grid->AddGlobalVertex(2, origin + Vector3(0., scale, scale));
      grid->AddGlobalVertex(3, point + Vector3(0., 0., height));
      Cell cell(CellType::POLYHEDRON, CellType::TETRAHEDRON);
      cell.vertex_ids = {0, 1, 2, 3};
      cell.faces.resize(4);
      cell.faces[0].vertex_ids = {0, 2, 1};
      cell.faces[1].vertex_ids = {0, 1, 3};
      cell.faces[2].vertex_ids = {1, 2, 3};
      cell.faces[3].vertex_ids = {0, 3, 2};
      cell.ComputeGeometricInfo(grid.get());
      PieceWiseLinearPolyhedronMapping mapping(cell, grid, volume, surface);
      for (const double t : {-1., -0x1p-18, 0., 0x1p-18, 0.5})
      {
        SCOPED_TRACE(t);
        const auto p = point + Vector3(0., 0., height * t);
        const std::array<double, 4> barycentric{
          0.5 * (1. - t), 0.25 * (1. - t), 0.25 * (1. - t), t};
        Vector<double> values;
        mapping.ShapeValues(p, values);
        for (size_t i = 0; i < 4; ++i)
        {
          const double expected = t < 0. ? 0. : barycentric[i];
          EXPECT_NEAR(values(i), expected, 1.e-12);
          EXPECT_NEAR(mapping.ShapeValue(i, p), expected, 1.e-12);
        }
        EXPECT_NEAR(height * mapping.GradShapeValue(3, p).z, t < 0. ? 0. : 1., 1.e-12);
      }
    }
}

TEST(PieceWiseLinearPolyhedronMapping, PointOnThinTiltedFace)
{
  const TetrahedraQuadrature volume(QuadratureOrder::SECOND);
  const TriangleQuadrature surface(QuadratureOrder::SECOND);
  const auto grid = std::make_shared<Mesh>();
  const double height = 0x1p-9;
  // The point and every vertex are exactly representable. The bottom
  // face satisfies z = 3x + y/2, and its opposite vertex is just above it.
  grid->AddGlobalVertex(0, Vector3());
  grid->AddGlobalVertex(1, Vector3(1., 0., 3.));
  grid->AddGlobalVertex(2, Vector3(0., 1., 0.5));
  grid->AddGlobalVertex(3, Vector3(0.25, 0.25, 0.875 + height));
  Cell cell(CellType::POLYHEDRON, CellType::TETRAHEDRON);
  cell.vertex_ids = {0, 1, 2, 3};
  cell.faces.resize(4);
  cell.faces[0].vertex_ids = {0, 2, 1};
  cell.faces[1].vertex_ids = {0, 1, 3};
  cell.faces[2].vertex_ids = {1, 2, 3};
  cell.faces[3].vertex_ids = {0, 3, 2};
  cell.ComputeGeometricInfo(grid.get());
  PieceWiseLinearPolyhedronMapping mapping(cell, grid, volume, surface);

  for (const double t : {-0x1p-28, 0., 0x1p-28})
  {
    SCOPED_TRACE(t);
    const Vector3 p(7. / 16., 5. / 16., 47. / 32. + height * t);
    const std::array<double, 4> weights{.25 - .5 * t, 7. / 16. - .25 * t, 5. / 16. - .25 * t, t};
    Vector<double> values;
    mapping.ShapeValues(p, values);
    for (size_t i = 0; i < 4; ++i)
    {
      const double expected = t < 0. ? 0. : weights[i];
      EXPECT_NEAR(mapping.ShapeValue(i, p), expected, 3.e-12);
      EXPECT_NEAR(values(i), expected, 3.e-12);
    }
    EXPECT_NEAR(height * mapping.GradShapeValue(3, p).z, t < 0. ? 0. : 1., 3.e-12);
  }
}

// A needle-shaped tetrahedron with unit length and a base triangle of edge e = 2^-14 to 2^-20 in
// a general orientation. One determinant of the cell has a relative error of about eps / e^2, which
// shifts the shape values at the vertices by about 1e-8 for e = 2^-14. Rounding the coordinates
// alone limits them to about eps / e, which exceeds the fixed margin of 1e-12 of the containment
// test for e <= 2^-13. The shape functions must be 1 at their own vertex and 0 at the others within
// a small multiple of eps / e.
TEST(PieceWiseLinearPolyhedronMapping, NeedleTetrahedronNodalIdentity)
{
  const TetrahedraQuadrature volume(QuadratureOrder::SECOND);
  const TriangleQuadrature surface(QuadratureOrder::SECOND);
  for (const double e : {0x1p-14, 0x1p-15, 0x1p-16, 0x1p-18, 0x1p-20})
  {
    SCOPED_TRACE(e);
    const double tol = 64. * std::numeric_limits<double>::epsilon() / e;
    const std::array<Vector3, 4> vertices{Vector3(0.1, 0.2, 0.3),
                                          Vector3(1. + 0.37 * e, 0.9 - 0.21 * e, 1.1 + 0.13 * e),
                                          Vector3(1. + 0.11 * e, 0.9 + 0.83 * e, 1.1 - 0.29 * e),
                                          Vector3(1. - 0.47 * e, 0.9 + 0.19 * e, 1.1 + 0.61 * e)};
    const auto grid = std::make_shared<Mesh>();
    for (size_t i = 0; i < 4; ++i)
      grid->AddGlobalVertex(i, vertices[i]);
    Cell cell(CellType::POLYHEDRON, CellType::TETRAHEDRON);
    cell.vertex_ids = {0, 1, 2, 3};
    cell.faces.resize(4);
    cell.faces[0].vertex_ids = {0, 2, 1};
    cell.faces[1].vertex_ids = {0, 1, 3};
    cell.faces[2].vertex_ids = {1, 2, 3};
    cell.faces[3].vertex_ids = {0, 3, 2};
    cell.ComputeGeometricInfo(grid.get());
    PieceWiseLinearPolyhedronMapping mapping(cell, grid, volume, surface);
    for (size_t v = 0; v < 4; ++v)
    {
      SCOPED_TRACE(v);
      Vector<double> values;
      mapping.ShapeValues(vertices[v], values);
      for (size_t i = 0; i < 4; ++i)
      {
        const double expected = i == v ? 1. : 0.;
        EXPECT_NEAR(values(i), expected, tol);
        EXPECT_NEAR(mapping.ShapeValue(i, vertices[v]), expected, tol);
      }
    }
  }
}

// A tetrahedron whose vertices do not span a volume has no barycentric coordinates. The mapping
// rejects it instead of returning zero shape values inside the cell.
TEST(PieceWiseLinearPolyhedronMapping, DegenerateTetrahedronThrows)
{
  const TetrahedraQuadrature volume(QuadratureOrder::SECOND);
  const TriangleQuadrature surface(QuadratureOrder::SECOND);
  const auto grid = std::make_shared<Mesh>();
  grid->AddGlobalVertex(0, Vector3(0., 0., 0.));
  grid->AddGlobalVertex(1, Vector3(1., 0., 0.));
  grid->AddGlobalVertex(2, Vector3(0., 1., 0.));
  grid->AddGlobalVertex(3, Vector3(1., 1., 0.));
  Cell cell(CellType::POLYHEDRON, CellType::TETRAHEDRON);
  cell.vertex_ids = {0, 1, 2, 3};
  cell.faces.resize(4);
  cell.faces[0].vertex_ids = {0, 2, 1};
  cell.faces[1].vertex_ids = {0, 1, 3};
  cell.faces[2].vertex_ids = {1, 2, 3};
  cell.faces[3].vertex_ids = {0, 3, 2};
  cell.ComputeGeometricInfo(grid.get());
  // Reject the cell before computing any quotient with a zero denominator.
  std::fenv_t env;
  ASSERT_EQ(std::feholdexcept(&env), 0);
  EXPECT_THROW(PieceWiseLinearPolyhedronMapping(cell, grid, volume, surface),
               std::invalid_argument);
  const int exceptions = std::fetestexcept(FE_DIVBYZERO | FE_INVALID);
  EXPECT_EQ(std::fesetenv(&env), 0);
  EXPECT_EQ(exceptions, 0);
}
