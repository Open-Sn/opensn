// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "framework/math/quadratures/spatial/line_quadrature.h"
#include "framework/math/spatial_discretization/cell_mappings/finite_element/piecewise_linear/piecewise_linear_polygon_mapping.h"
#include "framework/math/spatial_discretization/cell_mappings/finite_element/piecewise_linear/piecewise_linear_slab_mapping.h"
#include "framework/math/spatial_discretization/cell_mappings/finite_element/piecewise_linear/piecewise_linear_polyhedron_mapping.h"
#include "framework/runtime.h"
#include "gtest/gtest.h"

using namespace opensn;

namespace
{
void
CheckReusedValues(const CellMapping& mapping, const Vector3& centroid)
{
  Vector<double> values;
  mapping.ShapeValues(centroid, values);
  const Vector3 outside(2., 2., 2.);
  for (unsigned int i = 0; i < values.Rows(); ++i)
    ASSERT_GT(values(i), 0.);
  mapping.ShapeValues(outside, values);
  for (unsigned int i = 0; i < values.Rows(); ++i)
  {
    EXPECT_DOUBLE_EQ(mapping.ShapeValue(i, outside), 0.);
    EXPECT_DOUBLE_EQ(values(i), 0.);
  }
}
} // namespace

TEST(PieceWiseLinearMapping, ReusedShapeValues)
{
  if (mpi_comm.size() > 1)
    GTEST_SKIP();

  const LineQuadrature line(QuadratureOrder::SECOND);
  const TriangleQuadrature triangle(QuadratureOrder::SECOND);
  const TetrahedraQuadrature tetrahedron(QuadratureOrder::SECOND);
  auto grid = BuildLineMesh(1., 1, 0.);
  const auto& slab = grid->GetLocalCell(0);
  CheckReusedValues(PieceWiseLinearSlabMapping(slab, grid, line), slab.centroid);

  grid = BuildSquareMesh(1., 1, 0.);
  const auto& square = grid->GetLocalCell(0);
  CheckReusedValues(PieceWiseLinearPolygonMapping(square, grid, triangle, line), square.centroid);

  grid = BuildBoxMesh(1., 1, 0.);
  const auto& box = grid->GetLocalCell(0);
  CheckReusedValues(PieceWiseLinearPolyhedronMapping(box, grid, tetrahedron, triangle),
                    box.centroid);
}
