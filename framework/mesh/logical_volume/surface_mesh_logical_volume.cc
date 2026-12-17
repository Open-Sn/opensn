// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/mesh/logical_volume/surface_mesh_logical_volume.h"
#include "framework/mesh/surface_mesh/surface_mesh.h"
#include "framework/parameters/input_parameters.h"
#include <vtkIdList.h>
#include <vtkNew.h>
#include <vtkPoints.h>
#include <vtkPolygon.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <utility>

namespace opensn
{

InputParameters
SurfaceMeshLogicalVolume::GetInputParameters()
{
  InputParameters params = LogicalVolume::GetInputParameters();

  params.AddRequiredParameter<std::shared_ptr<SurfaceMesh>>(
    "surface_mesh", "Handle to a surface mesh that will represent this object");

  return params;
}

std::shared_ptr<SurfaceMeshLogicalVolume>
SurfaceMeshLogicalVolume::Create(const ParameterBlock& params)
{
  return CreateObject<SurfaceMeshLogicalVolume>("SurfaceMeshLogicalVolume", params);
}

SurfaceMeshLogicalVolume::SurfaceMeshLogicalVolume(const InputParameters& params)
  : LogicalVolume(params),
    xbounds_({1.0e6, -1.0e6}),
    ybounds_({1.0e6, -1.0e6}),
    zbounds_({1.0e6, -1.0e6})
{
  const auto surface = params.GetSharedPtrParam<SurfaceMesh>("surface_mesh");
  const auto& vertices = surface->GetVertices();
  const auto append_triangle = [&](const std::array<int, 3>& ids)
  {
    const std::array<Vector3, 3> points{
      vertices.at(ids[0]), vertices.at(ids[1]), vertices.at(ids[2])};
    const auto normal = (points[1] - points[0]).Cross(points[2] - points[0]).Normalized();
    triangles_.push_back({points, normal});
  };
  for (const auto& face : surface->GetTriangles())
    append_triangle(face.v_index);

  vtkNew<vtkPolygon> polygon;
  vtkNew<vtkIdList> triangle_ids;
  vtkNew<vtkPoints> triangle_points;
  // VTK scales this tolerance by the polygon diagonal. Its default can
  // merge distinct vertices of a thin film before the first triangle is cut.
  polygon->SetTolerance(64.0 * std::numeric_limits<double>::epsilon());
  polygon->GetPoints()->SetDataTypeToDouble();
  for (const auto& face : surface->GetPolygons())
  {
    const auto count = static_cast<vtkIdType>(face->v_indices.size());
    polygon->GetPoints()->SetNumberOfPoints(count);
    polygon->GetPointIds()->SetNumberOfIds(count);
    for (vtkIdType i = 0; i < count; ++i)
    {
      const auto& vertex = vertices.at(face->v_indices[i]);
      polygon->GetPoints()->SetPoint(i, vertex.x, vertex.y, vertex.z);
      polygon->GetPointIds()->SetId(i, i);
    }
    triangle_ids->Reset();
    if (not polygon->Triangulate(0, triangle_ids, triangle_points))
      throw std::invalid_argument("Cannot triangulate a polygon in the logical-volume surface.");
    for (vtkIdType i = 0; i < triangle_ids->GetNumberOfIds(); i += 3)
    {
      append_triangle({face->v_indices[triangle_ids->GetId(i)],
                       face->v_indices[triangle_ids->GetId(i + 1)],
                       face->v_indices[triangle_ids->GetId(i + 2)]});
      auto& triangle = triangles_.back();
      if (triangle.normal.Dot(face->geometric_normal) < 0.0)
      {
        std::swap(triangle.vertices[1], triangle.vertices[2]);
        triangle.normal *= -1.0;
      }
    }
  }
  if (triangles_.empty())
    throw std::invalid_argument("A logical-volume surface must contain faces.");

  for (const auto& vertex : vertices)
  {
    const double x = vertex.x;
    const double y = vertex.y;
    const double z = vertex.z;
    if (std::addressof(vertex) == std::addressof(vertices.front()))
    {
      xbounds_[0] = x;
      xbounds_[1] = x;
      ybounds_[0] = y;
      ybounds_[1] = y;
      zbounds_[0] = z;
      zbounds_[1] = z;
    }
    else
    {
      xbounds_[0] = std::min(xbounds_[0], x);
      xbounds_[1] = std::max(xbounds_[1], x);
      ybounds_[0] = std::min(ybounds_[0], y);
      ybounds_[1] = std::max(ybounds_[1], y);
      zbounds_[0] = std::min(zbounds_[0], z);
      zbounds_[1] = std::max(zbounds_[1], z);
    }
  }
}

bool
SurfaceMeshLogicalVolume::Inside(const Vector3& point) const
{
  if (not std::isfinite(point.x) or not std::isfinite(point.y) or not std::isfinite(point.z) or
      point.x < xbounds_[0] or point.x > xbounds_[1] or point.y < ybounds_[0] or
      point.y > ybounds_[1] or point.z < zbounds_[0] or point.z > zbounds_[1])
    return false;

  constexpr double roundoff = 64.0 * std::numeric_limits<double>::epsilon();

  // Cheap pass. A point on the inner side of every face plane of a closed, outward-oriented
  // surface is inside, even when the surface is not convex. A point within roundoff of a
  // plane counts as on its inner side, as on a face in the solid-angle pass below.
  bool inside_all_planes = true;
  for (const auto& triangle : triangles_)
  {
    const Vector3 offset = triangle.vertices[0] - point;
    if (offset.Dot(triangle.normal) < -roundoff * offset.Norm())
    {
      inside_all_planes = false;
      break;
    }
  }
  if (inside_all_planes)
    return true;

  // A closed oriented surface subtends +/-4 pi inside and zero outside. This is linear
  // in the number of triangles, including on nonconvex skins.
  double solid_angle = 0.0;
  for (const auto& triangle : triangles_)
  {
    const auto& [v0, v1, v2] = triangle.vertices;
    const std::array<Vector3, 3> offset{v0 - point, v1 - point, v2 - point};
    const std::array<double, 3> length{offset[0].Norm(), offset[1].Norm(), offset[2].Norm()};
    if (length[0] == 0.0 or length[1] == 0.0 or length[2] == 0.0)
      return true;

    // Handle points on a face or edge explicitly. The solid angle is ambiguous there.
    if (std::abs(offset[0].Dot(triangle.normal)) <=
        roundoff * std::max({length[0], length[1], length[2]}))
    {
      const auto& normal = triangle.normal;
      const double area_tolerance = roundoff * (v1 - v0).Cross(v2 - v0).Norm();
      if ((v1 - v0).Cross(-1.0 * offset[0]).Dot(normal) >= -area_tolerance and
          (v2 - v1).Cross(-1.0 * offset[1]).Dot(normal) >= -area_tolerance and
          (v0 - v2).Cross(-1.0 * offset[2]).Dot(normal) >= -area_tolerance)
        return true;
    }

    const auto a = offset[0] / length[0];
    const auto b = offset[1] / length[1];
    const auto c = offset[2] / length[2];
    solid_angle += 2.0 * std::atan2(a.Dot(b.Cross(c)), 1.0 + a.Dot(b) + b.Dot(c) + c.Dot(a));
  }

  return std::abs(solid_angle) > 2.0 * std::numbers::pi;
}

} // namespace opensn
