// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/spatial_discretization/cell_mappings/finite_element/piecewise_linear/piecewise_linear_polygon_mapping.h"
#include "framework/math/quadratures/spatial/line_quadrature.h"
#include "framework/math/quadratures/spatial/triangle_quadrature.h"
#include "framework/math/spatial_discretization/finite_element/finite_element_data.h"
#include "framework/math/spatial_discretization/cell_mappings/finite_element/piecewise_linear/side_center_weights.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/utils/error.h"
#include <algorithm>
#include <string>

namespace opensn
{

PieceWiseLinearPolygonMapping::PieceWiseLinearPolygonMapping(
  const Cell& poly_cell,
  std::shared_ptr<Mesh> ref_grid,
  const TriangleQuadrature& volume_quadrature,
  const LineQuadrature& surface_quadrature)
  : PieceWiseLinearBaseMapping(
      ref_grid, poly_cell, poly_cell.vertex_ids.size(), MakeFaceNodeMapping(poly_cell)),
    volume_quadrature_(volume_quadrature),
    surface_quadrature_(surface_quadrature),
    num_of_subtris_(poly_cell.faces.size()),
    center_weights_(num_of_subtris_, 1.0 / static_cast<double>(num_of_subtris_)),
    // Get raw vertices
    vc_(poly_cell.centroid)
{
  // Move the center if the centroid would invert a side triangle. Keep the moved center relative to
  // a vertex. Adding a large coordinate to it could round it onto an edge.
  const Vector3& origin = node_locations_.front();
  Vector3 center_offset;
  bool center_moved = false;
  const auto side_measure = [&](const CellFace& face, const Vector3& center)
  {
    const auto& v0 = grid_->GlobalVertex(face.vertex_ids[0]);
    const auto side = grid_->GlobalVertex(face.vertex_ids[1]) - v0;
    const auto to_center = center - v0;
    return side.x * to_center.y - to_center.x * side.y;
  };
  if (std::any_of(poly_cell.faces.begin(),
                  poly_cell.faces.end(),
                  [&](const auto& face)
                  { return side_measure(face, vc_) <= center_check_tolerance * poly_cell.volume; }))
  {
    DenseMatrix<double> measures(num_of_subtris_, num_nodes_);
    for (size_t side = 0; side < num_of_subtris_; ++side)
      for (size_t i = 0; i < num_nodes_; ++i)
        measures(side, i) = side_measure(poly_cell.faces[side], node_locations_[i]);
    center_weights_ = SideCenterWeights(measures);
    OpenSnInvalidArgumentIf(center_weights_.empty(),
                            "PieceWiseLinearPolygonMapping: cell " +
                              std::to_string(poly_cell.global_id) + " at " +
                              poly_cell.centroid.PrintStr() +
                              " is not star-shaped about any interior point, or is too close "
                              "to such a shape, so it has no usable piecewise linear basis. "
                              "Split it into smaller cells.");
    for (size_t i = 0; i < num_nodes_; ++i)
      center_offset += center_weights_[i] * (node_locations_[i] - origin);
    center_moved = true;
    vc_ = origin + center_offset;
  }

  // Calculate legs and determinants
  for (std::size_t side = 0; side < num_of_subtris_; ++side)
  {
    const CellFace& face = poly_cell.faces[side];

    const auto& v0 = grid_->GlobalVertex(face.vertex_ids[0]);
    const auto& v1 = grid_->GlobalVertex(face.vertex_ids[1]);

    Vector3 sidev01 = v1 - v0;
    Vector3 sidev02 = center_moved ? center_offset - (v0 - origin) : vc_ - v0;

    double sidedetJ = ((sidev01.x) * (sidev02.y) - (sidev02.x) * (sidev01.y));

    FEside_data2d triangle_data;
    triangle_data.detJ = sidedetJ;
    triangle_data.detJ_surf = sidev01.Norm();

    triangle_data.v_index[0] = face.vertex_ids[0];
    triangle_data.v_index[1] = face.vertex_ids[1];

    triangle_data.v0 = v0;

    // Set Jacobian
    triangle_data.J.SetIJ(0, 0, sidev01.x);
    triangle_data.J.SetIJ(1, 0, sidev01.y);
    triangle_data.J.SetIJ(0, 1, sidev02.x);
    triangle_data.J.SetIJ(1, 1, sidev02.y);
    triangle_data.J.SetIJ(2, 2, 0.0);

    // Set Jacobian inverse
    triangle_data.Jinv.SetIJ(0, 0, sidev02.y / sidedetJ);
    triangle_data.Jinv.SetIJ(1, 0, -sidev01.y / sidedetJ);
    triangle_data.Jinv.SetIJ(0, 1, -sidev02.x / sidedetJ);
    triangle_data.Jinv.SetIJ(1, 1, sidev01.x / sidedetJ);
    triangle_data.Jinv.SetIJ(2, 2, 0.0);

    // Set Jacobian-Transpose inverse
    triangle_data.JTinv.SetIJ(0, 0, sidev02.y / sidedetJ);
    triangle_data.JTinv.SetIJ(1, 0, -sidev02.x / sidedetJ);
    triangle_data.JTinv.SetIJ(0, 1, -sidev01.y / sidedetJ);
    triangle_data.JTinv.SetIJ(1, 1, sidev01.x / sidedetJ);
    triangle_data.JTinv.SetIJ(2, 2, 0.0);

    // Set face normal
    triangle_data.normal = face.normal;

    sides_.push_back(triangle_data);
  }

  // Compute node to side mapping
  for (std::size_t v = 0; v < poly_cell.vertex_ids.size(); ++v)
  {
    const uint64_t vindex = poly_cell.vertex_ids[v];
    std::vector<int> side_mapping(num_of_subtris_);
    for (std::size_t side = 0; side < num_of_subtris_; ++side)
    {
      side_mapping[side] = -1;

      const CellFace& face = poly_cell.faces[side];
      if (face.vertex_ids[0] == vindex)
      {
        side_mapping[side] = 0;
      }
      if (face.vertex_ids[1] == vindex)
      {
        side_mapping[side] = 1;
      }
    }
    node_to_side_map_.push_back(side_mapping);
  }
}

double
PieceWiseLinearPolygonMapping::TriShape(uint32_t index, const Vector3& qpoint, bool on_surface)
{
  double xi = 0.0;
  double eta = 0.0;
  if (not on_surface)
  {
    xi = qpoint.x;
    eta = qpoint.y;
  }
  else
  {
    xi = qpoint.x;
    eta = 0.0;
  }

  double value = 0.0;
  if (index == 0)
    value = 1.0 - xi - eta;
  else if (index == 1)
    value = xi;
  else if (index == 2)
    value = eta;

  return value;
}

double
PieceWiseLinearPolygonMapping::SideShape(size_t side,
                                         size_t i,
                                         const Vector3& qpoint,
                                         bool on_surface) const
{
  int index = node_to_side_map_[i][side];
  double value = 0.0;
  if (index == 0 or index == 1)
    value = TriShape(index, qpoint, on_surface);

  value += center_weights_[i] * TriShape(2, qpoint, on_surface);

  return value;
}

double
PieceWiseLinearPolygonMapping::SideGradShape_x(size_t side, size_t i) const
{
  int index = node_to_side_map_[i][side];
  double value = 0;
  if (index == 0)
  {

    value = sides_[side].JTinv.GetIJ(0, 0) * -1.0 + sides_[side].JTinv.GetIJ(0, 1) * -1.0;
  }
  if (index == 1)
  {

    value = sides_[side].JTinv.GetIJ(0, 0) * 1.0 + sides_[side].JTinv.GetIJ(0, 1) * 0.0;
  }

  value += center_weights_[i] *
           (sides_[side].JTinv.GetIJ(0, 0) * 0.0 + sides_[side].JTinv.GetIJ(0, 1) * 1.0);

  return value;
}

double
PieceWiseLinearPolygonMapping::SideGradShape_y(size_t side, size_t i) const
{
  int index = node_to_side_map_[i][side];
  double value = 0;
  if (index == 0)
  {

    value = sides_[side].JTinv.GetIJ(1, 0) * -1.0 + sides_[side].JTinv.GetIJ(1, 1) * -1.0;
  }
  if (index == 1)
  {

    value = sides_[side].JTinv.GetIJ(1, 0) * 1.0 + sides_[side].JTinv.GetIJ(1, 1) * 0.0;
  }

  value += center_weights_[i] *
           (sides_[side].JTinv.GetIJ(1, 0) * 0.0 + sides_[side].JTinv.GetIJ(1, 1) * 1.0);

  return value;
}

double
PieceWiseLinearPolygonMapping::ShapeValue(size_t i, const Vector3& xyz) const
{
  for (std::size_t s = 0; s < num_of_subtris_; ++s)
  {
    const auto& p0 = grid_->GlobalVertex(sides_[s].v_index[0]);
    Vector3 xyz_ref = xyz - p0;

    Vector3 xi_eta_zeta = sides_[s].Jinv * xyz_ref;

    double xi = xi_eta_zeta.x;
    double eta = xi_eta_zeta.y;

    // Determine if inside tet
    if ((xi >= -1.0e-12) and (eta >= -1.0e-12) and ((xi + eta) <= (1.0 + 1.0e-12)))
    {
      int index = node_to_side_map_[i][s];
      double value = 0.0;

      if (index == 0)
      {
        value = 1.0 - xi - eta;
      }
      if (index == 1)
      {
        value = xi;
      }

      value += center_weights_[i] * eta;

      return value;
    }
  }

  return 0.0;
}

void
PieceWiseLinearPolygonMapping::ShapeValues(const Vector3& xyz, Vector<double>& shape_values) const
{
  shape_values.Resize(num_nodes_);
  for (std::size_t s = 0; s < num_of_subtris_; ++s)
  {
    const auto& p0 = grid_->GlobalVertex(sides_[s].v_index[0]);
    Vector3 xi_eta_zeta = sides_[s].Jinv * (xyz - p0);

    double xi = xi_eta_zeta.x;
    double eta = xi_eta_zeta.y;

    // Determine if inside tet
    if ((xi >= -1.0e-12) and (eta >= -1.0e-12) and ((xi + eta) <= (1.0 + 1.0e-12)))
    {
      for (size_t i = 0; i < num_nodes_; ++i)
      {
        int index = node_to_side_map_[i][s];
        double value = 0.0;

        if (index == 0)
        {
          value = 1.0 - xi - eta;
        }
        if (index == 1)
        {
          value = xi;
        }

        value += center_weights_[i] * eta;

        shape_values(i) = value;
      }
      return;
    } // if in triangle
  } // for side
  shape_values.Set(0.0);
}

Vector3
PieceWiseLinearPolygonMapping::GradShapeValue(size_t i, const Vector3& xyz) const
{
  Vector3 grad_r;
  Vector3 grad;

  for (std::size_t e = 0; e < num_of_subtris_; ++e)
  {
    const auto& p0 = grid_->GlobalVertex(sides_[e].v_index[0]);
    Vector3 xyz_ref = xyz - p0;

    Vector3 xi_eta_zeta = sides_[e].Jinv * xyz_ref;

    double xi = xi_eta_zeta.x;
    double eta = xi_eta_zeta.y;

    if ((xi >= -1.0e-12) and (eta >= -1.0e-12) and ((xi + eta) <= (1.0 + 1.0e-12)))
    {
      int index = node_to_side_map_[i][e];

      if (index == 0)
      {
        grad_r.x += -1.0;
        grad_r.y += -1.0;
      }
      if (index == 1)
      {
        grad_r.x += 1.0;
        grad_r.y += 0.0;
      }

      grad_r.y += center_weights_[i] * 1.0;

      grad = sides_[e].JTinv * grad_r;

      return grad;
    }
  }

  return grad;
}

void
PieceWiseLinearPolygonMapping::GradShapeValues(const Vector3& xyz,
                                               std::vector<Vector3>& gradshape_values) const
{
  gradshape_values.clear();
  for (size_t i = 0; i < num_nodes_; ++i)
    gradshape_values.emplace_back(GradShapeValue(i, xyz));
}

VolumetricFiniteElementData
PieceWiseLinearPolygonMapping::MakeVolumetricFiniteElementData() const
{
  // Determine number of internal qpoints
  size_t num_tris = sides_.size();
  size_t num_vol_qpoints = volume_quadrature_.qpoints.size();
  size_t ttl_num_vol_qpoints = num_tris * num_vol_qpoints;

  // Declare necessary vars
  std::vector<unsigned int> V_quadrature_point_indices;
  std::vector<Vector3> V_qpoints_xyz;
  std::vector<std::vector<double>> V_shape_value;
  std::vector<std::vector<Vector3>> V_shape_grad;
  std::vector<double> V_JxW;
  size_t V_num_nodes = 0;

  // Init volumetric quadrature
  V_quadrature_point_indices.reserve(ttl_num_vol_qpoints);
  for (unsigned int qp = 0; qp < ttl_num_vol_qpoints; ++qp)
    V_quadrature_point_indices.push_back(qp);

  V_shape_value.reserve(num_nodes_);
  V_shape_grad.reserve(num_nodes_);
  for (size_t i = 0; i < num_nodes_; ++i)
  {
    std::vector<double> node_shape_value;
    std::vector<Vector3> node_shape_grad;

    node_shape_value.reserve(ttl_num_vol_qpoints);
    node_shape_grad.reserve(ttl_num_vol_qpoints);

    for (size_t s = 0; s < sides_.size(); ++s)
    {
      for (const auto& qpoint : volume_quadrature_.qpoints)
      {
        node_shape_value.push_back(SideShape(s, i, qpoint));
        node_shape_grad.emplace_back(SideGradShape_x(s, i), SideGradShape_y(s, i), 0.0);
      } // for qp
    } // for side

    V_shape_value.push_back(node_shape_value);
    V_shape_grad.push_back(node_shape_grad);
  } // for i

  V_JxW.reserve(ttl_num_vol_qpoints);
  V_qpoints_xyz.reserve(ttl_num_vol_qpoints);
  for (const auto& side : sides_)
  {
    for (size_t qp = 0; qp < num_vol_qpoints; ++qp)
    {
      const auto w = volume_quadrature_.weights[qp];
      V_JxW.push_back(side.detJ * w);

      const auto& qp_xyz_tilde = volume_quadrature_.qpoints[qp];
      V_qpoints_xyz.push_back(side.v0 + side.J * qp_xyz_tilde);
    } // for qp
  } // for side

  V_num_nodes = num_nodes_;

  return {V_quadrature_point_indices,
          V_qpoints_xyz,
          V_shape_value,
          V_shape_grad,
          V_JxW,
          face_node_mappings_,
          V_num_nodes};
}

SurfaceFiniteElementData
PieceWiseLinearPolygonMapping::MakeSurfaceFiniteElementData(size_t face_index) const
{
  const bool ON_SURFACE = true;

  // Init surface quadrature
  size_t num_srf_qpoints = surface_quadrature_.qpoints.size();

  size_t s = face_index;
  // Declare necessary vars
  std::vector<unsigned int> F_quadrature_point_indices;
  std::vector<Vector3> F_qpoints_xyz;
  std::vector<std::vector<double>> F_shape_value;
  std::vector<std::vector<Vector3>> F_shape_grad;
  std::vector<double> F_JxW;
  std::vector<Vector3> F_normals;
  size_t F_num_nodes = 0;

  size_t ttl_num_face_qpoints = num_srf_qpoints;

  F_quadrature_point_indices.reserve(ttl_num_face_qpoints);
  for (unsigned int qp = 0; qp < ttl_num_face_qpoints; ++qp)
    F_quadrature_point_indices.push_back(qp);

  F_normals.reserve(ttl_num_face_qpoints);
  for (size_t qp = 0; qp < ttl_num_face_qpoints; ++qp)
    F_normals.push_back(sides_[s].normal);

  F_shape_value.reserve(num_nodes_);
  F_shape_grad.reserve(num_nodes_);
  for (size_t i = 0; i < num_nodes_; ++i)
  {
    std::vector<double> node_shape_value;
    std::vector<Vector3> node_shape_grad;

    node_shape_value.reserve(ttl_num_face_qpoints);
    node_shape_grad.reserve(ttl_num_face_qpoints);

    for (const auto& qpoint : surface_quadrature_.qpoints)
    {
      node_shape_value.push_back(SideShape(s, i, qpoint, ON_SURFACE));
      node_shape_grad.emplace_back(SideGradShape_x(s, i), SideGradShape_y(s, i), 0.0);
    } // for qp
    F_shape_value.push_back(node_shape_value);
    F_shape_grad.push_back(node_shape_grad);
  } // for i

  F_JxW.reserve(ttl_num_face_qpoints);
  F_qpoints_xyz.reserve(ttl_num_face_qpoints);
  for (size_t qp = 0; qp < num_srf_qpoints; ++qp)
  {
    const auto w = surface_quadrature_.weights[qp];
    F_JxW.push_back(sides_[s].detJ_surf * w);

    const auto& qp_xyz_tilde = surface_quadrature_.qpoints[qp];
    F_qpoints_xyz.push_back(sides_[s].v0 + sides_[s].J * qp_xyz_tilde);
  }

  F_num_nodes = 2;

  return {F_quadrature_point_indices,
          F_qpoints_xyz,
          F_shape_value,
          F_shape_grad,
          F_JxW,
          F_normals,
          face_node_mappings_,
          F_num_nodes};
}

} // namespace opensn
