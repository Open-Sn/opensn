// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/math/spatial_weight_function.h"
#include "framework/math/spatial_discretization/finite_element/finite_element_data.h"

namespace opensn
{

namespace
{

/// Integral of each shape function over the cell, weighted by the coordinate-system weight.
Vector<double>
IntegrateShapeFunctions(const SpatialWeightFunction& swf,
                        const VolumetricFiniteElementData& fe_vol_data)
{
  const size_t num_nodes = fe_vol_data.GetNumNodes();
  Vector<double> IntV_shapeI(num_nodes, 0.);
  for (unsigned int i = 0; i < num_nodes; ++i)
    for (const auto& qp : fe_vol_data.GetQuadraturePointIndices())
      IntV_shapeI(i) +=
        swf(fe_vol_data.QPointXYZ(qp)) * fe_vol_data.ShapeValue(i, qp) * fe_vol_data.JxW(qp);
  return IntV_shapeI;
}

} // namespace

std::vector<int>
MapCellNodesToFaceNodes(const CellMapping& cell_mapping, const size_t face)
{
  std::vector<int> face_node_of(cell_mapping.GetNumNodes(), -1);
  for (size_t fi = 0; fi < cell_mapping.GetNumFaceNodes(face); ++fi)
    face_node_of[cell_mapping.MapFaceNode(face, fi)] = static_cast<int>(fi);
  return face_node_of;
}

UnitCellMatrices
ComputeUnitCellIntegrals(const SpatialDiscretization& sdm,
                         const Cell& cell,
                         const CoordinateSystemType coord_sys)
{
  const auto swf = SpatialWeightFunction::FromCoordinateType(coord_sys);
  const auto& cell_mapping = sdm.GetCellMapping(cell);
  const size_t cell_num_faces = cell.faces.size();
  const size_t cell_num_nodes = cell_mapping.GetNumNodes();
  const auto fe_vol_data = cell_mapping.MakeVolumetricFiniteElementData();

  UnitCellMatrices matrices;
  auto& IntV_shapeI_gradshapeJ = matrices.intV_shapeI_gradshapeJ;
  auto& IntV_shapeI_shapeJ = matrices.intV_shapeI_shapeJ;
  IntV_shapeI_gradshapeJ = DenseMatrix<Vector3>(cell_num_nodes, cell_num_nodes);
  IntV_shapeI_shapeJ = DenseMatrix<double>(cell_num_nodes, cell_num_nodes, 0.0);

  // Volume integrals
  for (unsigned int i = 0; i < cell_num_nodes; ++i)
    for (unsigned int j = 0; j < cell_num_nodes; ++j)
      for (const auto& qp : fe_vol_data.GetQuadraturePointIndices())
      {
        IntV_shapeI_gradshapeJ(i, j) += (*swf)(fe_vol_data.QPointXYZ(qp)) *
                                        fe_vol_data.ShapeValue(i, qp) *
                                        fe_vol_data.ShapeGrad(j, qp) * fe_vol_data.JxW(qp);

        IntV_shapeI_shapeJ(i, j) += (*swf)(fe_vol_data.QPointXYZ(qp)) *
                                    fe_vol_data.ShapeValue(i, qp) * fe_vol_data.ShapeValue(j, qp) *
                                    fe_vol_data.JxW(qp);
      }
  matrices.intV_shapeI = IntegrateShapeFunctions(*swf, fe_vol_data);

  // Surface integrals, over the face nodes only: the other shape functions vanish on the face.
  matrices.intS_shapeFI_shapeFJ.resize(cell_num_faces);
  matrices.intS_shapeFI.resize(cell_num_faces);
  for (size_t f = 0; f < cell_num_faces; ++f)
  {
    const auto fe_srf_data = cell_mapping.MakeSurfaceFiniteElementData(f);
    const size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
    auto& IntS_shapeFI_shapeFJ = matrices.intS_shapeFI_shapeFJ[f];
    auto& IntS_shapeFI = matrices.intS_shapeFI[f];
    IntS_shapeFI_shapeFJ = DenseMatrix<double>(num_face_nodes, num_face_nodes, 0.0);
    IntS_shapeFI = Vector<double>(num_face_nodes, 0.);

    for (size_t fi = 0; fi < num_face_nodes; ++fi)
    {
      const int i = cell_mapping.MapFaceNode(f, fi);
      for (size_t fj = 0; fj < num_face_nodes; ++fj)
      {
        const int j = cell_mapping.MapFaceNode(f, fj);
        for (const auto& qp : fe_srf_data.GetQuadraturePointIndices())
          IntS_shapeFI_shapeFJ(fi, fj) += (*swf)(fe_srf_data.QPointXYZ(qp)) *
                                          fe_srf_data.ShapeValue(i, qp) *
                                          fe_srf_data.ShapeValue(j, qp) * fe_srf_data.JxW(qp);
      }

      for (const auto& qp : fe_srf_data.GetQuadraturePointIndices())
        IntS_shapeFI(fi) +=
          (*swf)(fe_srf_data.QPointXYZ(qp)) * fe_srf_data.ShapeValue(i, qp) * fe_srf_data.JxW(qp);
    }
  }

  return matrices;
}

UnitCellDiffusionMatrices
ComputeUnitCellDiffusionIntegrals(const SpatialDiscretization& sdm,
                                  const Cell& cell,
                                  const CoordinateSystemType coord_sys)
{
  const auto swf = SpatialWeightFunction::FromCoordinateType(coord_sys);
  const auto& cell_mapping = sdm.GetCellMapping(cell);
  const size_t cell_num_faces = cell.faces.size();
  const size_t cell_num_nodes = cell_mapping.GetNumNodes();
  const auto fe_vol_data = cell_mapping.MakeVolumetricFiniteElementData();

  UnitCellDiffusionMatrices matrices;
  auto& IntV_gradshapeI_gradshapeJ = matrices.intV_gradshapeI_gradshapeJ;
  IntV_gradshapeI_gradshapeJ = DenseMatrix<double>(cell_num_nodes, cell_num_nodes, 0.0);

  for (unsigned int i = 0; i < cell_num_nodes; ++i)
    for (unsigned int j = 0; j < cell_num_nodes; ++j)
      for (const auto& qp : fe_vol_data.GetQuadraturePointIndices())
        IntV_gradshapeI_gradshapeJ(i, j) +=
          (*swf)(fe_vol_data.QPointXYZ(qp)) *
          fe_vol_data.ShapeGrad(i, qp).Dot(fe_vol_data.ShapeGrad(j, qp)) * fe_vol_data.JxW(qp);

  // The shape functions of the face nodes times the gradients of all cell nodes.
  matrices.intS_shapeFI_gradshapeJ.resize(cell_num_faces);
  for (size_t f = 0; f < cell_num_faces; ++f)
  {
    const auto fe_srf_data = cell_mapping.MakeSurfaceFiniteElementData(f);
    const size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);
    auto& IntS_shapeFI_gradshapeJ = matrices.intS_shapeFI_gradshapeJ[f];
    IntS_shapeFI_gradshapeJ = DenseMatrix<Vector3>(num_face_nodes, cell_num_nodes);

    for (size_t fi = 0; fi < num_face_nodes; ++fi)
    {
      const int i = cell_mapping.MapFaceNode(f, fi);
      for (unsigned int j = 0; j < cell_num_nodes; ++j)
        for (const auto& qp : fe_srf_data.GetQuadraturePointIndices())
          IntS_shapeFI_gradshapeJ(fi, j) += (*swf)(fe_srf_data.QPointXYZ(qp)) *
                                            fe_srf_data.ShapeValue(i, qp) *
                                            fe_srf_data.ShapeGrad(j, qp) * fe_srf_data.JxW(qp);
    }
  }

  return matrices;
}

} // namespace opensn
