// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/math/spatial_weight_function.h"
#include "framework/math/spatial_discretization/finite_element/finite_element_data.h"

namespace opensn
{

UnitCellMatrices
ComputeUnitCellIntegrals(const SpatialDiscretization& sdm,
                         const Cell& cell,
                         const CoordinateSystemType coord_sys)
{
  auto swf = SpatialWeightFunction::FromCoordinateType(coord_sys);
  const auto& cell_mapping = sdm.GetCellMapping(cell);
  const size_t cell_num_faces = cell.faces.size();
  const size_t cell_num_nodes = cell_mapping.GetNumNodes();
  const auto fe_vol_data = cell_mapping.MakeVolumetricFiniteElementData();

  DenseMatrix<double> IntV_gradshapeI_gradshapeJ(cell_num_nodes, cell_num_nodes, 0.0);
  DenseMatrix<Vector3> IntV_shapeI_gradshapeJ(cell_num_nodes, cell_num_nodes);
  DenseMatrix<double> IntV_shapeI_shapeJ(cell_num_nodes, cell_num_nodes, 0.0);
  Vector<double> IntV_shapeI(cell_num_nodes, 0.);
  std::vector<DenseMatrix<double>> IntS_shapeI_shapeJ(cell_num_faces);
  std::vector<DenseMatrix<Vector3>> IntS_shapeI_gradshapeJ(cell_num_faces);
  std::vector<Vector<double>> IntS_shapeI(cell_num_faces);

  const auto& volume_values = fe_vol_data.GetShapeValues();
  const auto& volume_gradients = fe_vol_data.GetShapeGradValues();
  for (const auto qp : fe_vol_data.GetQuadraturePointIndices())
  {
    const double weight = (*swf)(fe_vol_data.QPointXYZ(qp));
    const double jxw = fe_vol_data.JxW(qp);
    for (size_t i = 0; i < cell_num_nodes; ++i)
    {
      const double weighted_shape = weight * volume_values[i][qp];
      const auto& grad_i = volume_gradients[i][qp];
      IntV_shapeI(i) += weighted_shape * jxw;
      for (size_t j = 0; j < cell_num_nodes; ++j)
      {
        const auto& grad_j = volume_gradients[j][qp];
        IntV_gradshapeI_gradshapeJ(i, j) += weight * grad_i.Dot(grad_j) * jxw;
        IntV_shapeI_gradshapeJ(i, j) += weighted_shape * grad_j * jxw;
        IntV_shapeI_shapeJ(i, j) += weighted_shape * volume_values[j][qp] * jxw;
      }
    }
  }

  // Surface integrals
  for (size_t f = 0; f < cell_num_faces; ++f)
  {
    const auto fe_srf_data = cell_mapping.MakeSurfaceFiniteElementData(f);
    IntS_shapeI_shapeJ[f] = DenseMatrix<double>(cell_num_nodes, cell_num_nodes, 0.0);
    IntS_shapeI[f] = Vector<double>(cell_num_nodes, 0.);
    IntS_shapeI_gradshapeJ[f] = DenseMatrix<Vector3>(cell_num_nodes, cell_num_nodes);

    const auto& surface_values = fe_srf_data.GetShapeValues();
    const auto& surface_gradients = fe_srf_data.GetShapeGradValues();
    for (const auto qp : fe_srf_data.GetQuadraturePointIndices())
    {
      const double weight = (*swf)(fe_srf_data.QPointXYZ(qp));
      const double jxw = fe_srf_data.JxW(qp);
      for (size_t i = 0; i < cell_num_nodes; ++i)
      {
        const double weighted_shape = weight * surface_values[i][qp];
        IntS_shapeI[f](i) += weighted_shape * jxw;
        for (size_t j = 0; j < cell_num_nodes; ++j)
        {
          IntS_shapeI_shapeJ[f](i, j) += weighted_shape * surface_values[j][qp] * jxw;
          IntS_shapeI_gradshapeJ[f](i, j) += weighted_shape * surface_gradients[j][qp] * jxw;
        }
      }
    }
  }

  return UnitCellMatrices{std::move(IntV_gradshapeI_gradshapeJ),
                          std::move(IntV_shapeI_gradshapeJ),
                          std::move(IntV_shapeI_shapeJ),
                          std::move(IntV_shapeI),

                          std::move(IntS_shapeI_shapeJ),
                          std::move(IntS_shapeI_gradshapeJ),
                          std::move(IntS_shapeI)};
}

} // namespace opensn
