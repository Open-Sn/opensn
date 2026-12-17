// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/field_functions/field_function_grid_based.h"
#include "framework/field_functions/interpolation/ffinter_line.h"
#include "framework/field_functions/interpolation/ffinter_point.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_discontinuous.h"
#include "framework/runtime.h"
#include "test/unit/common/mesh_builders.h"
#include "gtest/gtest.h"
#include <array>
#include <stdexcept>
#include <vector>

using namespace opensn;

TEST(FieldFunctionInterpolationPoint, NearSharedFace)
{
  if (mpi_comm.size() > 2)
    return;
  for (unsigned int dim : {1U, 2U, 3U})
    for (const auto& [origin, step] : {std::pair{0., 2.e-7}, std::pair{1048576., 0x1p-28}})
    {
      SCOPED_TRACE(dim);
      SCOPED_TRACE(origin);
      std::vector<std::vector<double>> axes(dim, {0., 1.});
      axes.front() = {origin, origin + 1., origin + 2.};
      auto grid = BuildOrthogonalMesh(axes);
      std::shared_ptr<SpatialDiscretization> sdm = PieceWiseLinearDiscontinuous::New(grid);
      auto ff = std::make_shared<FieldFunctionGridBased>("jump", sdm, Unknown(UnknownType::SCALAR));
      const auto& unknowns = ff->GetUnknownManager();
      std::vector<double> values(sdm->GetNumLocalDOFs(unknowns));
      for (const auto& cell : grid->GetLocalCells())
        for (size_t i = 0; i < cell->vertex_ids.size(); ++i)
          values[sdm->MapDOFLocal(*cell, i, unknowns, 0, 0)] = cell->global_id == 0 ? 2. : 7.;
      ff->UpdateFieldVector(values);

      const auto position = [dim, origin](double x)
      {
        return dim == 1 ? Vector3(0., 0., origin + x)
                        : Vector3(origin + x, 0.375, dim == 2 ? 0. : 0.25);
      };
      // Point and line choose the lowest cell id on a shared face.
      // GetPointValue(s) on the grid-based field instead average the two traces.
      const std::vector<Vector3> xyz = {
        position(0.), position(1. - step), position(1.), position(1. + step), position(2.)};
      const std::array<double, 5> trace{2., 2., 2., 7., 7.};
      const std::array<double, 5> mean{2., 2., 4.5, 7., 7.};
      const auto batch = FieldFunctionGridBased::GetPointValues({ff}, xyz);
      FieldFunctionInterpolationPoint point;
      point.SetFieldFunction(ff);
      FieldFunctionInterpolationLine line;
      line.SetFieldFunction(ff);
      line.SetNumberOfPoints(2);
      line.SetFinalPoint(position(1.75));
      for (size_t i = 0; i < xyz.size(); ++i)
      {
        SCOPED_TRACE(i);
        point.SetPointOfInterest(xyz[i]);
        point.Execute();
        EXPECT_NEAR(point.GetPointValue(), trace[i], 1.e-11);
        EXPECT_NEAR(ff->GetPointValue(xyz[i])[0], mean[i], 1.e-11);
        EXPECT_NEAR(batch[0][i][0], mean[i], 1.e-11);
        line.SetInitialPoint(xyz[i]);
        line.Execute();
        EXPECT_NEAR(line.GetOpValue(), trace[i] + 7., 1.e-11);
      }
      for (const auto& p : {position(-step), position(2. + step)})
      {
        point.SetPointOfInterest(p);
        EXPECT_THROW(point.Execute(), std::logic_error);
        line.SetInitialPoint(p);
        EXPECT_THROW(line.Execute(), std::logic_error);
      }
    }
}
