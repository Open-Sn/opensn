// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "framework/gpu/device_binding.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/runtime.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/carrier/mesh_carrier.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/device/view/mesh_view.h"
#include "caribou/main.hpp"
#include <gtest/gtest.h>
#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <set>
#include <vector>

namespace opensn::test
{
namespace
{

/// Host access to serialized mesh data for the layout test.
class HostMeshCarrier : public MeshCarrier
{
public:
  using MeshCarrier::MeshCarrier;

  const char* GetHostData() const { return host_memory_.data(); }
  std::size_t GetHostSize() const { return host_memory_.size(); }
};

/// The mesh holds hexahedra, tetrahedra, pyramids and prisms (see gmsh_hybrid.py).
std::shared_ptr<DiscreteOrdinatesProblem>
MakeHybridProblem()
{
  auto grid = BuildMeshFromFile(std::filesystem::path(OPENSN_TEST_ROOT) / "assets" / "mesh" /
                                "gmsh_hybrid_v22.msh");
  grid->SetUniformBlockID(0);
  // Scattering order 1 gives 4 moments, so the flux-moment offset of a cell is not its first node.
  const std::shared_ptr<AngularQuadrature> quadrature =
    std::make_shared<GLCProductQuadrature3DXYZ>(2, 4, 1);

  ParameterBlock groupset("0");
  groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{0, 0}));
  groupset.AddParameter("angular_quadrature", quadrature);
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  groupsets.AddParameter(groupset);

  ParameterBlock xs("0");
  xs.AddParameter("block_ids", std::vector<int>{0});
  xs.AddParameter("xs",
                  std::make_shared<MultiGroupXS>(MultiGroupXS::CreateSimpleOneGroup(1.0, 0.5)));
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  xs_map.AddParameter(xs);

  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", 1);
  params.AddParameter("use_gpus", true);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  return DiscreteOrdinatesProblem::Create(params);
}

} // namespace

// Decode the device mesh data on the host with the device views and compare each field with the
// mesh, the discretization and the problem. Then make sure that the cells and faces fill the
// buffer without gaps and that the device copy holds the same bytes.
TEST(MeshCarrierLayout, HostDecodeMatchesMixedMesh)
{
  bool have_gpu = not GetVisibleGPUIDs().empty();
  mpi_comm.all_reduce(have_gpu, mpi::op::logical_and<bool>());
  if (not have_gpu)
    GTEST_SKIP() << "This test requires a GPU on each rank.";

  const auto problem = MakeHybridProblem();
  const Mesh& grid = *problem->GetGrid();
  const auto& discretization = problem->GetSpatialDiscretization();

  std::set<std::size_t> node_counts;
  for (const auto& cell : grid.GetLocalCells())
    node_counts.insert(discretization.GetCellMapping(*cell).GetNumNodes());

  // Each cell type of the mesh must be on at least one rank.
  for (const std::size_t n : {4, 5, 6, 8})
  {
    bool found = node_counts.contains(n);
    mpi_comm.all_reduce(found, mpi::op::logical_or<bool>());
    EXPECT_TRUE(found) << "no cell with " << n << " nodes";
  }

  auto& total_xs = *problem->GetTotalXSCarrier();
  auto& outflow = *problem->GetOutflowCarrier();
  HostMeshCarrier carrier(*problem, total_xs, outflow);
  const char* data = carrier.GetHostData();
  const auto size = carrier.GetHostSize();

  std::vector<char> device_bytes(size);
  crb::copy(device_bytes, carrier.GetDevicePtr());
  EXPECT_TRUE(std::equal(device_bytes.begin(), device_bytes.end(), data));

  const auto& unit_matrices = problem->GetUnitCellMatrices();
  const auto& transport_views = problem->GetCellTransportViews();
  const auto num_moments = problem->GetNumMoments();
  ASSERT_EQ(num_moments, 4U);
  const bool tally_outflow = problem->TalliesOutflowOnDevice();

  MeshView mesh(data);
  ASSERT_EQ(mesh.num_cells, grid.GetLocalCellCount());
  // The cell data starts after the cell count and the cell offsets. Each cell and each face
  // starts where the one before it ends.
  const char* next = data + (1 + mesh.num_cells) * sizeof(std::uint64_t);
  std::uint64_t saved_psi_index = 0;
  for (const auto& cell : grid.GetLocalCells())
  {
    const auto c = static_cast<std::uint32_t>(cell->local_id);
    const auto& mapping = discretization.GetCellMapping(*cell);
    const auto num_nodes = mapping.GetNumNodes();

    const auto cell_offset = mesh.offset_cell_data[c];
    EXPECT_EQ(mesh.cell_data + cell_offset, next) << "cell " << c;
    CellView view;
    mesh.GetCellView(view, c);
    ASSERT_EQ(view.num_nodes, num_nodes) << "cell " << c;
    ASSERT_EQ(view.num_faces, cell->faces.size()) << "cell " << c;
    EXPECT_EQ(view.total_xs, total_xs.GetXSGPUData(static_cast<int>(cell->block_id)));
    EXPECT_EQ(view.phi_node_moment_offset, transport_views[c].GetFirstNode() * num_moments);
    EXPECT_EQ(view.save_psi_index, saved_psi_index);
    EXPECT_EQ(carrier.saved_psi_offset.at(c), saved_psi_index);
    saved_psi_index += num_nodes;

    const auto& G = unit_matrices[c].intV_shapeI_gradshapeJ;
    const auto& M = unit_matrices[c].intV_shapeI_shapeJ;
    for (std::size_t i = 0; i < num_nodes; ++i)
      for (std::size_t j = 0; j < num_nodes; ++j)
      {
        const double* gm = view.GM_data + 4 * (i * num_nodes + j);
        EXPECT_EQ(gm[0], G(i, j).x);
        EXPECT_EQ(gm[1], G(i, j).y);
        EXPECT_EQ(gm[2], G(i, j).z);
        EXPECT_EQ(gm[3], M(i, j));
      }
    EXPECT_EQ(static_cast<const void*>(view.face_headers),
              static_cast<const void*>(view.GM_data + 4 * num_nodes * num_nodes));
    next = view.face_data;

    const auto& face_nodes = mapping.GetFaceNodeMappings();
    for (std::uint32_t f = 0; f < view.num_faces; ++f)
    {
      const auto& mesh_face = cell->faces[f];
      FaceView face;
      view.GetFaceView(face, f);
      EXPECT_EQ(static_cast<const void*>(face.M_surf_data), static_cast<const void*>(next))
        << "cell " << c << " face " << f;
      const auto num_face_nodes = face_nodes[f].size();
      ASSERT_EQ(face.num_face_nodes, num_face_nodes) << "cell " << c << " face " << f;

      double* expected_outflow = nullptr;
      if (tally_outflow and outflow.GetDevicePtr() != nullptr and outflow.HasOffset(c, f))
        expected_outflow = outflow.GetDevicePtr() + outflow.GetOffset(c, f);
      EXPECT_EQ(face.outflow, expected_outflow);
      EXPECT_EQ(face.normal[0], mesh_face.normal.x);
      EXPECT_EQ(face.normal[1], mesh_face.normal.y);
      EXPECT_EQ(face.normal[2], mesh_face.normal.z);

      const auto& M_surf = unit_matrices[c].intS_shapeI_shapeJ[f];
      const auto& IntS_shapeI = unit_matrices[c].intS_shapeI[f];
      for (std::size_t fi = 0; fi < num_face_nodes; ++fi)
      {
        const auto i = face_nodes[f][fi];
        EXPECT_EQ(face.cell_mapping_data[fi], static_cast<std::uint32_t>(i));
        EXPECT_EQ(face.IntS_shapeI_data[fi], IntS_shapeI(i));
        for (std::size_t fj = 0; fj < num_face_nodes; ++fj)
          EXPECT_EQ(face.M_surf_data[fi * num_face_nodes + fj], M_surf(i, face_nodes[f][fj]));
      }
      // The writer pads the face-to-cell node map to an even count of 32-bit entries.
      const auto padded = (num_face_nodes + 1) & ~std::size_t{1};
      // NOLINTNEXTLINE(cppcoreguidelines-pro-type-reinterpret-cast)
      next = reinterpret_cast<const char*>(face.cell_mapping_data + padded);
    }
  }
  EXPECT_EQ(carrier.num_nodes_total, saved_psi_index);
  EXPECT_EQ(next, data + size);
}

} // namespace opensn::test
