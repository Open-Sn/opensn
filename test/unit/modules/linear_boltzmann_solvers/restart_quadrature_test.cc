// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/runtime.h"
#include "framework/utils/collective_error.h"
#include "framework/utils/hdf_utils.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

class RotatedQuadrature : public GLCProductQuadrature3DXYZ
{
public:
  explicit RotatedQuadrature(double rotation) : GLCProductQuadrature3DXYZ(4, 8, 0)
  {
    auto azimuthal = GetAzimuthalAngles();
    for (auto& angle : azimuthal)
      angle += rotation;
    const auto polar = GetPolarAngles();
    const auto weights = GetWeights();
    AssembleCosines(azimuthal, polar, weights, false);
    BuildDiscreteToMomentOperator();
    BuildMomentToDiscreteOperator();
  }
};

class Checkpoint
{
public:
  Checkpoint()
  {
    auto stamp =
      static_cast<std::int64_t>(std::chrono::steady_clock::now().time_since_epoch().count());
    mpi_comm.broadcast(stamp, 0);
    stem = "restart_quadrature_" + std::to_string(stamp) + "_";
    rank_path = stem + std::to_string(mpi_comm.rank()) + ".restart.h5";
  }

  ~Checkpoint()
  {
    std::error_code error;
    std::filesystem::remove(rank_path, error);
  }

  std::string stem;
  std::filesystem::path rank_path;
};

std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(const std::shared_ptr<Mesh>& grid,
            const std::string& sweep,
            const std::string& stem,
            double rotation,
            const std::vector<int>& group_ends = {0},
            bool time_dependent = true)
{
  const std::shared_ptr<AngularQuadrature> quadrature =
    std::make_shared<RotatedQuadrature>(rotation);
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  int first_group = 0;
  for (const auto last_group : group_ends)
  {
    ParameterBlock groupset(std::to_string(groupsets.GetNumParameters()));
    groupset.AddParameter(
      ParameterBlock("groups_from_to", std::vector<int>{first_group, last_group}));
    groupset.AddParameter("angular_quadrature", quadrature);
    groupset.AddParameter("allow_cycles", sweep == "AAH");
    groupsets.AddParameter(groupset);
    first_group = last_group + 1;
  }

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  // A time-dependent problem needs group velocities.
  const std::string two_groups =
    time_dependent ? "simple_2g_downscatter_td.cxs" : "cmfd_material_a_2g.xs";
  auto xs =
    first_group == 1
      ? MultiGroupXS::CreateSimpleOneGroup(1.0, 0.0, 1.0)
      : MultiGroupXS::LoadFromOpenSn(std::string(OPENSN_TEST_ROOT) + "/assets/xs/" + two_groups);
  xs_entry.AddParameter("xs", std::make_shared<MultiGroupXS>(std::move(xs)));
  ParameterBlock xs_map("xs_map");
  xs_map.AddParameter(xs_entry);
  xs_map.ChangeToArray();

  ParameterBlock options("options");
  options.AddParameter("save_angular_flux", true);
  options.AddParameter("write_angular_flux_to_restart", true);
  options.AddParameter("write_restart_path", stem);
  ParameterBlock params;
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", first_group);
  params.AddParameter("time_dependent", time_dependent);
  params.AddParameter("sweep_type", sweep);
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

void
ExpectRejected(DiscreteOrdinatesProblem& problem,
               const std::filesystem::path& path,
               const std::string& diagnostic)
{
  try
  {
    problem.ReadRestartData({}, path);
    ADD_FAILURE() << "An incompatible checkpoint was accepted.";
  }
  catch (const std::invalid_argument& error)
  {
    EXPECT_NE(std::string(error.what()).find(diagnostic), std::string::npos) << error.what();
  }
}

void
CheckRestart(const std::string& sweep)
{
  auto mesh =
    sweep == "CBC"
      ? BuildBoxMesh(1.0, 2, 0.0)
      : BuildExtrudedMeshFromFile(
          std::string(OPENSN_TEST_ROOT) + "/assets/mesh/square2x2_partition_cyclic3.obj", 0.25, 1);
  mesh->SetUniformBlockID(0);

  const Checkpoint checkpoint;
  auto writer = MakeProblem(mesh, sweep, checkpoint.stem, 0.0);
  auto& writer_angles = *writer->GetGroupsets().front().angle_agg;
  const auto [local_count, global_count] = writer_angles.GetNumDelayedAngularDOFs();
  if (sweep == "AAH")
  {
    ASSERT_GT(global_count, 0U);
  }
  else
  {
    ASSERT_EQ(global_count, 0U);
  }

  std::vector<double> delayed(local_count);
  std::iota(delayed.begin(), delayed.end(), 1.0);
  writer_angles.SetOldDelayedAngularDOFsFromSTLVector(delayed);
  auto& writer_psi = writer->GetPsiNewLocal();
  auto new_psi = writer_psi.GetNodalVector(0);
  std::iota(new_psi.begin(), new_psi.end(), 3.0);
  writer_psi.SetNodalVector(0, new_psi);
  bool wrote = writer->WriteRestartData();
  mpi_comm.all_reduce(wrote, mpi::op::logical_and<bool>());
  ASSERT_TRUE(wrote);

  // A perturbation smaller than the round-off tolerance must preserve the exact stored flux.
  auto reader = MakeProblem(mesh, sweep, "", 1.0e-15);
  EXPECT_TRUE(reader->ReadRestartData({}, checkpoint.rank_path));
  auto& reader_angles = *reader->GetGroupsets().front().angle_agg;
  EXPECT_EQ(reader_angles.GetOldDelayedAngularDOFsAsSTLVector(), delayed);
  EXPECT_EQ(reader->GetPsiNewLocal().GetNodalVector(0), new_psi);

  auto rotated = MakeProblem(mesh, sweep, "", 1.0e-4);
  auto& rotated_angles = *rotated->GetGroupsets().front().angle_agg;
  EXPECT_EQ(rotated_angles.GetNumDelayedAngularDOFs().first, local_count);
  EXPECT_EQ(rotated_angles.GetDelayedAngularDOFLayoutFingerprint(),
            writer_angles.GetDelayedAngularDOFLayoutFingerprint());
  ExpectRejected(*rotated, checkpoint.rank_path, "restart angular quadrature");
  mpi_comm.barrier();

  // Remove metadata from just one shard. Every reader must reject the incomplete checkpoint.
  RunWithCollectiveErrors(
    [&]
    {
      if (mpi_comm.rank() == mpi_comm.size() - 1)
      {
        const H5FileHandle file(H5Fopen(checkpoint.rank_path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT));
        if (file.Id() < 0 or H5Ldelete(file.Id(), "psi_quadrature_gs0", H5P_DEFAULT) < 0)
          throw std::runtime_error("Cannot remove the quadrature dataset from the fixture.");
      }
    });
  ExpectRejected(*reader, checkpoint.rank_path, "Incomplete angular quadrature");

  mpi_comm.barrier();
  RunWithCollectiveErrors(
    [&]
    {
      const H5FileHandle file(H5Fopen(checkpoint.rank_path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT));
      if (file.Id() < 0)
        throw std::runtime_error("Cannot open the legacy fixture.");
      if (H5Adelete(file.Id(), "psi_num_groupsets") < 0 or
          H5Adelete(file.Id(), "psi_first_group_gs0") < 0 or
          H5Adelete(file.Id(), "psi_last_group_gs0") < 0 or
          (H5Has(file.Id(), "psi_quadrature_gs0") and
           H5Ldelete(file.Id(), "psi_quadrature_gs0", H5P_DEFAULT) < 0))
        throw std::runtime_error("Cannot write the legacy fixture metadata.");
    });
  auto legacy_reader = MakeProblem(mesh, sweep, "", 0.0);
  EXPECT_TRUE(legacy_reader->ReadRestartData({}, checkpoint.rank_path));
  auto& legacy_angles = *legacy_reader->GetGroupsets().front().angle_agg;
  EXPECT_EQ(legacy_angles.GetOldDelayedAngularDOFsAsSTLVector(), delayed);
  EXPECT_EQ(legacy_reader->GetPsiNewLocal().GetNodalVector(0), new_psi);
}

} // namespace

TEST(RestartQuadratureTest, RoundTripsAcrossSweepTypes)
{
  for (const auto* sweep : {"AAH", "CBC"})
  {
    SCOPED_TRACE(sweep);
    CheckRestart(sweep);
  }
}

TEST(RestartQuadratureTest, RejectedRestartPreservesLaggedAngularFlux)
{
  auto mesh = BuildExtrudedMeshFromFile(
    std::string(OPENSN_TEST_ROOT) + "/assets/mesh/square2x2_partition_cyclic3.obj", 0.25, 1);
  mesh->SetUniformBlockID(0);
  const Checkpoint checkpoint;
  auto problem = MakeProblem(mesh, "AAH", checkpoint.stem, 0.0, {0, 1}, false);
  auto& first_angles = *problem->GetGroupsets().front().angle_agg;
  const auto [local_count, global_count] = first_angles.GetNumDelayedAngularDOFs();
  ASSERT_GT(global_count, 0U);
  const std::vector<double> live_flux(local_count, 3.0);
  first_angles.SetOldDelayedAngularDOFsFromSTLVector(live_flux);
  const auto second_flux =
    problem->GetGroupsets().back().angle_agg->GetOldDelayedAngularDOFsAsSTLVector();
  bool wrote = problem->WriteRestartData();
  mpi_comm.all_reduce(wrote, mpi::op::logical_and<bool>());
  ASSERT_TRUE(wrote);

  auto rotated = MakeProblem(mesh, "AAH", "", 1.0e-4, {0, 1}, false);
  auto& angles = *rotated->GetGroupsets().front().angle_agg;
  const auto count = angles.GetNumDelayedAngularDOFs().first;
  angles.SetOldDelayedAngularDOFsFromSTLVector(std::vector<double>(count, 7.0));
  auto& psi = rotated->GetPsiNewLocal();
  psi.SetNodalVector(0, std::vector<double>(psi.Size(0), 7.0));
  EXPECT_TRUE(rotated->ReadRestartData({}, checkpoint.rank_path));
  EXPECT_EQ(angles.GetOldDelayedAngularDOFsAsSTLVector(), std::vector<double>(count));
  EXPECT_EQ(psi.GetNodalVector(0), std::vector<double>(psi.Size(0)));

  const auto mismatch = first_angles.GetDelayedAngularDOFLayoutFingerprint() ^ std::uint64_t{1};
  const auto edit_checkpoint = [&](bool make_unreadable)
  {
    RunWithCollectiveErrors(
      [&]
      {
        if (mpi_comm.rank() != 0)
          return;
        const H5FileHandle file(H5Fopen(checkpoint.rank_path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT));
        if (file.Id() < 0)
          throw std::runtime_error("Cannot open the lagged flux fixture.");
        const H5IdHandle layout(H5Aopen(file.Id(), "delayed_psi_layout_gs0", H5P_DEFAULT),
                                H5Aclose);
        if (layout.Id() < 0 or H5Awrite(layout.Id(), H5T_NATIVE_UINT64, &mismatch) < 0)
          throw std::runtime_error("Cannot change the first groupset layout fingerprint.");

        constexpr auto second_dataset = "delayed_psi_old_gs1";
        if (H5Has(file.Id(), second_dataset) and
            H5Ldelete(file.Id(), second_dataset, H5P_DEFAULT) < 0)
          throw std::runtime_error("Cannot remove the second groupset lagged flux dataset.");
        if (make_unreadable)
        {
          const H5IdHandle space(H5Screate(H5S_SCALAR), H5Sclose);
          if (space.Id() < 0)
            throw std::runtime_error("Cannot create the scalar lagged flux dataspace.");
          const H5IdHandle dataset(H5Dcreate2(file.Id(),
                                              second_dataset,
                                              H5T_NATIVE_DOUBLE,
                                              space.Id(),
                                              H5P_DEFAULT,
                                              H5P_DEFAULT,
                                              H5P_DEFAULT),
                                   H5Dclose);
          if (dataset.Id() < 0)
            throw std::runtime_error("Cannot create the malformed lagged flux dataset.");
        }
        else if (not second_flux.empty() and
                 not H5WriteDataset1D<double>(file.Id(), second_dataset, second_flux))
          throw std::runtime_error("Cannot restore the second groupset lagged flux dataset.");
      });
  };

  edit_checkpoint(true);
  ExpectRejected(
    *problem, checkpoint.rank_path, "failed to read the restart dataset `delayed_psi_old_gs1`");
  EXPECT_EQ(first_angles.GetOldDelayedAngularDOFsAsSTLVector(), live_flux);

  edit_checkpoint(false);
  EXPECT_TRUE(problem->ReadRestartData({}, checkpoint.rank_path));
  EXPECT_EQ(first_angles.GetOldDelayedAngularDOFsAsSTLVector(), std::vector<double>(local_count));
}

// Only the last rank's file lacks the angular layout, so rank zero must learn of it through MPI. It
// then warns once for each groupset. A steady checkpoint and a transient one take different
// readers.
TEST(RestartQuadratureTest, WarnsOncePerGroupsetWithoutStoredLayout)
{
  auto mesh = BuildBoxMesh(1.0, 2, 0.0);
  mesh->SetUniformBlockID(0);
  for (const bool time_dependent : {false, true})
  {
    SCOPED_TRACE(time_dependent);
    const Checkpoint checkpoint;
    auto writer = MakeProblem(mesh, "AAH", checkpoint.stem, 0.0, {0, 1}, time_dependent);
    bool wrote = writer->WriteRestartData();
    mpi_comm.all_reduce(wrote, mpi::op::logical_and<bool>());
    ASSERT_TRUE(wrote);
    RunWithCollectiveErrors(
      [&]
      {
        if (mpi_comm.rank() != mpi_comm.size() - 1)
          return;
        const H5FileHandle file(H5Fopen(checkpoint.rank_path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT));
        if (file.Id() < 0 or H5Adelete(file.Id(), "psi_num_groupsets") < 0)
          throw std::runtime_error("Cannot remove the angular layout from the fixture.");
      });

    auto reader = MakeProblem(mesh, "AAH", "", 0.0, {0, 1}, time_dependent);
    std::ostringstream captured;
    auto* const cout_buffer = std::cout.rdbuf(captured.rdbuf());
    bool read = false;
    std::string error;
    try
    {
      read = reader->ReadRestartData({}, checkpoint.rank_path);
    }
    catch (const std::exception& e)
    {
      error = e.what();
    }
    std::cout.rdbuf(cout_buffer);
    EXPECT_TRUE(read) << error;

    const auto output = captured.str();
    for (int gs = 0; gs < 2; ++gs)
    {
      const auto warning = "no angular quadrature for groupset " + std::to_string(gs);
      int count = 0;
      for (auto pos = output.find(warning); pos != std::string::npos;
           pos = output.find(warning, pos + 1))
        ++count;
      EXPECT_EQ(count, mpi_comm.rank() == 0 ? 1 : 0) << output;
    }
  }
}

TEST(RestartQuadratureTest, RegroupingDiscardsStoredAngularFlux)
{
  auto mesh = BuildBoxMesh(1.0, 2, 0.0);
  mesh->SetUniformBlockID(0);
  const Checkpoint checkpoint;
  auto writer = MakeProblem(mesh, "AAH", checkpoint.stem, 0.0, {1}, false);
  auto& writer_psi = writer->GetPsiNewLocal();
  writer_psi.SetNodalVector(0, std::vector<double>(writer_psi.Size(0), 3.0));
  bool wrote = writer->WriteRestartData();
  mpi_comm.all_reduce(wrote, mpi::op::logical_and<bool>());
  ASSERT_TRUE(wrote);

  auto reader = MakeProblem(mesh, "AAH", "", 0.0, {0, 1}, false);
  auto& psi = reader->GetPsiNewLocal();
  ASSERT_EQ(psi.GetNumGroupsets(), 2U);
  for (size_t gsid = 0; gsid < psi.GetNumGroupsets(); ++gsid)
    psi.SetNodalVector(gsid, std::vector<double>(psi.Size(gsid), 7.0));
  EXPECT_TRUE(reader->ReadRestartData({}, checkpoint.rank_path));
  for (size_t gsid = 0; gsid < psi.GetNumGroupsets(); ++gsid)
  {
    EXPECT_TRUE(psi.IsAllocated(gsid));
    const auto group = psi.GetNodalVector(gsid);
    EXPECT_TRUE(std::ranges::all_of(group, [](double value) { return value == 0.0; }));
  }
}
