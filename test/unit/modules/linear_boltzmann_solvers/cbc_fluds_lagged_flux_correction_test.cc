// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/iterative_methods/wgs_context.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/cbc.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_set/angle_set.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/cbc_fluds.h"
#include "framework/gpu/device_binding.h"
#include "framework/graphs/kba_graph_partitioner.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/mesh_generator/extruder_mesh_generator.h"
#include "framework/mesh/mesh_generator/from_file_mesh_generator.h"
#include "framework/parameters/parameter_block.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using namespace opensn;

namespace
{

constexpr unsigned int NUM_GROUPS = 2;

class SchemeRebuildProblem : public DiscreteOrdinatesProblem
{
public:
  using DiscreteOrdinatesProblem::ReinitializeSolverSchemes;

  static std::shared_ptr<SchemeRebuildProblem> Create(const ParameterBlock& params)
  {
    return Build(std::shared_ptr<SchemeRebuildProblem>(new SchemeRebuildProblem(
      MakeInputParameters<DiscreteOrdinatesProblem>("lbs::DiscreteOrdinatesProblem", params))));
  }

private:
  using DiscreteOrdinatesProblem::DiscreteOrdinatesProblem;
};

// On four ranks, the x cuts separate the cells of every broken cycle, so the sweep lags only
// nonlocal faces. Other rank counts use the default partition and lag local faces.
std::shared_ptr<Mesh>
MakeCyclicMesh()
{
  ParameterBlock file_block;
  file_block.AddParameter(
    "filename", std::string(OPENSN_TEST_ROOT) + "/assets/mesh/square2x2_partition_cyclic3.obj");
  auto file_params = FromFileMeshGenerator::GetInputParameters();
  file_params.AssignParameters(file_block);
  const std::shared_ptr<MeshGenerator> from_file =
    std::make_shared<FromFileMeshGenerator>(file_params);

  ParameterBlock inputs("inputs");
  inputs.ChangeToArray();
  inputs.AddParameter(ParameterBlock("0", from_file));

  ParameterBlock layers("layers");
  layers.ChangeToArray();
  for (int i = 0; i < 4; ++i)
  {
    ParameterBlock layer(std::to_string(i));
    layer.AddParameter("z", 0.4 * (i + 1));
    layer.AddParameter("n", 2);
    layers.AddParameter(layer);
  }

  ParameterBlock block;
  block.AddParameter(inputs);
  block.AddParameter(layers);
  if (mpi_comm.size() == 4)
  {
    ParameterBlock kba_block;
    kba_block.AddParameter("nx", 4);
    kba_block.AddParameter("xcuts", std::vector<double>{-0.67, -0.6242, 0.6266});
    auto kba_params = KBAGraphPartitioner::GetInputParameters();
    kba_params.AssignParameters(kba_block);
    block.AddParameter(
      "partitioner",
      std::shared_ptr<GraphPartitioner>(std::make_shared<KBAGraphPartitioner>(kba_params)));
  }

  auto params = ExtruderMeshGenerator::GetInputParameters();
  params.AssignParameters(block);
  auto grid = ExtruderMeshGenerator(params).Execute();
  grid->SetUniformBlockID(0);
  return grid;
}

std::shared_ptr<MultiGroupXS>
MakeXS()
{
  return std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(
    std::string(OPENSN_TEST_ROOT) + "/assets/xs/cbc_correction_2g.xs"));
}

template <class Problem = DiscreteOrdinatesProblem>
std::shared_ptr<Problem>
MakeProblem(std::shared_ptr<Mesh> grid = {},
            int polar_points = 4,
            int message_size = LBSOptions{}.max_mpi_message_size,
            bool use_gpus = false)
{
  const std::shared_ptr<AngularQuadrature> quadrature =
    std::make_shared<GLCProductQuadrature3DXYZ>(polar_points, 8, 0);
  ParameterBlock groupsets("groupsets");
  groupsets.ChangeToArray();
  const auto AddGroupset = [&](int first, int last)
  {
    ParameterBlock groupset(std::to_string(groupsets.GetNumParameters()));
    groupset.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{first, last}));
    groupset.AddParameter("angular_quadrature", quadrature);
    groupset.AddParameter("angle_aggregation_type", std::string("polar"));
    groupset.AddParameter("inner_linear_method", std::string("petsc_gmres"));
    groupsets.AddParameter(groupset);
  };
  AddGroupset(0, NUM_GROUPS - 1);

  ParameterBlock xs_entry("0");
  xs_entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{0}));
  xs_entry.AddParameter("xs", MakeXS());
  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  xs_map.AddParameter(xs_entry);

  ParameterBlock params;
  params.AddParameter("mesh", grid ? grid : MakeCyclicMesh());
  params.AddParameter("num_groups", static_cast<int>(NUM_GROUPS));
  params.AddParameter(groupsets);
  params.AddParameter(xs_map);
  params.AddParameter("sweep_type", std::string("CBC"));
  params.AddParameter("use_gpus", use_gpus);
  ParameterBlock options("options");
  options.AddParameter("max_mpi_message_size", message_size);
  params.AddParameter(options);
  return Problem::Create(params);
}

// Unique positive value for each (cell, face, downwind face node, group, direction).
double
Encode(std::uint32_t cell_local_id,
       unsigned int face,
       unsigned int face_node,
       unsigned int group,
       std::size_t angle)
{
  return 1.0 + group +
         NUM_GROUPS * (static_cast<double>(angle) +
                       256.0 * (face_node + 16.0 * (face + 16.0 * cell_local_id)));
}

} // namespace

TEST(CBCFLUDSLaggedFluxCorrection, CorrectionLandsWhereTheSweepReadsIt)
{
  const auto problem = MakeProblem();
  const auto& grid = *problem->GetGrid();
  auto& angle_agg = *problem->GetGroupsets().front().angle_agg;

  const auto num_delayed = angle_agg.GetNewDelayedAngularDOFsAsSTLVector().size();
  std::size_t num_read = 0;
  std::size_t num_local_read = 0;
  std::size_t num_nonlocal_read = 0;
  std::size_t num_permuted_nodes = 0;
  std::size_t num_wrong = 0;
  double sum_read = 0.0;
  const auto VisitDelayed = [&](const auto& visit)
  {
    for (auto& angle_set : angle_agg)
    {
      auto& fluds = dynamic_cast<CBC_FLUDS&>(angle_set->GetFLUDS());
      const auto& common_data = fluds.GetCommonData();
      const auto num_angles = angle_set->GetAngleIndices().size();
      ASSERT_EQ(angle_set->GetNumGroups(), NUM_GROUPS);
      ASSERT_GT(num_angles, 1U);
      for (const auto& cell_ptr : grid.GetLocalCells())
      {
        const auto cell_local_id = static_cast<std::uint32_t>(cell_ptr->local_id);
        for (unsigned int f = 0; f < cell_ptr->faces.size(); ++f)
        {
          const bool local = common_data.IsDelayedLocalIncomingFace(cell_local_id, f);
          const bool nonlocal = common_data.IsDelayedNonlocalIncomingFace(cell_local_id, f);
          if (not local and not nonlocal)
            continue;
          const auto& mapping =
            common_data.GetFaceNodalMapping(cell_local_id, f).face_node_mapping_;
          for (unsigned int fj = 0; fj < mapping.size(); ++fj)
          {
            const auto upwind_node = static_cast<unsigned int>(mapping[fj]);
            if (upwind_node != fj)
              ++num_permuted_nodes;
            for (std::size_t n = 0; n < num_angles; ++n)
            {
              double* psi =
                local ? fluds.DelayedUpwindPsi(cell_local_id, f, upwind_node, n)
                      : fluds.DelayedNLUpwindPsi(
                          common_data.GetDelayedNonlocalFaceByLocalFace(cell_local_id, f), fj, n);
              for (unsigned int g = 0; g < NUM_GROUPS; ++g)
              {
                visit(&psi[g], cell_local_id, f, fj, g, angle_set->GetAngleIndices()[n]);
                (local ? num_local_read : num_nonlocal_read) += 1;
              }
            }
          }
        }
      }
    }
  };

  std::unordered_map<const double*, double> initial;
  VisitDelayed(
    [&](double* psi, auto cell, auto face, auto node, auto group, auto angle)
    {
      const double value = Encode(cell, face, node, group, angle);
      EXPECT_TRUE(initial.emplace(psi, value).second);
      *psi = value;
    });
  EXPECT_EQ(initial.size(), num_delayed);
  angle_agg.SetDelayedPsiOld2New();
  angle_agg.CorrectNewDelayedAngularFlux([](auto cell, auto face, auto node, auto group)
                                         { return Encode(cell, face, node, group, 0); });
  const auto corrected = angle_agg.GetNewDelayedAngularDOFsAsSTLVector();
  angle_agg.SetDelayedPsiNew2Old();

  std::unordered_set<const double*> visited;
  VisitDelayed(
    [&](double* psi, auto cell, auto face, auto node, auto group, auto)
    {
      EXPECT_TRUE(visited.insert(psi).second);
      const double expected = initial.at(psi) + Encode(cell, face, node, group, 0);
      if (*psi != expected)
        ++num_wrong;
      sum_read += *psi;
      ++num_read;
    });
  EXPECT_EQ(visited.size(), num_delayed);
  EXPECT_EQ(num_wrong, 0U);

  EXPECT_EQ(num_read, corrected.size());
  double sum_corrected = 0.0;
  std::size_t num_uncorrected = 0;
  for (const double value : corrected)
  {
    sum_corrected += value;
    if (value <= 0.0)
      ++num_uncorrected;
  }
  EXPECT_EQ(num_uncorrected, 0U);
  EXPECT_EQ(sum_corrected, sum_read);

  std::size_t global_local_read = 0;
  std::size_t global_nonlocal_read = 0;
  std::size_t global_permuted = 0;
  mpi_comm.all_reduce(num_local_read, global_local_read, mpi::op::sum<std::size_t>());
  mpi_comm.all_reduce(num_nonlocal_read, global_nonlocal_read, mpi::op::sum<std::size_t>());
  mpi_comm.all_reduce(num_permuted_nodes, global_permuted, mpi::op::sum<std::size_t>());
  EXPECT_GT(global_permuted, 0U);
  if (mpi_comm.size() == 4)
  {
    EXPECT_EQ(global_local_read, 0U);
    // In each of the 8 azimuthal directions, 2 pairs of cells in every layer depend on each other,
    // and the sweep lags one face of each pair. With 8 layers and 4 polar angles, 512 faces with 4
    // nodes and 2 groups hold 4,096 values. The test visits each value twice.
    EXPECT_EQ(global_nonlocal_read, 8192U);
  }
  else
    EXPECT_GT(global_local_read, 0U);
}

TEST(CBCFLUDSLaggedFluxCorrection, EnergySlopesFollowTheFluxOfEachDirection)
{
  const auto problem = MakeProblem();
  const auto& grid = *problem->GetGrid();
  const auto& groupset = problem->GetGroupsets().front();
  // The slope values are negative, so they cannot be mistaken for flux values.
  const auto Flux = [](auto cell, auto face, auto node, auto group)
  { return Encode(cell, face, node, group, 0); };
  const auto Slope = [](auto cell, auto face, auto node, auto group)
  { return -Encode(cell, face, node, group, 1); };

  std::size_t num_read = 0;
  std::size_t num_wrong = 0;
  for (auto& angle_set : *groupset.angle_agg)
  {
    auto& flux_only = dynamic_cast<CBC_FLUDS&>(angle_set->GetFLUDS());
    const auto& common_data = flux_only.GetCommonData();
    const auto& angles = angle_set->GetAngleIndices();
    CBC_FLUDS fluds(NUM_GROUPS, angles.size(), common_data, true);
    EXPECT_EQ(flux_only.GetDirectionStride(), NUM_GROUPS);
    EXPECT_EQ(fluds.GetDirectionStride(), 2 * NUM_GROUPS);
    EXPECT_EQ(fluds.GetFaceNodeStride(), 2 * flux_only.GetFaceNodeStride());
    EXPECT_EQ(fluds.DelayedLocalPsi().size(), 2 * flux_only.DelayedLocalPsi().size());

    // A FLUDS without slopes ignores the slope correction.
    flux_only.AddToNewDelayedAngularSlope(Slope);
    for (const double value : flux_only.DelayedLocalPsi())
      EXPECT_EQ(value, 0.0);
    for (const auto& values : flux_only.DelayedPrelocIOutgoingPsi())
      for (const double value : values)
        EXPECT_EQ(value, 0.0);

    fluds.CorrectNewDelayedAngularFlux(Flux);
    fluds.AddToNewDelayedAngularSlope(Slope);

    // The current contains only the angular flux, which is the same in every direction here.
    flux_only.CorrectNewDelayedAngularFlux(Flux);
    std::vector<double> flux_only_currents;
    std::vector<double> currents;
    const auto Collect = [](std::vector<double>& values)
    { return [&values](auto, auto, auto, auto, double current) { values.push_back(current); }; };
    flux_only.TallyDelayedIncomingCurrent(
      *groupset.quadrature, angles, false, Collect(flux_only_currents));
    fluds.TallyDelayedIncomingCurrent(*groupset.quadrature, angles, false, Collect(currents));
    EXPECT_EQ(currents, flux_only_currents);

    fluds.SetDelayedLocalPsiNewToOld();
    fluds.SetDelayedOutgoingPsiNewToOld();
    for (const auto& cell : grid.GetLocalCells())
      for (unsigned int f = 0; f < cell->faces.size(); ++f)
      {
        const auto id = static_cast<std::uint32_t>(cell->local_id);
        const bool local = common_data.IsDelayedLocalIncomingFace(id, f);
        if (not local and not common_data.IsDelayedNonlocalIncomingFace(id, f))
          continue;
        const auto& mapping = common_data.GetFaceNodalMapping(id, f).face_node_mapping_;
        EXPECT_EQ(fluds.GetIncomingNonlocalPsiSize(id, f),
                  2 * mapping.size() * angles.size() * NUM_GROUPS);
        for (unsigned int fj = 0; fj < mapping.size(); ++fj)
          for (std::size_t n = 0; n < angles.size(); ++n)
          {
            const double* psi =
              local ? fluds.DelayedUpwindPsi(id, f, static_cast<unsigned int>(mapping[fj]), n)
                    : fluds.DelayedNLUpwindPsi(
                        common_data.GetDelayedNonlocalFaceByLocalFace(id, f), fj, n);
            for (unsigned int g = 0; g < NUM_GROUPS; ++g)
            {
              num_wrong += psi[g] != Flux(id, f, fj, g);
              num_wrong += psi[NUM_GROUPS + g] != Slope(id, f, fj, g);
              num_read += 2;
            }
          }
      }
  }
  EXPECT_EQ(num_wrong, 0U);
  mpi_comm.all_reduce(num_read, mpi::op::sum<std::size_t>());
  EXPECT_GT(num_read, 0U);
}

TEST(CBCFLUDSLaggedFluxCorrection, RuntimeSplitsDelayedMessages)
{
  if (mpi_comm.size() != 4)
    GTEST_SKIP() << "This test uses the four-rank cyclic partition.";

  // The limit is not a whole number of doubles, so each chunk must be rounded down.
  constexpr int message_bytes = 1028;
  const auto problem = MakeProblem({}, 16, message_bytes);
  const auto& grid = *problem->GetGrid();
  const auto vertex_count = static_cast<double>(grid.GetGlobalVertexCount());
  ASSERT_GT(vertex_count, 0.0);
  bool local_fragmented_send = false;
  // The receiver checks its vertex order independently of the sender's permutation.
  const auto Value = [vertex_count](int rank,
                                    const CBC_FLUDSCommonData::LaggedFace& face,
                                    std::uint64_t vertex,
                                    std::size_t entry)
  {
    return 1.0 + rank +
           8.0 * (static_cast<double>(entry) +
                  64.0 * (static_cast<double>(vertex) +
                          vertex_count *
                            (face.producer_face + 32.0 * static_cast<double>(face.producer))));
  };

  for (auto& angle_set : *problem->GetGroupsets().front().angle_agg)
  {
    auto& fluds = dynamic_cast<CBC_FLUDS&>(angle_set->GetFLUDS());
    const auto& layout = fluds.GetCommonData().GetLaggedLayout();
    const auto stride = angle_set->GetNumAngles() * angle_set->GetNumGroups();
    EXPECT_LE(stride, 64U);
    for (const auto& face : layout.outgoing)
    {
      auto* psi = fluds.GetDelayedRemoteSendFace(face.cell, face.face);
      const auto& vertices = grid.GetLocalCell(face.cell).faces.at(face.face).vertex_ids;
      if (vertices.size() != face.nodes)
      {
        ADD_FAILURE() << "Rank " << mpi_comm.rank() << ", cell " << face.cell << ", face "
                      << face.face << ": expected " << vertices.size() << " nodes, got "
                      << face.nodes << ".";
        mpi_comm.abort(1);
      }
      for (std::size_t node = 0; node < vertices.size(); ++node)
        for (std::size_t i = 0; i < stride; ++i)
          psi[node * stride + i] = Value(mpi_comm.rank(), face, vertices[node], i);
    }
    for (std::size_t i = 0; i < layout.destinations.size(); ++i)
      local_fragmented_send |= fluds.GetDelayedRemoteSendRange(i).size_bytes() > message_bytes;

    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
    for (;;)
    {
      const bool sent = angle_set->FlushSendBuffers() == AngleSetStatus::MESSAGES_SENT;
      const bool received = angle_set->ReceiveDelayedData();
      if (sent and received)
        break;
      if (std::chrono::steady_clock::now() >= deadline)
      {
        ADD_FAILURE() << "Angle set " << angle_set->GetID() << " timed out with sends complete "
                      << sent << " and receives complete " << received << ".";
        mpi_comm.abort(1);
      }
    }
    // The wire stores each face in receiver vertex order.
    const auto& received_psi = fluds.DelayedPrelocIOutgoingPsi();
    std::vector<std::size_t> num_checked(layout.sources.size(), 0);
    std::size_t num_wrong = 0;
    for (const auto& face : layout.incoming)
    {
      const auto& psi = received_psi[face.peer_index];
      const auto& vertices = grid.GetLocalCell(face.cell).faces.at(face.face).vertex_ids;
      if (vertices.size() != face.nodes)
      {
        ADD_FAILURE() << "Rank " << mpi_comm.rank() << ", cell " << face.cell << ", face "
                      << face.face << ": expected " << vertices.size() << " nodes, got "
                      << face.nodes << ".";
        mpi_comm.abort(1);
      }
      for (std::size_t node = 0; node < vertices.size(); ++node)
        for (std::size_t i = 0; i < stride; ++i)
          num_wrong += psi[(face.node_offset + node) * stride + i] !=
                       Value(face.peer, face, vertices[node], i);
      num_checked[face.peer_index] += face.nodes * stride;
    }
    EXPECT_EQ(num_wrong, 0U);
    for (std::size_t i = 0; i < layout.sources.size(); ++i)
      EXPECT_EQ(num_checked[i], received_psi[i].size());
  }

  bool fragmented_send = false;
  mpi_comm.all_reduce(local_fragmented_send, fragmented_send, mpi::op::logical_or<bool>());
  EXPECT_TRUE(fragmented_send);
}

namespace
{
bool
AllRanksHaveGPUs()
{
  bool all_have_gpus = not GetVisibleGPUIDs().empty();
  mpi_comm.all_reduce(all_have_gpus, mpi::op::logical_and<bool>());
  return all_have_gpus;
}
std::shared_ptr<Mesh>
MakeTwoRankCycleMesh(const std::string& filename)
{
  ParameterBlock file_block;
  file_block.AddParameter("filename", filename);
  auto file_params = FromFileMeshGenerator::GetInputParameters();
  file_params.AssignParameters(file_block);
  const std::shared_ptr<MeshGenerator> from_file =
    std::make_shared<FromFileMeshGenerator>(file_params);

  ParameterBlock inputs("inputs");
  inputs.ChangeToArray();
  inputs.AddParameter(ParameterBlock("0", from_file));
  ParameterBlock layer("0");
  layer.AddParameter("z", 0.25);
  layer.AddParameter("n", 1);
  ParameterBlock layers("layers");
  layers.ChangeToArray();
  layers.AddParameter(layer);
  ParameterBlock partition;
  partition.AddParameter("ny", 2);
  partition.AddParameter("ycuts", std::vector<double>{0.6});
  auto partition_params = KBAGraphPartitioner::GetInputParameters();
  partition_params.AssignParameters(partition);

  ParameterBlock block;
  block.AddParameter(inputs);
  block.AddParameter(layers);
  block.AddParameter(
    "partitioner",
    std::shared_ptr<GraphPartitioner>(std::make_shared<KBAGraphPartitioner>(partition_params)));
  auto params = ExtruderMeshGenerator::GetInputParameters();
  params.AssignParameters(block);
  const auto grid = ExtruderMeshGenerator(params).Execute();
  grid->SetUniformBlockID(0);

  return grid;
}

} // namespace

TEST(CBCDSetup, DelayedCountAfterSchemeRebuild)
{
  if (mpi_comm.size() != 2 or not AllRanksHaveGPUs())
    GTEST_SKIP() << "This test requires GPU support on two ranks.";

  const auto grid = MakeTwoRankCycleMesh(
    std::string(OPENSN_TEST_ROOT) +
    "/python/modules/linear_boltzmann_solvers/transport_steady/cbc_distributed_cycle.obj");
  const auto problem = MakeProblem<SchemeRebuildProblem>(grid, 2, 1024, true);
  auto& aggregation = *problem->GetGroupsets().front().angle_agg;
  const auto before = aggregation.GetNumDelayedAngularDOFs();
  int ranks_with_lag = before.first != 0;
  mpi_comm.all_reduce(ranks_with_lag, mpi::op::sum<int>());
  ASSERT_EQ(ranks_with_lag, 1);
  auto global_count = before.first;
  mpi_comm.all_reduce(global_count, mpi::op::sum<std::size_t>());
  int ranks_with_global_count = before.second == global_count;
  mpi_comm.all_reduce(ranks_with_global_count, mpi::op::sum<int>());
  ASSERT_EQ(ranks_with_global_count, mpi_comm.size());

  problem->ReinitializeSolverSchemes();
  EXPECT_EQ(aggregation.GetNumDelayedAngularDOFs(), before);
}
