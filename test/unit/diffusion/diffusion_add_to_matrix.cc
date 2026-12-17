// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "gmock/gmock.h"
#include "test/unit/common/mesh_builders.h"

#include "modules/diffusion/diffusion_pwlc_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"

#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/math/spatial_discretization/finite_element/piecewise_linear/piecewise_linear_continuous.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/runtime.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

// DiffusionSolver::AddToMatrix adds entries on one rank, and FlushMatrixAssembly is the collective
// call that follows the last AddToMatrix of every rank. The tests add the Robin boundary terms
// (a / b) int_face b_i b_j of a continuous finite element diffusion operator through AddToMatrix,
// to a solver that leaves its own boundary terms out, and compare the assembled matrix with that
// of a solver that adds the terms itself. Ranks differ in how many times they call AddToMatrix, so
// a collective operation inside AddToMatrix would not be matched on every rank.

constexpr double side_length = 3.0;
constexpr unsigned int cells_per_side = 6;
constexpr double diffusion_coeff = 0.5;
constexpr double sigma_r = 0.25;
constexpr double robin_a = 0.25;
constexpr double robin_b = 0.5;

/// Matrix entries of the rows owned by this rank, by (row, column).
using Entries = std::map<std::pair<PetscInt, PetscInt>, double>;

/// The Robin terms of one boundary face.
struct FaceTerms
{
  std::vector<PetscInt> rows;
  std::vector<PetscInt> cols;
  std::vector<double> vals;
};

enum class Batching
{
  /// One AddToMatrix call per rank with all of its terms. A rank without terms makes no call.
  SINGLE,
  /// The number of calls depends on the rank: one call per face on ranks 0, 3, ..., one call
  /// with all terms on ranks 1, 4, ..., and one call per entry on ranks 2, 5, ...
  RANK_DEPENDENT
};

/// Mesh, discretization, and data shared by the solvers of one test.
struct RobinProblem
{
  std::shared_ptr<Mesh> grid;
  std::shared_ptr<SpatialDiscretization> sdm;
  std::map<uint64_t, BoundaryCondition> bcs;
  std::map<unsigned int, Multigroup_D_and_sigR> xs_map;
  std::vector<UnitCellMatrices> unit_cell_matrices;

  RobinProblem()
  {
    grid = BuildSquareMesh(side_length, cells_per_side, 0.0);
    grid->SetUniformBlockID(0);
    grid->SetOrthogonalBoundaries();
    sdm = PieceWiseLinearContinuous::New(grid);

    // Robin conditions with a nonzero coefficient on two sides, reflecting on the others.
    for (const auto& [bid, name] : grid->GetBoundaryIDMap())
      bcs[bid] = (name == "xmin" or name == "ymax")
                   ? BoundaryCondition{BCType::ROBIN, {robin_a, robin_b, 0.0}}
                   : BoundaryCondition{BCType::ROBIN, {0.0, 1.0, 0.0}};

    xs_map.insert(std::make_pair(0, Multigroup_D_and_sigR{{diffusion_coeff}, {sigma_r}}));

    unit_cell_matrices.resize(grid->GetLocalCellCount());
    for (const auto& cell : grid->GetLocalCells())
      unit_cell_matrices[cell->local_id] = ComputeUnitCellIntegrals(*sdm, *cell);
  }

  const UnknownManager& UnknownStructure() const { return sdm->UNITARY_UNKNOWN_MANAGER; }

  std::unique_ptr<DiffusionPWLCSolver> MakeSolver(const std::string& name, bool suppress_bcs) const
  {
    auto solver = std::make_unique<DiffusionPWLCSolver>(
      name, *sdm, UnknownStructure(), bcs, xs_map, unit_cell_matrices, suppress_bcs, false);
    solver->Initialize();
    return solver;
  }

  /// The Robin terms of this rank's boundary faces, face by face.
  std::vector<FaceTerms> RobinTerms() const
  {
    std::vector<FaceTerms> terms;
    for (const auto& cell : grid->GetLocalCells())
    {
      const auto& cell_mapping = sdm->GetCellMapping(*cell);
      for (size_t f = 0; f < cell->faces.size(); ++f)
      {
        const auto& face = cell->faces[f];
        if (face.has_neighbor)
          continue;
        const auto& bc = bcs.at(face.neighbor_id);
        if (std::fabs(bc.values[0]) < 1.0e-12)
          continue;

        const auto& face_mass = unit_cell_matrices[cell->local_id].intS_shapeI_shapeJ[f];
        const auto num_face_nodes = cell_mapping.GetNumFaceNodes(f);
        FaceTerms face_terms;
        for (size_t fi = 0; fi < num_face_nodes; ++fi)
        {
          const auto i = cell_mapping.MapFaceNode(f, fi);
          for (size_t fj = 0; fj < num_face_nodes; ++fj)
          {
            const auto j = cell_mapping.MapFaceNode(f, fj);
            face_terms.rows.push_back(
              static_cast<PetscInt>(sdm->MapDOF(*cell, i, UnknownStructure(), 0, 0)));
            face_terms.cols.push_back(
              static_cast<PetscInt>(sdm->MapDOF(*cell, j, UnknownStructure(), 0, 0)));
            face_terms.vals.push_back(bc.values[0] / bc.values[1] * face_mass(i, j));
          }
        }
        terms.push_back(std::move(face_terms));
      }
    }
    return terms;
  }

  std::vector<double> Source() const
  {
    return std::vector<double>(sdm->GetNumLocalAndGhostDOFs(UnknownStructure()), 1.0);
  }
};

Entries
OwnedEntries(const Mat& matrix)
{
  PetscInt first_row = 0;
  PetscInt end_row = 0;
  OpenSnPETScCall(MatGetOwnershipRange(matrix, &first_row, &end_row));

  Entries entries;
  for (PetscInt row = first_row; row < end_row; ++row)
  {
    PetscInt num_cols = 0;
    const PetscInt* cols = nullptr;
    const PetscScalar* vals = nullptr;
    OpenSnPETScCall(MatGetRow(matrix, row, &num_cols, &cols, &vals));
    for (PetscInt c = 0; c < num_cols; ++c)
      entries[{row, cols[c]}] = vals[c];
    OpenSnPETScCall(MatRestoreRow(matrix, row, &num_cols, &cols, &vals));
  }
  return entries;
}

/// Number of AddToMatrix calls and of added entries whose row another rank owns, on this rank.
struct AddCounts
{
  size_t calls = 0;
  size_t off_rank_entries = 0;
};

/**
 * Adds the Robin terms through AddToMatrix to a solver without boundary terms, flushes once, and
 * assembles the operator. With `skip_last_rank` on several ranks, the last rank adds nothing and
 * makes no call.
 */
Entries
AssembleWithAddedTerms(const RobinProblem& problem,
                       const std::string& name,
                       const Batching batching,
                       const bool skip_last_rank,
                       AddCounts& counts)
{
  auto solver = problem.MakeSolver(name, true);

  PetscInt first_row = 0;
  PetscInt end_row = 0;
  OpenSnPETScCall(MatGetOwnershipRange(solver->GetSystemMatrix(), &first_row, &end_row));

  // On one rank the last rank is the only one, so it keeps its terms.
  const int rank = opensn::mpi_comm.rank();
  const int num_ranks = opensn::mpi_comm.size();
  const bool skip = skip_last_rank and num_ranks > 1 and rank == num_ranks - 1;
  const auto terms = skip ? std::vector<FaceTerms>() : problem.RobinTerms();

  counts = AddCounts();
  auto add = [&](const std::vector<PetscInt>& rows,
                 const std::vector<PetscInt>& cols,
                 const std::vector<double>& vals)
  {
    solver->AddToMatrix(rows, cols, vals);
    ++counts.calls;
    counts.off_rank_entries += static_cast<size_t>(std::count_if(
      rows.begin(), rows.end(), [&](PetscInt row) { return row < first_row or row >= end_row; }));
  };

  const bool per_face = batching == Batching::RANK_DEPENDENT and rank % 3 == 0;
  const bool per_entry = batching == Batching::RANK_DEPENDENT and rank % 3 == 2;
  if (per_face)
  {
    for (const auto& face_terms : terms)
      add(face_terms.rows, face_terms.cols, face_terms.vals);
  }
  else if (per_entry)
  {
    for (const auto& face_terms : terms)
      for (size_t n = 0; n < face_terms.vals.size(); ++n)
        add({face_terms.rows[n]}, {face_terms.cols[n]}, {face_terms.vals[n]});
  }
  else if (not terms.empty())
  {
    FaceTerms all;
    for (const auto& face_terms : terms)
    {
      all.rows.insert(all.rows.end(), face_terms.rows.begin(), face_terms.rows.end());
      all.cols.insert(all.cols.end(), face_terms.cols.begin(), face_terms.cols.end());
      all.vals.insert(all.vals.end(), face_terms.vals.begin(), face_terms.vals.end());
    }
    add(all.rows, all.cols, all.vals);
  }

  // Collective: every rank, also one that added nothing.
  solver->FlushMatrixAssembly();
  solver->AssembleAand_b(problem.Source());

  return OwnedEntries(solver->GetSystemMatrix());
}

double
MaxAbs(const Entries& entries)
{
  double local_max = 0.0;
  for (const auto& [index, value] : entries)
    local_max = std::max(local_max, std::fabs(value));
  double global_max = 0.0;
  opensn::mpi_comm.all_reduce(local_max, global_max, mpi::op::max<double>());
  return global_max;
}

/// Largest |a - b| over the entries of either matrix on all ranks. A missing entry counts as zero.
double
MaxDifference(const Entries& a, const Entries& b)
{
  double local_max = 0.0;
  for (const auto& [index, value] : a)
  {
    const auto it = b.find(index);
    local_max = std::max(local_max, std::fabs(value - (it == b.end() ? 0.0 : it->second)));
  }
  for (const auto& [index, value] : b)
    if (a.find(index) == a.end())
      local_max = std::max(local_max, std::fabs(value));
  double global_max = 0.0;
  opensn::mpi_comm.all_reduce(local_max, global_max, mpi::op::max<double>());
  return global_max;
}

size_t
GlobalSum(const size_t local_value)
{
  size_t global_value = 0;
  opensn::mpi_comm.all_reduce(local_value, global_value, mpi::op::sum<size_t>());
  return global_value;
}

size_t
GlobalMin(const size_t local_value)
{
  size_t global_value = 0;
  opensn::mpi_comm.all_reduce(local_value, global_value, mpi::op::min<size_t>());
  return global_value;
}

size_t
GlobalMax(const size_t local_value)
{
  size_t global_value = 0;
  opensn::mpi_comm.all_reduce(local_value, global_value, mpi::op::max<size_t>());
  return global_value;
}

} // namespace

// The terms added through AddToMatrix give the matrix that the solver assembles with its own
// Robin terms. The two assemblies add the same terms in a different order, so the entries agree to
// round-off.
TEST(DiffusionAddToMatrix, AddedRobinTermsMatchSolverBoundaryTerms)
{
  const RobinProblem problem;

  auto reference_solver = problem.MakeSolver("AddToMatrixReference", false);
  reference_solver->AssembleAand_b(problem.Source());
  const auto reference = OwnedEntries(reference_solver->GetSystemMatrix());
  const double scale = MaxAbs(reference);
  ASSERT_GT(scale, 0.0);

  // Without the added terms the matrix differs by the size of the terms.
  auto suppressed_solver = problem.MakeSolver("AddToMatrixSuppressed", true);
  suppressed_solver->AssembleAand_b(problem.Source());
  EXPECT_GT(MaxDifference(OwnedEntries(suppressed_solver->GetSystemMatrix()), reference),
            1.0e-3 * scale);

  for (const auto batching : {Batching::SINGLE, Batching::RANK_DEPENDENT})
  {
    SCOPED_TRACE(batching == Batching::SINGLE ? "single batch" : "rank-dependent batches");
    AddCounts counts;
    const auto added = AssembleWithAddedTerms(problem, "AddToMatrixAdded", batching, false, counts);
    EXPECT_LT(MaxDifference(added, reference), 1.0e-13 * scale);

    // On several ranks, some added entries are in rows that another rank owns.
    if (opensn::mpi_comm.size() > 1)
    {
      EXPECT_GT(GlobalSum(counts.off_rank_entries), 0U);
    }
  }
}

// The matrix does not depend on how a rank splits its entries over AddToMatrix calls, and a rank
// may make no call at all: here the last rank adds nothing, and the other ranks make different
// numbers of calls.
TEST(DiffusionAddToMatrix, BatchesAndRanksWithoutEntries)
{
  const RobinProblem problem;

  AddCounts single_counts;
  const auto single =
    AssembleWithAddedTerms(problem, "AddToMatrixSingle", Batching::SINGLE, true, single_counts);
  const double scale = MaxAbs(single);
  ASSERT_GT(scale, 0.0);

  AddCounts batched_counts;
  const auto batched = AssembleWithAddedTerms(
    problem, "AddToMatrixBatched", Batching::RANK_DEPENDENT, true, batched_counts);
  EXPECT_LT(MaxDifference(batched, single), 1.0e-13 * scale);

  const auto min_calls = GlobalMin(batched_counts.calls);
  const auto max_calls = GlobalMax(batched_counts.calls);
  EXPECT_GT(max_calls, 1U);
  if (opensn::mpi_comm.size() > 1)
  {
    EXPECT_EQ(min_calls, 0U);
  }
}

TEST(DiffusionAddToMatrix, RejectsMismatchedSizes)
{
  const RobinProblem problem;
  auto solver = problem.MakeSolver("AddToMatrixSizes", true);
  EXPECT_THROW(solver->AddToMatrix({0, 1}, {0}, {1.0, 2.0}), std::invalid_argument);
  EXPECT_THROW(solver->AddToMatrix({0}, {0}, {}), std::invalid_argument);
  // Collective, so that the solver is left assembled on every rank.
  solver->FlushMatrixAssembly();
}
