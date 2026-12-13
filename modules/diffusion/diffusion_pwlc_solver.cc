// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/diffusion/diffusion_pwlc_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/acceleration.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_structs.h"
#include "framework/math/spatial_discretization/finite_element/unit_cell_matrices.h"
#include "framework/math/spatial_discretization/spatial_discretization.h"
#include "framework/math/petsc_utils/petsc_utils.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"

#include <numeric>
#include <unordered_map>

namespace opensn
{

namespace
{

/**
 * Returns the Dirichlet value of each vertex on a Dirichlet boundary. A boundary without a
 * condition is Dirichlet with value zero. A vertex on several Dirichlet boundaries takes the value
 * of the boundary with the smallest ID. Ghost cells hold every cell that shares a vertex with a
 * local cell, so the map is complete for the vertices of the local cells.
 */
std::unordered_map<uint64_t, double>
DirichletVertexValues(const Mesh& grid, const std::map<uint64_t, BoundaryCondition>& bcs)
{
  std::unordered_map<uint64_t, std::pair<uint64_t, double>> marked;
  const auto mark = [&](const Cell& cell)
  {
    for (const auto& face : cell.faces)
    {
      if (face.has_neighbor)
        continue;
      BoundaryCondition bc;
      if (const auto it = bcs.find(face.neighbor_id); it != bcs.end())
        bc = it->second;
      if (bc.type != BCType::DIRICHLET)
        continue;
      for (const auto vid : face.vertex_ids)
      {
        const auto [it, inserted] = marked.try_emplace(vid, face.neighbor_id, bc.values[0]);
        if (not inserted and face.neighbor_id < it->second.first)
          it->second = {face.neighbor_id, bc.values[0]};
      }
    }
  };
  for (const auto& cell : grid.GetLocalCells())
    mark(*cell);
  for (const auto ghost_id : grid.GetGhostGlobalIDs())
    mark(grid.GetGlobalCell(ghost_id));

  std::unordered_map<uint64_t, double> values;
  values.reserve(marked.size());
  for (const auto& [vid, bid_value] : marked)
    values.emplace(vid, bid_value.second);
  return values;
}

} // namespace

DiffusionPWLCSolver::DiffusionPWLCSolver(std::string name,
                                         const opensn::SpatialDiscretization& sdm,
                                         const UnknownManager& uk_man,
                                         std::map<uint64_t, BoundaryCondition> bcs,
                                         MatID2XSMap map_mat_id_2_xs,
                                         const std::vector<UnitCellMatrices>& unit_cell_matrices,
                                         const bool suppress_bcs,
                                         const bool verbose)
  : DiffusionSolver(std::move(name),
                    sdm,
                    uk_man,
                    std::move(bcs),
                    std::move(map_mat_id_2_xs),
                    unit_cell_matrices,
                    suppress_bcs,
                    true,
                    verbose),
    dirichlet_values_(suppress_bcs_ ? std::unordered_map<uint64_t, double>{}
                                    : DirichletVertexValues(*grid_, bcs_))
{
  OpenSnInternalErrorIf(sdm_.GetType() != SpatialDiscretizationType::PIECEWISE_LINEAR_CONTINUOUS,
                        GetName() + ": PWLC diffusion requires a PWLC discretization.");
}

void
DiffusionPWLCSolver::AssembleAand_b(const std::vector<double>& q_vector)
{
  const auto num_local_dofs = sdm_.GetNumLocalAndGhostDOFs(uk_man_);
  OpenSnInvalidArgumentIf(q_vector.size() != num_local_dofs,
                          GetName() + ": The diffusion source vector has " +
                            std::to_string(q_vector.size()) + " values, but the solver has " +
                            std::to_string(num_local_dofs) + " local and ghost unknowns.");

  const std::string fname = "PWLC diffusion assembly";
  OpenSnInternalErrorIf(A_ == nullptr or rhs_ == nullptr or ksp_ == nullptr,
                        fname + ": The PETSc matrix, vector, or solver was not created.");
  const PETScOptionsDatabase::Scope petsc_options_scope(*petsc_options_);
  if (options.verbose)
    log.Log() << "Starting assembly";

  const unsigned int num_groups = uk_man_.unknowns.front().num_components;

  OpenSnPETScCall(VecSet(rhs_, 0.0));
  for (const auto& cell : grid_->GetLocalCells())
  {
    const size_t num_faces = cell->faces.size();
    const auto& cell_mapping = sdm_.GetCellMapping(*cell);
    const auto num_nodes = cell_mapping.GetNumNodes();
    const auto cc_nodes = cell_mapping.GetNodeLocations();
    const auto& unit_cell_matrices = unit_cell_matrices_[cell->local_id];

    const auto& intV_gradshapeI_gradshapeJ = unit_cell_matrices.intV_gradshapeI_gradshapeJ;
    const auto& intV_shapeI_shapeJ = unit_cell_matrices.intV_shapeI_shapeJ;

    const auto& xs = mat_id_2_xs_map_.at(cell->block_id);

    // Mark Dirichlet nodes. A node is Dirichlet when it lies on a Dirichlet boundary face of any
    // cell, not only of this one.
    std::vector<std::pair<bool, double>> node_is_dirichlet(num_nodes, {false, 0.0});
    for (size_t i = 0; i < num_nodes; ++i)
      if (const auto it = dirichlet_values_.find(cell->vertex_ids[i]);
          it != dirichlet_values_.end())
        node_is_dirichlet[i] = {true, it->second};

    DenseMatrix<double> cell_A(num_nodes, num_nodes);
    Vector<double> cell_rhs(num_nodes);
    Vector<PetscInt> cell_idxs(num_nodes);
    for (unsigned int g = 0; g < num_groups; ++g)
    {
      cell_A.Set(0.);
      cell_rhs.Set(0.);
      for (size_t i = 0; i < num_nodes; ++i)
        cell_idxs(i) = static_cast<PetscInt>(sdm_.MapDOF(*cell, i, uk_man_, 0, g));

      // Get coefficient and nodal src
      const double Dg = xs.Dg[g];
      const double sigr_g = xs.sigR[g];

      std::vector<double> qg(num_nodes, 0.0);
      for (size_t j = 0; j < num_nodes; ++j)
        qg[j] = q_vector[sdm_.MapDOFLocal(*cell, j, uk_man_, 0, g)];

      // Assemble continuous terms
      for (size_t i = 0; i < num_nodes; ++i)
      {
        // Each cell that contains a Dirichlet node adds the same equation u_i = g_i to its row.
        if (node_is_dirichlet[i].first)
        {
          cell_A(i, i) += 1.0;
          cell_rhs(i) += node_is_dirichlet[i].second;
          continue;
        }
        double entry_rhs_i = 0.0;
        for (size_t j = 0; j < num_nodes; ++j)
        {

          const double entry_aij =
            Dg * intV_gradshapeI_gradshapeJ(i, j) + sigr_g * intV_shapeI_shapeJ(i, j);

          if (not node_is_dirichlet[j].first)
            cell_A(i, j) += entry_aij;
          else
          {
            const double bcvalue = node_is_dirichlet[j].second;
            cell_rhs(i) -= entry_aij * bcvalue;
          }

          entry_rhs_i += intV_shapeI_shapeJ(i, j) * qg[j];
        } // for j

        cell_rhs(i) += entry_rhs_i;
      } // for i

      // Assemble face terms
      for (size_t f = 0; f < num_faces; ++f)
      {
        const auto& face = cell->faces[f];
        const size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);

        const auto& intS_shapeI_shapeJ = unit_cell_matrices.intS_shapeI_shapeJ[f];
        const auto& intS_shapeI = unit_cell_matrices.intS_shapeI[f];

        if (not face.has_neighbor and not suppress_bcs_)
        {
          BoundaryCondition bc;
          if (bcs_.count(face.neighbor_id) > 0)
            bc = bcs_.at(face.neighbor_id);

          // Dirichlet rows are set by the continuous terms.
          if (bc.type == BCType::ROBIN)
          {
            const double aval = bc.values[0];
            const double bval = bc.values[1];
            const double fval = bc.values[2];

            if (std::fabs(bval) < 1.0e-12)
              continue; // a and f assumed zero

            for (size_t fi = 0; fi < num_face_nodes; ++fi)
            {
              const int i = cell_mapping.MapFaceNode(f, fi);
              if (node_is_dirichlet[i].first)
                continue;

              if (std::fabs(aval) >= 1.0e-12)
              {
                for (size_t fj = 0; fj < num_face_nodes; ++fj)
                {
                  const int j = cell_mapping.MapFaceNode(f, fj);

                  const double aij = (aval / bval) * intS_shapeI_shapeJ(i, j);

                  if (not node_is_dirichlet[j].first)
                    cell_A(i, j) += aij;
                  else
                    cell_rhs(i) -= aij * node_is_dirichlet[j].second;
                } // for fj
              } // if a nonzero

              if (std::fabs(fval) >= 1.0e-12)
              {
                const double rhs_val = (fval / bval) * intS_shapeI(i);

                cell_rhs(i) += rhs_val;
              } // if f nonzero
            } // for fi
          } // Robin BC
        } // boundary face
      } // for face

      auto nn = static_cast<PetscInt>(num_nodes);
      OpenSnPETScCall(
        MatSetValues(A_, nn, cell_idxs.data(), nn, cell_idxs.data(), cell_A.data(), ADD_VALUES));
      OpenSnPETScCall(VecSetValues(rhs_, nn, cell_idxs.data(), cell_rhs.data(), ADD_VALUES));
    } // for g
  } // for cell

  OpenSnPETScCall(MatAssemblyBegin(A_, MAT_FINAL_ASSEMBLY));
  OpenSnPETScCall(MatAssemblyEnd(A_, MAT_FINAL_ASSEMBLY));
  OpenSnPETScCall(VecAssemblyBegin(rhs_));
  OpenSnPETScCall(VecAssemblyEnd(rhs_));

  if (options.verbose)
  {
    MatInfo info;
    OpenSnPETScCall(MatGetInfo(A_, MAT_GLOBAL_SUM, &info));

    log.Log() << "Number of mallocs used = " << info.mallocs
              << "\nNumber of non-zeros allocated = " << info.nz_allocated
              << "\nNumber of non-zeros used = " << info.nz_used
              << "\nNumber of unneeded non-zeros = " << info.nz_unneeded;
  }

  if (options.perform_symmetry_check)
  {
    PetscBool symmetry = PETSC_FALSE;
    OpenSnPETScCall(MatIsSymmetric(A_, 1.0e-6, &symmetry));
    OpenSnLogicalErrorIf(symmetry == PETSC_FALSE, fname + ": The matrix symmetry check failed.");
  }

  OpenSnPETScCall(KSPSetOperators(ksp_, A_, A_));

  if (options.verbose)
    log.Log() << "Assembly completed";

  PC pc = nullptr;
  OpenSnPETScCall(KSPGetPC(ksp_, &pc));
  OpenSnPETScCall(PCSetUp(pc));

  OpenSnPETScCall(KSPSetUp(ksp_));
}

void
DiffusionPWLCSolver::Assemble_b(const std::vector<double>& q_vector)
{
  const auto num_local_dofs = sdm_.GetNumLocalAndGhostDOFs(uk_man_);
  OpenSnInvalidArgumentIf(q_vector.size() != num_local_dofs,
                          GetName() + ": The diffusion source vector has " +
                            std::to_string(q_vector.size()) + " values, but the solver has " +
                            std::to_string(num_local_dofs) + " local and ghost unknowns.");
  const std::string fname = "PWLC diffusion source assembly";
  OpenSnInternalErrorIf(A_ == nullptr or rhs_ == nullptr or ksp_ == nullptr,
                        fname + ": The PETSc matrix, vector, or solver was not created.");
  if (options.verbose)
    log.Log() << "Starting assembly";

  const unsigned int num_groups = uk_man_.unknowns.front().num_components;

  OpenSnPETScCall(VecSet(rhs_, 0.0));
  for (const auto& cell : grid_->GetLocalCells())
  {
    const size_t num_faces = cell->faces.size();
    const auto& cell_mapping = sdm_.GetCellMapping(*cell);
    const auto num_nodes = cell_mapping.GetNumNodes();
    const auto cc_nodes = cell_mapping.GetNodeLocations();
    const auto& unit_cell_matrices = unit_cell_matrices_[cell->local_id];

    const auto& intV_gradshapeI_gradshapeJ = unit_cell_matrices.intV_gradshapeI_gradshapeJ;
    const auto& intV_shapeI_shapeJ = unit_cell_matrices.intV_shapeI_shapeJ;
    const auto& intV_shapeI = unit_cell_matrices.intV_shapeI;

    const auto& xs = mat_id_2_xs_map_.at(cell->block_id);

    // Mark Dirichlet nodes. A node is Dirichlet when it lies on a Dirichlet boundary face of any
    // cell, not only of this one.
    std::vector<std::pair<bool, double>> node_is_dirichlet(num_nodes, {false, 0.0});
    for (size_t i = 0; i < num_nodes; ++i)
      if (const auto it = dirichlet_values_.find(cell->vertex_ids[i]);
          it != dirichlet_values_.end())
        node_is_dirichlet[i] = {true, it->second};

    Vector<double> cell_rhs(num_nodes);
    Vector<PetscInt> cell_idxs(num_nodes);

    for (unsigned int g = 0; g < num_groups; ++g)
    {
      cell_rhs.Set(0.);
      for (size_t i = 0; i < num_nodes; ++i)
        cell_idxs(i) = static_cast<PetscInt>(sdm_.MapDOF(*cell, i, uk_man_, 0, g));

      // Get coefficient and nodal src
      std::vector<double> qg(num_nodes, 0.0);
      for (size_t j = 0; j < num_nodes; ++j)
        qg[j] = q_vector[sdm_.MapDOFLocal(*cell, j, uk_man_, 0, g)];

      // Assemble continuous terms
      const double Dg = xs.Dg[g];
      const double sigr_g = xs.sigR[g];

      for (size_t i = 0; i < num_nodes; ++i)
      {
        // Each cell that contains a Dirichlet node adds the right side of u_i = g_i to its row.
        if (node_is_dirichlet[i].first)
        {
          cell_rhs(i) += node_is_dirichlet[i].second;
          continue;
        }
        double entry_rhs_i = 0.0;
        for (size_t j = 0; j < num_nodes; ++j)
        {
          if (node_is_dirichlet[j].first)
          {
            const double entry_aij =
              Dg * intV_gradshapeI_gradshapeJ(i, j) + sigr_g * intV_shapeI_shapeJ(i, j);

            const double bcvalue = node_is_dirichlet[j].second;
            cell_rhs(i) -= entry_aij * bcvalue;
          }

          entry_rhs_i += intV_shapeI_shapeJ(i, j) * qg[j];
        } // for j

        cell_rhs(i) += entry_rhs_i;
      } // for i

      // Assemble face terms
      for (size_t f = 0; f < num_faces; ++f)
      {
        const auto& face = cell->faces[f];
        const size_t num_face_nodes = cell_mapping.GetNumFaceNodes(f);

        const auto& intS_shapeI_shapeJ = unit_cell_matrices.intS_shapeI_shapeJ[f];
        const auto& intS_shapeI = unit_cell_matrices.intS_shapeI[f];

        if (not face.has_neighbor and not suppress_bcs_)
        {
          BoundaryCondition bc;
          if (bcs_.count(face.neighbor_id) > 0)
            bc = bcs_.at(face.neighbor_id);

          // Dirichlet rows are set by the continuous terms.
          if (bc.type == BCType::ROBIN)
          {
            const double aval = bc.values[0];
            const double bval = bc.values[1];
            const double fval = bc.values[2];

            if (std::fabs(bval) < 1.0e-12)
              continue; // a and f assumed zero

            for (size_t fi = 0; fi < num_face_nodes; ++fi)
            {
              const int i = cell_mapping.MapFaceNode(f, fi);
              if (node_is_dirichlet[i].first)
                continue;

              // Lift the Robin matrix terms of Dirichlet nodes, as AssembleAand_b does.
              if (std::fabs(aval) >= 1.0e-12)
                for (size_t fj = 0; fj < num_face_nodes; ++fj)
                {
                  const int j = cell_mapping.MapFaceNode(f, fj);
                  if (node_is_dirichlet[j].first)
                    cell_rhs(i) -=
                      (aval / bval) * intS_shapeI_shapeJ(i, j) * node_is_dirichlet[j].second;
                }

              if (std::fabs(fval) >= 1.0e-12)
              {
                const double rhs_val = (fval / bval) * intS_shapeI(i);

                cell_rhs(i) += rhs_val;
              } // if f nonzero
            } // for fi
          } // Robin BC
        } // boundary face
      } // for face
      auto nn = static_cast<PetscInt>(num_nodes);
      OpenSnPETScCall(VecSetValues(rhs_, nn, cell_idxs.data(), cell_rhs.data(), ADD_VALUES));
    } // for g
  } // for cell

  OpenSnPETScCall(VecAssemblyBegin(rhs_));
  OpenSnPETScCall(VecAssemblyEnd(rhs_));

  if (options.verbose)
    log.Log() << "Assembly completed";
}

void
DiffusionPWLCSolver::Assemble_b(Vec petsc_q_vector)
{
  OpenSnInternalErrorIf(rhs_ == nullptr,
                        GetName() + ": The solver must be initialized before its right-hand "
                                    "side is assembled.");
  PetscInt expected_size = 0;
  PetscInt source_size = 0;
  OpenSnPETScCall(VecGetSize(rhs_, &expected_size));
  OpenSnPETScCall(VecGetSize(petsc_q_vector, &source_size));
  OpenSnInvalidArgumentIf(source_size != expected_size,
                          GetName() + ": The diffusion source vector has " +
                            std::to_string(source_size) + " global values, but the solver has " +
                            std::to_string(expected_size) + ".");

  // PWLC cells can reference nodes owned by neighboring ranks. Gather their source values in
  // the discretization's local and ghost order before running the same assembly as the STL input.
  PetscInt first_owned = 0;
  PetscInt end_owned = 0;
  OpenSnPETScCall(VecGetOwnershipRange(rhs_, &first_owned, &end_owned));
  std::vector<int64_t> indices(end_owned - first_owned);
  std::iota(indices.begin(), indices.end(), static_cast<int64_t>(first_owned));
  const auto ghosts = sdm_.GetGhostDOFIndices(uk_man_);
  if (uk_man_.dof_storage_type == UnknownStorageType::BLOCK)
  {
    // GetGhostDOFIndices lists the ghost DOFs node by node, but MapDOFLocal stores BLOCK ghost DOFs
    // component by component.
    const size_t num_components = uk_man_.GetTotalUnknownStructureSize();
    const size_t num_ghost_nodes = ghosts.size() / num_components;
    for (size_t component = 0; component < num_components; ++component)
      for (size_t node = 0; node < num_ghost_nodes; ++node)
        indices.push_back(static_cast<int64_t>(ghosts[node * num_components + component]));
  }
  else
    indices.insert(indices.end(), ghosts.begin(), ghosts.end());

  std::vector<double> localized_source;
  CopyGlobalVecToSTLvector(petsc_q_vector, indices, localized_source);
  Assemble_b(localized_source);
}

} // namespace opensn
