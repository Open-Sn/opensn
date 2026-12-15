// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/angle_aggregation/angle_aggregation.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/spds/spds.h"
#include <cstddef>
#include <span>

namespace opensn::detail
{

/// Group indices in input order. Each representative is the first index of its group.
UniqueSOGroupings GroupByRepresentative(std::span<const std::size_t> representatives);

/**
 * Group CBC directions with the same face orientations on every rank.
 *
 * All ranks in mpi_comm call this function with the same directions in the same order.
 * Each group starts with its lowest direction index. The groups follow that index order.
 *
 * \param mesh Local mesh and ghost cells.
 * \param neighbors Face neighbor information for the local cells.
 * \param directions Directions in quadrature order.
 * \param num_setup_threads Maximum number of threads for local comparisons.
 * \return Identical groups on all ranks.
 * \throw std::logic_error If any rank cannot compute or compare its face orientations.
 */
UniqueSOGroupings GroupCBCDirectionsByFaceOrientations(const Mesh& mesh,
                                                       const SPDSFaceNeighborInfoVec& neighbors,
                                                       std::span<const Vector3> directions,
                                                       std::size_t num_setup_threads);

} // namespace opensn::detail
