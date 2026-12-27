// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/cbc_csda_sweep_chunk.h"

namespace opensn
{

namespace
{

/**
 * Interior face values of one cell in a CBC FLUDS.
 *
 * Every CBC bank and send buffer stores the energy slopes of a direction directly after its
 * angular fluxes. See CBC_FLUDS::GetDirectionStride.
 */
struct CBCCSDAFaceValues
{
  /// First group of the first direction on each face, for incoming and outgoing faces.
  const std::vector<CBCIncomingFace>& incoming;
  const std::vector<double*>& outgoing;
  std::size_t num_groups;
  std::size_t direction_stride;
  std::size_t face_node_stride;

  const double* IncomingPsi(std::size_t f, std::size_t fj, std::size_t n) const
  {
    const double* psi = incoming[f].Node(fj, face_node_stride);
    return psi ? psi + n * direction_stride : nullptr;
  }

  const double* IncomingSlope(std::size_t f, std::size_t n) const
  {
    const double* psi = IncomingPsi(f, 0, n);
    return psi ? psi + num_groups : nullptr;
  }

  double* OutgoingPsi(std::size_t f, std::size_t fi, std::size_t n) const
  {
    return outgoing[f] + fi * face_node_stride + n * direction_stride;
  }

  double* OutgoingSlope(std::size_t f, std::size_t fi, std::size_t n) const
  {
    return OutgoingPsi(f, fi, n) + num_groups;
  }
};

} // namespace

CBCCSDASweepChunk::CBCCSDASweepChunk(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
  : CSDASweepChunk(problem, groupset),
    cell_data_(problem.GetAAHCellSweepData()),
    outflow_bank_(problem.GetOutflowBank())
{
}

void
CBCCSDASweepChunk::SetAngleSet(AngleSet& angle_set)
{
  fluds_ = &dynamic_cast<CBC_FLUDS&>(angle_set.GetFLUDS());
  async_comm_ = &dynamic_cast<CBC_AsynchronousCommunicator&>(*angle_set.GetCommunicator());
}

void
CBCCSDASweepChunk::Sweep(AngleSet& angle_set)
{
  const auto& cell = *cell_;
  const auto context = GetCBCCellContext(groupset_, cell, cell_data_, angle_set);
  PrepareOutgoingFaces(workspace_,
                       *fluds_,
                       cell,
                       context.faces,
                       fluds_->GetFaceNodeStride(),
                       context.face_orientations,
                       outflow_bank_,
                       cell_outflow_views_[cell.local_id],
                       groupset_.first_group);

  incoming_faces_.assign(context.faces.size(), {});
  for (std::size_t f = 0; f < context.faces.size(); ++f)
    if (context.face_orientations[f] == FaceOrientation::INCOMING)
      incoming_faces_[f] = GetCBCIncomingFace(
        *fluds_, cell.local_id, static_cast<unsigned int>(f), context.faces[f], 0);

  CBCCSDAFaceValues face_values{incoming_faces_,
                                workspace_.outgoing_psi_by_face,
                                groupset_.GetNumGroups(),
                                fluds_->GetDirectionStride(),
                                fluds_->GetFaceNodeStride()};
  SweepCell(angle_set, cell, face_values);

  QueueNonlocalOutgoingPsi(workspace_, *async_comm_);
}

} // namespace opensn
