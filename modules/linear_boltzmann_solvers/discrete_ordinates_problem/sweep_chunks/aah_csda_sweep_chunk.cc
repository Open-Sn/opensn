// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aah_csda_sweep_chunk.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep/fluds/aah_fluds.h"
#include "caliper/cali.h"
#include <cstddef>
#include <span>
#include <vector>

namespace opensn
{

namespace
{

/**
 * Interior face values of one cell in an AAH FLUDS.
 *
 * AAH numbers the interior faces of an angle set in sweep order. Local faces are numbered within
 * their cell, and nonlocal faces over the whole sweep. BeginCell must therefore visit the cells in
 * sweep order.
 */
class AAHCSDAFaceValues
{
public:
  explicit AAHCSDAFaceValues(AAH_FLUDS& fluds) : fluds_(fluds) {}

  void BeginCell(const Cell& cell,
                 const CellLBSView& cell_transport_view,
                 std::span<const FaceOrientation> face_orientations,
                 std::size_t spls_index)
  {
    spls_index_ = spls_index;
    faces_.assign(cell.faces.size(), {});
    int in_face_counter = -1;
    int out_face_counter = -1;
    for (std::size_t f = 0; f < cell.faces.size(); ++f)
    {
      const bool is_local = cell_transport_view.IsFaceLocal(static_cast<int>(f));
      const bool is_nonlocal = not is_local and cell.faces[f].has_neighbor;
      if (face_orientations[f] == FaceOrientation::INCOMING)
      {
        if (is_local)
          faces_[f] = {true, ++in_face_counter};
        else if (is_nonlocal)
          faces_[f] = {false, ++preloc_face_counter_};
      }
      else if (face_orientations[f] == FaceOrientation::OUTGOING)
      {
        // The local counter includes every outgoing face.
        ++out_face_counter;
        if (is_local)
          faces_[f] = {true, out_face_counter};
        else if (is_nonlocal)
          faces_[f] = {false, ++deploc_face_counter_};
      }
    }
  }

  const double* IncomingPsi(std::size_t f, std::size_t fj, std::size_t n)
  {
    const auto& [is_local, counter] = faces_[f];
    return is_local ? fluds_.UpwindPsi(spls_index_, counter, fj, 0, n)
                    : fluds_.NLUpwindPsi(counter, fj, 0, n);
  }

  const double* IncomingSlope(std::size_t f, std::size_t n)
  {
    const auto& [is_local, counter] = faces_[f];
    return is_local ? fluds_.UpwindPsiE(spls_index_, counter, 0, 0, n)
                    : fluds_.NLUpwindPsiE(counter, 0, 0, n);
  }

  double* OutgoingPsi(std::size_t f, std::size_t fi, std::size_t n)
  {
    const auto& [is_local, counter] = faces_[f];
    return is_local ? fluds_.OutgoingPsi(spls_index_, counter, fi, n)
                    : fluds_.NLOutgoingPsi(counter, fi, n);
  }

  double* OutgoingSlope(std::size_t f, std::size_t fi, std::size_t n)
  {
    const auto& [is_local, counter] = faces_[f];
    return is_local ? fluds_.OutgoingPsiE(spls_index_, counter, fi, n)
                    : fluds_.NLOutgoingPsiE(counter, fi, n);
  }

private:
  struct Face
  {
    bool is_local = false;
    int counter = -1;
  };

  AAH_FLUDS& fluds_;
  std::size_t spls_index_ = 0;
  std::vector<Face> faces_;
  int preloc_face_counter_ = -1;
  int deploc_face_counter_ = -1;
};

} // namespace

void
AAHCSDASweepChunk::Sweep(AngleSet& angle_set)
{
  CALI_CXX_MARK_SCOPE("AAHCSDASweepChunk::Sweep");

  AAHCSDAFaceValues face_values(dynamic_cast<AAH_FLUDS&>(angle_set.GetFLUDS()));
  const auto& spds = angle_set.GetSPDS();
  const auto& spls = spds.GetLocalSubgrid();
  for (std::size_t spls_index = 0; spls_index < spls.size(); ++spls_index)
  {
    const auto cell_local_id = spls[spls_index];
    const auto& cell = grid_->GetLocalCell(cell_local_id);
    face_values.BeginCell(cell,
                          cell_transport_views_[cell_local_id],
                          spds.GetCellFaceOrientations()[cell_local_id],
                          spls_index);
    SweepCell(angle_set, cell, face_values);
  }
}

} // namespace opensn
