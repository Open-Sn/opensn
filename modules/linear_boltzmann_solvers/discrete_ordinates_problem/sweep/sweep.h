// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include <vector>
#include <set>
#include <memory>
#include <cstdint>
#include <string>

namespace opensn
{

class Cell;
class SPDS;
class Mesh;

inline constexpr double FACE_ORIENTATION_TOLERANCE = 1.0e-12;

enum class FaceOrientation : short
{
  PARALLEL = -1,
  INCOMING = 0,
  OUTGOING = 1
};

/**
 * Classify a face from the direction projected onto its outward unit normal.
 *
 * \param projection Dot product of the unit direction and the unit normal.
 * \return The face orientation. Projections within the face tolerance are parallel.
 */
constexpr FaceOrientation
ClassifyFaceOrientation(double projection)
{
  if (projection > FACE_ORIENTATION_TOLERANCE)
    return FaceOrientation::OUTGOING;
  if (projection < -FACE_ORIENTATION_TOLERANCE)
    return FaceOrientation::INCOMING;
  return FaceOrientation::PARALLEL;
}

enum class SweepKind
{
  AAH,
  CBC
};

/// Parses the `sweep_type` input parameter into a SweepKind.
SweepKind ParseSweepKind(const std::string& sweep_type, const std::string& problem_name);

enum class AngleSetStatus
{
  NOT_FINISHED = 0,
  FINISHED = 1,
  RECEIVING = 2,
  READY_TO_EXECUTE = 3,
  EXECUTE = 4, ///< READY_TO_EXECUTE + one enum ordinal for dispatch.
  NO_EXEC_IF_READY = 5,
  MESSAGES_SENT = 6,
  MESSAGES_PENDING = 7,
  EXECUTED_CELLS = 8 ///< Ran one or more ready cells and still has work or sends pending.
};

struct Task
{
  unsigned int num_dependencies;
  std::vector<std::uint32_t> successors;
  uint64_t reference_id;
  const Cell* cell_ptr;
  bool completed = false;
};

/// Print a sweep ordering to file.
void PrintSweepOrdering(SPDS* sweep_order, std::shared_ptr<Mesh> vol_continuum);

} // namespace opensn
