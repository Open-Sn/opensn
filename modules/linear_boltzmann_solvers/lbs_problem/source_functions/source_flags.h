// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/groupset_blocked_vector.h"
#include <functional>
#include <vector>
#include <cstddef>

namespace opensn
{

class LBSGroupset;

enum SourceType
{
  APPLY_FIXED_SOURCES = (1 << 0),
  APPLY_WGS_SCATTER_SOURCES = (1 << 1),
  APPLY_AGS_SCATTER_SOURCES = (1 << 2),
  APPLY_WGS_FISSION_SOURCES = (1 << 3),
  APPLY_AGS_FISSION_SOURCES = (1 << 4),
  SUPPRESS_WG_SCATTER = (1 << 5),
  ZERO_INCOMING_DELAYED_PSI = (1 << 6),
  APPLY_PREVIOUS_PRECURSOR_SOURCES = (1 << 7),
  /// The sources may be built on the GPU into the device copy of the source moments only, starting
  /// from the current values of the host destination block, which is left stale. Set only by
  /// callers whose destination is a scratch block that they discard after the sweep.
  BUILD_SOURCE_MOMENTS_ON_DEVICE = (1 << 8),
  /// With BUILD_SOURCE_MOMENTS_ON_DEVICE, the destination block is zero, so the GPU does not need
  /// its host values.
  ZERO_SOURCE_DESTINATION = (1 << 9)
};

/**
 * Shared source flags and callbacks.
 *
 * Although the concrete source-function implementations now live under the
 * discrete ordinates problem, the source flag set and callback function
 * signature  remain shared because `LBSProblem` still owns the active
 * source-function interface.
 */
struct SourceFlags
{
  SourceFlags() : flags_(0) {}
  /// SourceFlags is a combination of `SourceType`s
  SourceFlags(SourceType type) : flags_(type) {}

  SourceFlags& operator|=(SourceType type)
  {
    flags_ |= type;
    return *this;
  }

  SourceFlags& operator|=(const SourceFlags& src)
  {
    flags_ |= src.flags_;
    return *this;
  }

  bool Empty() const { return flags_ == 0; }

  void Unset(SourceType type) { flags_ &= ~type; }

  bool operator&(const SourceType& type) const { return flags_ & type; }

private:
  int flags_;
};

inline SourceFlags
operator|(SourceFlags s1, SourceFlags s2)
{
  SourceFlags src = s1;
  src |= s2;
  return src;
}

inline SourceFlags
operator|(SourceType f1, SourceType f2)
{
  SourceFlags src;
  src |= f1;
  src |= f2;
  return src;
}

/**
 * Adds the sources selected by `source_flags` for the groups of `groupset` to their block of `q`.
 * `q` and `phi` are flux-moment vectors given by groupset block; `phi` may be read in every block.
 */
using SetSourceFunction = std::function<void(const LBSGroupset& groupset,
                                             const GroupsetBlockedSpan<double>& q,
                                             const GroupsetBlockedSpan<const double>& phi,
                                             const SourceFlags source_flags)>;

} // namespace opensn
