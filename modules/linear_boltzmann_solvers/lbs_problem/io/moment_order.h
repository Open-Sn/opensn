// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "framework/logging/log.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include "framework/utils/hdf_utils.h"
#include <algorithm>
#include <cstdint>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

namespace opensn::detail
{

// HDF5 moment vectors are stored in [node][moment][group] order. The moment
// number itself is local to the angular rule, even for a fully resolved P1 set.
inline std::vector<std::int64_t>
MomentHarmonics(const LBSProblem& problem)
{
  const auto count = problem.GetNumMoments();
  if (count == 1)
    return {0, 0};

  const auto& groupsets = problem.GetGroupsets();
  const auto first = std::find_if(
    groupsets.begin(), groupsets.end(), [](const auto& gs) { return gs.quadrature != nullptr; });
  OpenSnLogicalErrorIf(first == groupsets.end(), "Missing quadrature for flux moments.");
  const auto& map = first->quadrature->GetMomentToHarmonicsIndexMap();
  OpenSnLogicalErrorIf(map.size() != count,
                       "The number of harmonic labels does not match the moment count.");

  std::vector<std::int64_t> labels;
  labels.reserve(2 * map.size());
  for (const auto& h : map)
  {
    labels.push_back(h.ell);
    labels.push_back(h.m);
  }
  return labels;
}

/// Return the local moment index for each moment in the file. No solver state is changed.
inline std::vector<unsigned int>
ReadMomentOrder(hid_t file,
                const LBSProblem& problem,
                const std::string& name,
                bool warn_if_missing = true)
{
  const auto count = problem.GetNumMoments();
  std::vector<unsigned int> order(count);
  const auto exists = H5Lexists(file, "moment_harmonics", H5P_DEFAULT);
  OpenSnInvalidArgumentIf(exists < 0, "Failed to check the moment labels in " + name + ".");
  std::iota(order.begin(), order.end(), 0U);
  if (exists == 0)
  {
    if (warn_if_missing and count > 1)
      log.Log0Warning() << name
                        << " has no harmonic labels. Assuming the writer and reader "
                           "use the same moment order.";
    return order;
  }

  const auto labels = MomentHarmonics(problem);
  std::uint64_t size = 0;
  std::vector<std::int64_t> stored;
  OpenSnInvalidArgumentIf(not H5GetDataset1DSize(file, "moment_harmonics", size) or
                            size != labels.size() or
                            not H5ReadDataset1D(file, "moment_harmonics", stored),
                          "Invalid moment labels in " + name + ".");
  if (std::equal(labels.begin(), labels.end(), stored.begin(), stored.end()))
    return order;

  std::map<std::pair<std::int64_t, std::int64_t>, unsigned int> indices;
  for (size_t i = 0; i < count; ++i)
    indices.emplace(std::make_pair(labels[2 * i], labels[2 * i + 1]), i);
  OpenSnLogicalErrorIf(indices.size() != count,
                       "The moment labels of this problem are not unique, so the moments of " +
                         name + " cannot be matched to them.");
  for (size_t i = 0; i < count; ++i)
  {
    const auto it = indices.find({stored[2 * i], stored[2 * i + 1]});
    OpenSnInvalidArgumentIf(it == indices.end(),
                            "Duplicate or incompatible moment labels in " + name + ".");
    order[i] = it->second;
    indices.erase(it);
  }
  return order;
}

} // namespace opensn::detail
