// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/psi_storage/cpu_psi_local_storage.h"
#include "framework/utils/error.h"
#include <algorithm>

namespace opensn
{

void
CpuPsiLocalStorage::Allocate(std::size_t groupset_id)
{
  if (IsAllocated(groupset_id))
    return;
  data_.at(groupset_id).assign(Size(groupset_id), 0.0);
  allocated_.at(groupset_id) = true;
}

void
CpuPsiLocalStorage::Release(std::size_t groupset_id)
{
  if (groupset_id >= data_.size())
    return;
  std::vector<double>().swap(data_[groupset_id]);
  allocated_[groupset_id] = false;
}

void
CpuPsiLocalStorage::Zero(std::size_t groupset_id)
{
  if (IsAllocated(groupset_id))
    std::fill(data_[groupset_id].begin(), data_[groupset_id].end(), 0.0);
}

void
CpuPsiLocalStorage::ResizeGroupsets(std::size_t num_groupsets)
{
  for (std::size_t gs = num_groupsets; gs < data_.size(); ++gs)
    Release(gs);
  data_.resize(num_groupsets);
  allocated_.resize(num_groupsets, false);
}

bool
CpuPsiLocalStorage::HasSameLayoutAs(const PsiLocalStorage& other) const
{
  return dynamic_cast<const CpuPsiLocalStorage*>(&other) != nullptr;
}

CpuPsiLocalStorage&
AsCpuPsiLocalStorage(PsiLocalStorage& psi)
{
  auto* cpu_psi = dynamic_cast<CpuPsiLocalStorage*>(&psi);
  OpenSnInternalErrorIf(cpu_psi == nullptr,
                        "Angular-flux storage: Host sweeps require CPU angular-flux storage.");
  return *cpu_psi;
}

const CpuPsiLocalStorage&
AsCpuPsiLocalStorage(const PsiLocalStorage& psi)
{
  const auto* cpu_psi = dynamic_cast<const CpuPsiLocalStorage*>(&psi);
  OpenSnInternalErrorIf(cpu_psi == nullptr,
                        "Angular-flux storage: Host sweeps require CPU angular-flux storage.");
  return *cpu_psi;
}

} // namespace opensn
