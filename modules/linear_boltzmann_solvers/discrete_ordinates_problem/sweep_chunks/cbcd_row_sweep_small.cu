// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/gpu_kernel/cbcd_fused_main.h"

namespace opensn::gpu_kernel
{

template CBCDRangeKernel SelectCBCDRangeKernel<0>(unsigned int);
template CBCDRangeKernel SelectCBCDRangeKernel<0, true>(unsigned int);

} // namespace opensn::gpu_kernel
