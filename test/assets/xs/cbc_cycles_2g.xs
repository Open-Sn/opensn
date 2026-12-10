# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
# Synthetic closed nonfissile material, cross sections in inverse length.
NUM_GROUPS 2
NUM_MOMENTS 1
INV_VELOCITY_BEGIN
0 1.0
1 2.0
INV_VELOCITY_END
SIGMA_T_BEGIN
0 1.0
1 1.5
SIGMA_T_END
TRANSFER_MOMENTS_BEGIN
M_GFROM_GTO_VAL 0 0 0 0.2
M_GFROM_GTO_VAL 0 0 1 0.2
M_GFROM_GTO_VAL 0 1 0 0.1
M_GFROM_GTO_VAL 0 1 1 0.3
TRANSFER_MOMENTS_END
