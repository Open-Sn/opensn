#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Writes particle_types_mgxs.h5, an OpenMC MGXS library for transport_1d_particle_types_species.py.

Two isotropic two-group sets at 294 K with the data of the coupled neutron-photon slab of
transport_1d_particle_types_native_xs.py: total (1.0, 0.1) and the transfers 0 -> 0 of 0.5,
0 -> 1 of 0.3 and 1 -> 1 of 0.02.
  h2                 not fissionable;
  h2_photon_fission  fissionable, with fission (0.1, 0.05), nu-fission (0.25, 0.125), chi (1, 0):
                     fission in group 1, which the test declares a photon group.
Every scattering pair is stored, so the photon-to-neutron pair is an explicit zero. The data are
in SETS. Regenerate with `python3 make_particle_types_mgxs.py` (needs h5py).
"""

import os

TOTAL = [1.0, 0.1]
# (from-group, to-group, value)
TRANSFERS = [(0, 0, 0.5), (0, 1, 0.3), (1, 1, 0.02)]
SETS = {
    "h2": None,
    "h2_photon_fission": {"fission": [0.1, 0.05], "nu-fission": [0.25, 0.125], "chi": [1.0, 0.0]},
}


def main():
    import h5py
    import numpy as np

    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "particle_types_mgxs.h5")
    num_groups = len(TOTAL)
    with h5py.File(path, "w") as f:
        f.attrs["filetype"] = np.bytes_("mgxs")
        f.attrs["version"] = np.array([1, 0])
        f.attrs["energy_groups"] = np.int64(num_groups)
        f.attrs["delayed_groups"] = np.int64(0)

        for name, fission in SETS.items():
            group = f.create_group(name)
            group.attrs["fissionable"] = fission is not None
            group.attrs["order"] = np.int64(0)
            group.attrs["representation"] = np.bytes_("isotropic")
            group.attrs["scatter_format"] = np.bytes_("legendre")
            group.attrs["scatter_shape"] = np.bytes_("[G][G'][Order]")

            xs = group.create_group("294K")
            xs.create_dataset("total", data=np.array(TOTAL))
            if fission is not None:
                for key, values in fission.items():
                    xs.create_dataset(key, data=np.array(values))

            # OpenMC scatter data: for each incoming group, the outgoing groups g_min..g_max
            # (1-based)
            scatter = np.zeros((num_groups, num_groups))
            for gf, gt, v in TRANSFERS:
                scatter[gf, gt] = v
            scatter_data = xs.create_group("scatter_data")
            scatter_data.create_dataset("g_min", data=np.ones(num_groups, dtype=np.int32))
            scatter_data.create_dataset("g_max",
                                        data=np.full(num_groups, num_groups, dtype=np.int32))
            scatter_data.create_dataset("scatter_matrix", data=scatter.flatten())


if __name__ == "__main__":
    main()
