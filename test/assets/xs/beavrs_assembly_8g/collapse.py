#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""
Collapse the 361-group BEAVRS assembly library to 8 groups, writing OpenSn mat<N>.xs files.

usage: collapse.py mgxs.h5 OUTDIR

`mgxs.h5` is an OpenMC multigroup library of the 3D quarter assembly (361 groups, P3, 566 K) that
internal scripts generated from the BEAVRS model. There is no formal validation package. The library
is checked against the sha256 digest below. The coarse group edges are 0.1, 0.3, 0.625, 1, 4, 5530
and 821000 eV. Groups 4 to 7, below 4 eV, upscatter up to 21 % of what a group scatters out. Groups
0 to 3 receive at most 2 % of it.

Every material is collapsed with one weighting spectrum: the infinite-medium flux of the
area-weighted mixture of the assembly midplane (z = 225 cm) in `../../mesh/beavrs_assembly`,
(Sigma_t - S0^T) phi = chi of the fuel. The P0 and P1 transfer moments are weighted by the same
scalar spectrum. This is not a physical lattice collapse. The tests that use the library compare
iterative methods on the same discretization, which needs only a realistic structure: thermal
upscatter, a heterogeneous lattice and fuel with a fission spectrum.
"""

import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import h5py
import numpy as np

LIBRARY_SHA256 = "0adf0fa8bbb497b33f10532d013fa8e1fec19a1dbbd3e244f7525160bbabeb15"
EDGES_EV = [0.1, 0.3, 0.625, 1.0, 4.0, 5.53e3, 8.21e5]
MIDPLANE_CM = 225.0
MOMENTS = 2
FIXTURE = Path(__file__).resolve().parent / "../../mesh/beavrs_assembly"


def polygon_areas(vtu):
    """Areas and BlockIDs of the polygons of a planar ASCII VTU."""
    piece = ET.parse(vtu).getroot().find("./UnstructuredGrid/Piece")
    points = np.array(piece.find("Points/DataArray").text.split(), dtype=float).reshape(-1, 3)
    connectivity = np.array(piece.find("Cells/DataArray[@Name='connectivity']").text.split(),
                            dtype=int)
    offsets = np.array(piece.find("Cells/DataArray[@Name='offsets']").text.split(), dtype=int)
    blocks = np.array(piece.find("CellData/DataArray[@Name='BlockID']").text.split(), dtype=int)
    areas = []
    for begin, end in zip(np.concatenate(([0], offsets[:-1])), offsets):
        x, y = points[connectivity[begin:end], 0], points[connectivity[begin:end], 1]
        areas.append(0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))
    return np.array(areas), blocks


def midplane_fractions():
    """Area fraction of each material at the midplane, keyed by material ID."""
    fixture = json.loads((FIXTURE / "assembly_quarter.json").read_text())
    areas, blocks = polygon_areas(FIXTURE / "assembly_quarter.vtu")
    stacks = fixture["column_stacks"]
    # Every polygon needs one column class that the stacks list, or its area would be dropped.
    if len(blocks) != len(areas) or blocks.min() < 0 or blocks.max() >= len(stacks):
        raise ValueError("the fixture mesh BlockIDs do not match its column classes")
    fractions = {}
    for c, runs in enumerate(stacks):
        material = [m for bottom, m in runs if bottom <= MIDPLANE_CM][-1]
        fractions[material] = fractions.get(material, 0.0) + areas[blocks == c].sum()
    total = sum(fractions.values())
    return {m: a / total for m, a in fractions.items()}


def load(library, name, groups):
    data = library[name]["566K"]
    scatter = data["scatter_data"]
    g_min, g_max = scatter["g_min"][:], scatter["g_max"][:]
    values = scatter["scatter_matrix"][:]
    order = int(library[name].attrs["order"]) + 1
    transfer = np.zeros((order, groups, groups))  # [moment, from, to]
    i = 0
    for g in range(groups):
        for gp in range(g_min[g] - 1, g_max[g]):
            transfer[:, g, gp] = values[i:i + order]
            i += order
    zero = np.zeros(groups)
    fissionable = bool(library[name].attrs["fissionable"])
    return dict(total=data["total"][:], transfer=transfer, fissionable=fissionable,
                fission=data["fission"][:] if fissionable else zero,
                nu_fission=data["nu-fission"][:] if fissionable else zero,
                chi=data["chi"][:] if fissionable else zero)


def main(library_path, out_dir):
    if hashlib.sha256(Path(library_path).read_bytes()).hexdigest() != LIBRARY_SHA256:
        raise ValueError(f"{library_path} is not the expected BEAVRS assembly library")
    library = h5py.File(library_path, "r")
    groups = int(library.attrs["energy_groups"])
    upper = np.array(library.attrs["group structure"])[::-1][:-1]  # group 0 is the fastest
    coarse = np.array([sum(upper[g] <= e for e in EDGES_EV) for g in range(groups)])
    num_coarse = coarse.max() + 1
    materials = {int(name[3:]): load(library, name, groups) for name in library.keys()}

    fractions = midplane_fractions()
    mixture_total = sum(f * materials[m]["total"] for m, f in fractions.items())
    mixture_s0 = sum(f * materials[m]["transfer"][0] for m, f in fractions.items())
    phi = np.linalg.solve(np.diag(mixture_total) - mixture_s0.T, materials[10]["chi"])
    if np.any(phi <= 0.0):
        raise ValueError("the weighting spectrum is not positive")

    def collapse(values):
        return [float((values * phi)[coarse == c].sum() / phi[coarse == c].sum())
                for c in range(num_coarse)]

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for m, xs in sorted(materials.items()):
        lines = [f"NUM_GROUPS {num_coarse}", f"NUM_MOMENTS {MOMENTS}", "", "SIGMA_T_BEGIN"]
        lines += [f"{c} {v:.12e}" for c, v in enumerate(collapse(xs["total"]))]
        lines += ["SIGMA_T_END", ""]
        if xs["fissionable"]:
            sigma_f = collapse(xs["fission"])
            nu = [n / f for n, f in zip(collapse(xs["nu_fission"]), sigma_f)]
            chi = [float(xs["chi"][coarse == c].sum()) for c in range(num_coarse)]
            lines += ["SIGMA_F_BEGIN"] + [f"{c} {v:.12e}" for c, v in enumerate(sigma_f)]
            lines += ["SIGMA_F_END", "", "NU_BEGIN"]
            lines += [f"{c} {v:.12e}" for c, v in enumerate(nu)] + ["NU_END", "", "CHI_BEGIN"]
            lines += [f"{c} {v / sum(chi):.12e}" for c, v in enumerate(chi)] + ["CHI_END", ""]
        lines.append("TRANSFER_MOMENTS_BEGIN")
        for moment in range(MOMENTS):
            for a in range(num_coarse):
                for b in range(num_coarse):
                    rows = xs["transfer"][moment][np.ix_(coarse == a, coarse == b)].sum(axis=1)
                    value = (rows * phi[coarse == a]).sum() / phi[coarse == a].sum()
                    if value != 0.0:
                        lines.append(f"M_GFROM_GTO_VAL {moment} {a} {b} {value:.12e}")
        lines.append("TRANSFER_MOMENTS_END")
        (out_dir / f"mat{m}.xs").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
