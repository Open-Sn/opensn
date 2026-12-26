#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Uncollided production and outflow rates by group written by a problem whose every cell is ray
traced with the material-hull ray tracer, on any number of ranks.

The box [0, 2]^3 of 4 x 4 x 4 hexahedra, vacuum on every face, holds the two-group data of
uncollided_particle_types.py (a neutron group of sigma_t = 1 and a photon group of
sigma_t = 0.1, typed by PARTICLE_TYPES). Three problems are generated, each with its own file:
  PT  a point source (1, 0.4) at P = (0.83, 1.17, 0.94). On several ranks the conservation
      correction splits the two groups between two correcting ranks, so the rank that corrects
      the photon group books its outflow to entry 1 of the vector by group.
  RAW the same source with conservation_correction = False: each rank keeps the ray-traced flux of
      its cells and books their ray-traced leakage through the boundary by group.
  VOL a volumetric source of density (1, 0.3) in the cube [0.5, 1.5]^3 (block 1), projected
      cell by cell on the rank that owns the cell.
On several ranks each rank holds its share of the rates by group, which FinalizeBalance sums
over the ranks before writing them. For every group of every problem, a one-group problem with
that group's total cross section and strengths writes a one-group file; uncollided groups do not
couple, so its outflow is the outflow of that group in the two-group file.

The script prints, from the files:
  RBG_LAYOUT: 1 when every file holds "production by group" and "out-flow by group" with one
    entry per group.
  RBG_PRODUCTION_MAX_ERR: the largest relative error of the production of a group against the
    strength of the point source in that group, or the source density times the volume of the
    cube, 1.
  RBG_SUM_MAX_ERR: the largest relative error of the sum over the groups of each rate, added in
    group order as a reader of the file adds them, against the attribute "production" or
    "out-flow" of the same file, over every file. The writer derives each total as that sum after
    summing the rates by group over the ranks, so the error is exactly 0 on any number of ranks.
  RBG_ONE_GROUP_MAX_ERR: the largest relative error of the production and the outflow of a
    group against the attributes "production" and "out-flow" of the one-group file of that
    group.
  RBG_EXACT_OUTFLOW_MAX_ERR: the largest relative error of the outflow of a group against the
    exact uncollided outflow of the box: the source strength in the group times the escape
    probability int_faces exp(-sigma_t r) n . (x - p) / (4 pi r^3) dA, averaged over the cube for
    VOL. The values below were computed independently by Gauss-Legendre quadrature on panels,
    converged to 1e-11, and checked against scipy's dblquad for the point source. The flux of
    the volumetric source is not corrected for conservation and carries the error of its
    angular quadrature, about 1e-3 with the directions used here, so this check is the loosest.
  RBG_CORRECTED_BALANCE_MAX: the largest |S_g - outflow_g - sigma_t,g Phi_g| / S_g over the groups
    of PT, with Phi_g the integral of the flux in the file over the box. The correction gives every
    cell its balance, so it is rounding, 1e-15; without the correction it is 2.5e-5.
  RBG_UNCORRECTED_FLUX_RMS: the root mean square, over the 37 cells that do not touch the cell of
    the source, of the relative error of the neutron flux integral of RAW against the integral of
    exp(-r) / (4 pi r^2) over the cell, computed here. The projected flux carries only the error of
    the quadrature points in the cell, 1.4e-5. The correction also moves the errors of the leakage
    through the faces into the flux, which makes it 7.5e-5 (the value of PT, printed), above the
    bound of 3e-5, so the check fails if the correction is on.
The rates do not depend on the number of ranks, so the same bounds hold on 1, 2 and 4 ranks.
"""

import math
import os
import sys

import h5py
import numpy as np
from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import UncollidedProblem, UncollidedSolver
from pyopensn.source import PointSource, VolumetricSource
from pyopensn.xs import MultiGroupXS

SIGMA_T = (1.0, 0.1)
H2_TEXT = """NUM_GROUPS 2
NUM_MOMENTS 1
PARTICLE_TYPES_BEGIN
0 neutron
1 photon
PARTICLE_TYPES_END
SIGMA_T_BEGIN
0 1.0
1 0.1
SIGMA_T_END
TRANSFER_MOMENTS_BEGIN
M_GFROM_GTO_VAL 0 0 0 0.5
M_GFROM_GTO_VAL 0 0 1 0.3
M_GFROM_GTO_VAL 0 1 1 0.02
TRANSFER_MOMENTS_END
"""

P = (0.83, 1.17, 0.94)
CELL = 0.5  # cell width
# name: (point source strengths, volumetric source densities), by group
CASES = {
    "PT": ((1.0, 0.4), None),
    "RAW": ((1.0, 0.4), None),
    "VOL": (None, (1.0, 0.3)),
}
SOURCE_VOLUME = 1.0
# Escape probability of the box for each group: of a source at P, and averaged over the cube.
ESCAPE = {
    "PT": (0.30649675473013366, 0.8867355635471963),
    "RAW": (0.30649675473013366, 0.8867355635471963),
    "VOL": (0.33374042829020434, 0.8918229103520008),
}


def make_mesh():
    nodes = [CELL * i for i in range(5)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=0.5, xmax=1.5, ymin=0.5, ymax=1.5, zmin=0.5, zmax=1.5), 1, True
    )
    grid.SetOrthogonalBoundaries()
    return grid


def two_group_xs():
    # Each rank reads its own copy of the file.
    path = f"uncollided_rates_by_group_parallel_h2_np{size}_r{rank}.xs"
    with open(path, "w") as f:
        f.write(H2_TEXT)
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def one_group_xs(group):
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=SIGMA_T[group], c=0.0)
    return xs


def file_name(case, group=None):
    suffix = "" if group is None else f"_g{group}"
    return f"uncollided_rates_by_group_parallel_{case}{suffix}_np{size}.h5"


def flux_integrals(f, num_groups):
    """The flux integral of every cell and group and the lower corner of every cell. The flux is
    trilinear in a box, so its integral is the volume times the mean of the eight nodal values."""
    phi = f["0,0"][()].reshape(-1, 8, num_groups)
    corners = [f[f"nodes {axis}"][()].reshape(-1, 8).min(axis=1) for axis in "xyz"]
    return CELL ** 3 * phi.mean(axis=1), np.array(corners).T


def exact_flux_integral(corner):
    """The integral over a cell of the flux of a unit neutron source at P, by an 8-point Gauss
    rule in each direction, for a cell that does not touch the cell of the source."""
    points, weights = np.polynomial.legendre.leggauss(8)
    axes = [low + 0.5 * CELL * (1.0 + points) - p for low, p in zip(corner, P)]
    x, y, z = np.meshgrid(*axes, indexing="ij")
    r = np.sqrt(x * x + y * y + z * z)
    values = np.exp(-SIGMA_T[0] * r) / (4.0 * math.pi * r * r)
    return float(np.einsum("i,j,k,ijk", weights, weights, weights, values)) * (0.5 * CELL) ** 3


def far_flux_rms(rates):
    """The RMS relative error of the neutron flux integrals of the cells that do not touch the
    cell of the source, against the exact integrals, and the number of these cells."""
    errors = []
    for integrals, corner in zip(rates["flux"], rates["corners"]):
        distance = max(abs(round(low / CELL) - math.floor(p / CELL)) for low, p in zip(corner, P))
        if distance > 1:
            errors.append(err(integrals[0], CASES["RAW"][0][0] * exact_flux_integral(corner)))
    return math.sqrt(sum(e * e for e in errors) / len(errors)), len(errors)


def generate(grid, case, group=None):
    """Writes the file of a case, two-group or of one group, and returns its rates and flux."""
    point, density = CASES[case]
    if group is None:
        xs, num_groups, pick = two_group_xs(), 2, list
    else:
        xs, num_groups = one_group_xs(group), 1

        def pick(values):
            return [values[group]]
    name = file_name(case, group)
    if rank == 0 and os.path.exists(name):
        os.remove(name)
    MPI.COMM_WORLD.barrier()
    params = {
        "mesh": grid,
        "num_groups": num_groups,
        "groupsets": [{"groups_from_to": [0, num_groups - 1]}],
        "xs_map": [{"block_ids": [0, 1], "xs": xs}],
        "method": "ray_trace",
        "ray_tracer": "material_hull",
        "exact_near_source_leakage": True,
        "scattering_order": 0,
        "conservation_correction": case != "RAW",
    }
    if point is not None:
        params["point_sources"] = [PointSource(location=list(P), strength=pick(point))]
    if density is not None:
        params["volumetric_sources"] = [
            VolumetricSource(block_ids=[1], group_strength=pick(density))
        ]
        # Fewer directions than the default keep the test short.
        params["volumetric_source_directions"] = [12, 24, 8, 16]
    solver = UncollidedSolver(problem=UncollidedProblem(**params), file_name=name)
    solver.Initialize()
    solver.Execute()
    MPI.COMM_WORLD.barrier()
    # Rank 0 alone reads the file; a failure there is raised on every rank, so that no rank waits
    # in the barrier of the next file for a rank that failed.
    rates = None
    error = None
    if rank == 0:
        try:
            with h5py.File(name, "r") as f:
                rates = {
                    "production": float(f.attrs["production"]),
                    "out-flow": float(f.attrs["out-flow"]),
                    "production by group": [float(v) for v in f["production by group"][()]]
                    if "production by group" in f else [],
                    "out-flow by group": [float(v) for v in f["out-flow by group"][()]]
                    if "out-flow by group" in f else [],
                }
                rates["flux"], rates["corners"] = flux_integrals(f, num_groups)
        except Exception as exc:  # broadcast below and raised on every rank
            error = f"rank 0 failed to read {name}: {exc!r}"
        finally:
            if os.path.exists(name):
                os.remove(name)
    error = MPI.COMM_WORLD.bcast(error, root=0)
    if error is not None:
        raise RuntimeError(error)
    return rates


def err(value, ref):
    """Relative error; NaN gives inf."""
    d = abs(value - ref) / abs(ref)
    return d if math.isfinite(d) else math.inf


if __name__ == "__main__":
    grid = make_mesh()
    files = {}
    for case in CASES:
        files[case] = generate(grid, case)
        for g in range(2):
            files[(case, g)] = generate(grid, case, g)

    if rank == 0:
        layout = all(
            len(rates["production by group"]) == len(rates["out-flow by group"])
            == (2 if isinstance(key, str) else 1)
            for key, rates in files.items()
        )
        production, sums, one_group, exact = [], [], [], []
        for key, rates in files.items():
            for total, by_group in (("production", "production by group"),
                                    ("out-flow", "out-flow by group")):
                in_group_order = 0.0
                for rate in rates[by_group]:
                    in_group_order += rate
                sums.append(err(in_group_order, rates[total]) if layout else math.inf)
        for case, (point, density) in CASES.items():
            rates = files[case]
            strengths = point if point is not None else [d * SOURCE_VOLUME for d in density]
            for g in range(2):
                if not layout:
                    production.append(math.inf)
                    one_group.append(math.inf)
                    exact.append(math.inf)
                    continue
                reference = files[(case, g)]
                production.append(err(rates["production by group"][g], strengths[g]))
                one_group.append(err(rates["production by group"][g], reference["production"]))
                one_group.append(err(rates["out-flow by group"][g], reference["out-flow"]))
                exact.append(err(rates["out-flow by group"][g], strengths[g] * ESCAPE[case][g]))
            print(f"RBG_CASE {case} production_by_group={rates['production by group']!r} "
                  f"out_flow_by_group={rates['out-flow by group']!r} "
                  f"production={rates['production']!r} out_flow={rates['out-flow']!r}")
            for g in range(2):
                reference = files[(case, g)]
                print(f"RBG_ONE_GROUP {case} g{g} production={reference['production']!r} "
                      f"out_flow={reference['out-flow']!r}")
        balance = [
            err(files["PT"]["out-flow by group"][g]
                + SIGMA_T[g] * files["PT"]["flux"][:, g].sum(), CASES["PT"][0][g])
            if layout else math.inf for g in range(2)]
        far, num_far = far_flux_rms(files["RAW"])
        print(f"RBG_FAR_FLUX_RMS cells={num_far} RAW={far!r} PT={far_flux_rms(files['PT'])[0]!r}")
        print(f"RBG_LAYOUT={int(layout)}")
        print(f"RBG_PRODUCTION_MAX_ERR={max(production):.6e}")
        print(f"RBG_SUM_MAX_ERR={max(sums):.6e}")
        print(f"RBG_ONE_GROUP_MAX_ERR={max(one_group):.6e}")
        print(f"RBG_EXACT_OUTFLOW_MAX_ERR={max(exact):.6e}")
        print(f"RBG_CORRECTED_BALANCE_MAX={max(balance):.6e}")
        print(f"RBG_UNCORRECTED_FLUX_RMS={far if num_far == 37 else math.inf:.6e}")
        sys.stdout.flush()
