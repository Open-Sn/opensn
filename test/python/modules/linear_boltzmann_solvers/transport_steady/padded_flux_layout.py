#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Flux-moment storage with pad entries between groupset blocks.

The flux-moment vectors store each groupset in one block, and every block starts on a SIMD-width
boundary. To align a block, pad entries come before it. A block has nodes x moments x (groups of
the groupset) entries, so a pad entry is necessary when that count is not a multiple of the SIMD
width. This problem has 17 groups in four groupsets of 1, 3, 5 and 8 groups, P1 scattering in 2D
(3 moments), and a 5 x 3 grid of PWLD cells on the unit square. One cell on the ymin boundary has
a fifth vertex at the midpoint of its boundary edge, so the mesh has 14 quadrilaterals and one
pentagon, with 61 nodes. On one rank the blocks have 183, 549, 915 and 1464 entries, so a pad
entry comes before each of the last three blocks for every SIMD width of 2 doubles (SSE2 or NEON)
or more. On two ranks the rank with the pentagon has an odd node count and thus pad entries.

The cross sections are written to padded_flux_layout_17g.xs by this input. They have downscatter
only, to the same group and to the next two groups, so the infinite-medium solution follows by
forward substitution:

  phi_g = (q_g + sum_{g' < g} sigma_s0(g' -> g) phi_g') / (sigma_t_g - sigma_s0(g -> g)).

Checks:
  PADDED_INFINITE_MAX_REL_ERR: all boundaries reflecting and a uniform source in groups 0 and 6.
    The discrete solution is then flat and isotropic, so at every node the scalar flux equals the
    infinite-medium value above and the P1 moments are zero. The largest error relative to the
    largest scalar flux.
  PADDED_INFINITE_REL_BALANCE: the particle balance of that solve, relative to the source. The
    cross sections are exact binary fractions of their totals, so the balance closes to the
    iteration error.
  PADDED_VS_ONE_GROUPSET_MAX_REL_DIFF: vacuum boundaries and a source in one corner. The flux
    with the four groupsets is compared with the flux with one groupset, which has no pad
    entries. The difference relative to the largest flux is of the size of the iteration error.
  PADDED_REL_BALANCE: the particle balance of the four-groupset solve with vacuum boundaries.
  RESTART_ROUND_TRIP_MAX_ABS_DIFF: the four-groupset problem writes a restart, and a new
    four-groupset problem reads it. The fluxes must be identical.
  RESTART_CROSS_LAYOUT_MAX_ABS_DIFF: a one-groupset problem reads that restart, and a
    four-groupset problem reads the restart of the one-groupset problem. A restart file does not
    depend on the groupsets, so the fluxes must be identical.
  FLUX_FILE_CROSS_LAYOUT_MAX_ABS_DIFF: the same exchange through WriteFluxMoments and
    ReadFluxMoments. The fluxes must be identical.
  PADDED_FLUX_CHECKSUM: a position-weighted sum of the vacuum-boundary flux, printed to 16
    digits, for comparison of builds with and without pad entries.

The inner and AGS tolerances are 1e-13 and the fluxes are of order one, so the errors, the
differences and the balances are about 1e-14 on the CPU. The tests accept 1e-10, which also
allows for the order of the atomic additions on a GPU. The restart and flux-file comparisons copy
values without arithmetic, so they must be exactly zero.

The input takes sweep_type ("AAH" or "CBC") and use_gpus (True or False).
"""

# The gold is the host AAH result with allow_cycles=True. AAH may lag at rank boundaries and CBC
# only at face cycles, so differences within the iteration tolerance are expected. The uniform
# infinite-medium solution gives a zero flux error target for each group.

import os
import sys

import numpy as np

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank
barrier = MPI.COMM_WORLD.Barrier

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.context import Log
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import FromFileMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

if "sweep_type" not in globals():
    sweep_type = "AAH"
if "use_gpus" not in globals():
    use_gpus = False

NUM_GROUPS = 17
NUM_MOMENTS = 3
FOUR_GROUPSETS = [(0, 0), (1, 3), (4, 8), (9, 16)]
ONE_GROUPSET = [(0, NUM_GROUPS - 1)]
XS_FILE = "padded_flux_layout_17g.xs"
MESH_FILE = "padded_flux_layout_pentagon.obj"
STEM = "padded_flux_layout_out/"
TOLERANCE = 1.0e-13


def cross_sections():
    """Total cross sections and the P0 and P1 transfer matrices, [from][to]. Every value is a
    binary fraction, so the absorption that OpenSn derives from them is exact."""
    sigma_t = np.array([1.0 + g / 16.0 for g in range(NUM_GROUPS)])
    s0 = np.zeros((NUM_GROUPS, NUM_GROUPS))
    s1 = np.zeros((NUM_GROUPS, NUM_GROUPS))
    for g in range(NUM_GROUPS):
        s0[g, g] = 0.375 * sigma_t[g]
        s1[g, g] = 0.125
        if g + 1 < NUM_GROUPS:
            s0[g, g + 1] = 0.25
            s1[g, g + 1] = 0.0625
        if g + 2 < NUM_GROUPS:
            s0[g, g + 2] = 0.125
    return sigma_t, s0, s1


def write_cross_sections():
    sigma_t, s0, s1 = cross_sections()
    if rank == 0:
        lines = [f"NUM_GROUPS {NUM_GROUPS}", "NUM_MOMENTS 2", "SIGMA_T_BEGIN"]
        lines += [f"{g} {float(sigma_t[g])!r}" for g in range(NUM_GROUPS)]
        lines += ["SIGMA_T_END", "TRANSFER_MOMENTS_BEGIN"]
        for m, matrix in enumerate((s0, s1)):
            for g_from in range(NUM_GROUPS):
                for g_to in range(NUM_GROUPS):
                    if matrix[g_from, g_to] != 0.0:
                        lines.append(f"M_GFROM_GTO_VAL {m} {g_from} {g_to} "
                                     f"{float(matrix[g_from, g_to])!r}")
        lines.append("TRANSFER_MOMENTS_END")
        with open(XS_FILE, "w") as f:
            f.write("\n".join(lines) + "\n")
        write_mesh()
        os.makedirs(STEM, exist_ok=True)
    barrier()


def infinite_medium_flux(q):
    sigma_t, s0, _ = cross_sections()
    phi = np.zeros(NUM_GROUPS)
    for g in range(NUM_GROUPS):
        phi[g] = (q[g] + s0[:g, g] @ phi[:g]) / (sigma_t[g] - s0[g, g])
    return phi


def write_mesh():
    """A 5 x 3 grid on the unit square. Cell (2, 0) has a fifth vertex at the midpoint of its
    ymin edge, which is a boundary edge, so no other cell has that vertex. The vertices of each
    cell go counterclockwise."""
    xs = [i / 5.0 for i in range(6)]
    ys = [j / 3.0 for j in range(4)]
    vertices = [(x, y) for y in ys for x in xs]
    midpoint = len(vertices)
    vertices.append((0.5 * (xs[2] + xs[3]), 0.0))
    faces = []
    for j in range(3):
        for i in range(5):
            v0 = j * 6 + i
            cell = [v0, v0 + 1, v0 + 7, v0 + 6]
            if (i, j) == (2, 0):
                cell.insert(1, midpoint)
            faces.append(cell)
    lines = ["o padded_flux_layout"] + [f"v {x!r} {y!r} 0.0" for x, y in vertices]
    lines += ["f " + " ".join(str(v + 1) for v in cell) for cell in faces]
    with open(MESH_FILE, "w") as f:
        f.write("\n".join(lines) + "\n")


def make_grid():
    grid = FromFileMeshGenerator(filename=MESH_FILE).Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=0.0, xmax=0.25, ymin=0.0, ymax=0.4, infz=True), 1, True)
    return grid


def make_problem(grid, splits, reflecting, source_blocks, options=None):
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(XS_FILE)
    quadrature = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=8, scattering_order=1)
    groupsets = [{"groups_from_to": split, "angular_quadrature": quadrature,
                  "inner_linear_method": "petsc_gmres", "l_abs_tol": TOLERANCE,
                  "l_max_its": 500, "gmres_restart_interval": 100} for split in splits]
    strength = [0.0] * NUM_GROUPS
    strength[0] = 1.0
    strength[6] = 0.5
    boundaries = ([{"name": name, "type": "reflecting"}
                   for name in ("xmin", "xmax", "ymin", "ymax")] if reflecting else [])
    all_options = {"verbose_inner_iterations": False, "verbose_outer_iterations": False}
    all_options.update(options or {})
    return DiscreteOrdinatesProblem(
        mesh=grid, num_groups=NUM_GROUPS, groupsets=groupsets,
        xs_map=[{"block_ids": [0, 1], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=source_blocks, group_strength=strength)],
        boundary_conditions=boundaries, options=all_options, sweep_type=sweep_type,
        use_gpus=use_gpus)


def solve(problem):
    solver = SteadyStateSourceSolver(problem=problem, compute_balance=True,
                                     ags_tolerance=TOLERANCE, max_ags_iterations=100)
    solver.Initialize()
    solver.Execute()
    table = solver.ComputeBalanceTable()
    phi = np.array(problem.GetPhiNewLocal(), copy=True)
    return phi, table["balance"] / table["production_rate"]


def initialized_flux(problem):
    """The flux of `problem` after the solver initializes, which reads a restart."""
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    return np.array(problem.GetPhiNewLocal(), copy=True)


def global_max(value):
    value = float(value)
    return MPI.COMM_WORLD.allreduce(value if np.isfinite(value) else float("inf"), op=MPI.MAX)


def global_sum(value):
    return MPI.COMM_WORLD.allreduce(float(value), op=MPI.SUM)


def max_abs(a):
    return global_max(np.max(np.abs(a)) if a.size else 0.0)


def max_abs_diff(a, b):
    return global_max(np.max(np.abs(a - b)) if a.size else 0.0)


def report(key, value):
    if rank == 0:
        Log(f"{key}={value:.6e}")


if __name__ == "__main__":
    write_cross_sections()
    grid = make_grid()

    phi, infinite_balance = solve(make_problem(grid, FOUR_GROUPSETS, True, [0, 1]))
    rows = phi.reshape(-1, NUM_MOMENTS, NUM_GROUPS)
    q = np.zeros(NUM_GROUPS)
    q[0] = 1.0
    q[6] = 0.5
    reference = infinite_medium_flux(q)
    error = max(max_abs(rows[:, 0, :] - reference), max_abs(rows[:, 1:, :]))
    report("PADDED_INFINITE_MAX_REL_ERR", error / np.max(reference))
    report("PADDED_INFINITE_REL_BALANCE", abs(infinite_balance))

    four_writer = make_problem(grid, FOUR_GROUPSETS, False, [1],
                               {"restart_writes_enabled": True,
                                "write_restart_path": STEM + "four"})
    phi_four, four_balance = solve(four_writer)
    one_writer = make_problem(grid, ONE_GROUPSET, False, [1],
                              {"restart_writes_enabled": True,
                               "write_restart_path": STEM + "one"})
    phi_one, _ = solve(one_writer)
    scale = max_abs(phi_one)
    report("PADDED_VS_ONE_GROUPSET_MAX_REL_DIFF", max_abs_diff(phi_four, phi_one) / scale)
    report("PADDED_REL_BALANCE", abs(four_balance))

    # Position-weighted sum: a permutation of the entries changes it.
    weights = 1.0 + np.arange(phi_four.size) / max(phi_four.size, 1)
    checksum = global_sum(np.dot(weights, phi_four))
    if rank == 0:
        Log(f"PADDED_FLUX_CHECKSUM={checksum:.16e}")

    four_reread = initialized_flux(
        make_problem(grid, FOUR_GROUPSETS, False, [1], {"read_restart_path": STEM + "four"}))
    report("RESTART_ROUND_TRIP_MAX_ABS_DIFF", max_abs_diff(four_reread, phi_four))
    one_reads_four = initialized_flux(
        make_problem(grid, ONE_GROUPSET, False, [1], {"read_restart_path": STEM + "four"}))
    four_reads_one = initialized_flux(
        make_problem(grid, FOUR_GROUPSETS, False, [1], {"read_restart_path": STEM + "one"}))
    report("RESTART_CROSS_LAYOUT_MAX_ABS_DIFF",
           max(max_abs_diff(one_reads_four, phi_four), max_abs_diff(four_reads_one, phi_one)))

    four_writer.WriteFluxMoments(STEM + "flux_four")
    one_writer.WriteFluxMoments(STEM + "flux_one")
    barrier()
    one_reader = make_problem(grid, ONE_GROUPSET, False, [1])
    one_reader.ReadFluxMoments(STEM + "flux_four", False)
    four_reader = make_problem(grid, FOUR_GROUPSETS, False, [1])
    four_reader.ReadFluxMoments(STEM + "flux_one", False)
    report("FLUX_FILE_CROSS_LAYOUT_MAX_ABS_DIFF",
           max(max_abs_diff(np.array(one_reader.GetPhiOldLocal()), phi_four),
               max_abs_diff(np.array(four_reader.GetPhiOldLocal()), phi_one)))
