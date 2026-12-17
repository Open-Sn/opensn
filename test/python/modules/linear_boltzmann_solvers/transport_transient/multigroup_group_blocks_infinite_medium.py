#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Multigroup infinite medium solved by every CPU sweep kernel, which process the groups of a groupset
in blocks.

The CPU sweep kernels keep the groups of one scratch block of 64 groups at a time, and solve them in
SIMD batches with a scalar tail when the last group block is not a multiple of the SIMD width. A
groupset of 73 groups has two scratch blocks, of 64 and 9 groups, and a scalar tail for SIMD widths
2, 4, and 8 (the 9 groups are 8 in SIMD batches and 1 scalar). The problem is a 2D domain
with reflecting boundaries (an infinite medium) holding one material with within-group, down-, and
upscatter, and an isotropic source that differs in every group. The scalar flux is then uniform,
and in each group it satisfies

  steady state:   sigma_t,g phi_g - sum_g' sigma_s,g'->g phi_g' = Q_g,
  backward Euler: (phi_g^{n+1} - phi_g^n) / (v_g dt) + sigma_t,g phi_g^{n+1}
                    - sum_g' sigma_s,g'->g phi_g'^{n+1} = Q_g,   phi^0 = 0,

which NumPy solves below. The discrete-ordinates solution reproduces these exactly, to the solver
tolerance. Each problem is solved on a mesh of quadrilaterals, where the AAH and CBC sweeps use
their fixed-node-count kernels, and on a mesh of 4-, 5-, and 6-node polygons, where the steady AAH
sweep uses its per-cell kernel and the time-dependent AAH sweep and both CBC sweeps use their
generic kernels. A kernel that mixed up the groups of different blocks would give the flux of the
wrong groups. The angular flux is saved, so the kernels also save it by block.

Checks:
  GROUP_BLOCKS_STEADY_MAX_REL_ERR: max over sweeps, meshes, groups, and cells of |phi / phi_ref - 1|
    in steady state.
  GROUP_BLOCKS_TRANSIENT_MAX_REL_ERR: the same over the steps of the transient solves.
Both are at the level of the solver tolerance (1e-12).
"""

import os
import sys

import numpy as np
from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import FromFileMeshGenerator, OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

NUM_GROUPS = 73
SIGMA_T = [1.0 + 0.1 * g for g in range(NUM_GROUPS)]
VELOCITY = [1.0 / (1.0 + 0.5 * g) for g in range(NUM_GROUPS)]
SOURCE = [1.0 + g for g in range(NUM_GROUPS)]
XS_FILE = "multigroup_group_blocks.xs"
DT, NUM_STEPS = 0.5, 3


def scattering():
    """sigma_s[g_from][g_to]: within-group, downscatter to the next two groups, upscatter to the
    previous one."""
    s = np.zeros((NUM_GROUPS, NUM_GROUPS))
    for g in range(NUM_GROUPS):
        s[g][g] = 0.3
        if g + 1 < NUM_GROUPS:
            s[g][g + 1] = 0.2
        if g + 2 < NUM_GROUPS:
            s[g][g + 2] = 0.1
        if g >= 1:
            s[g][g - 1] = 0.05
    return s


def write_xs():
    if rank == 0:
        s = scattering()
        lines = [f"NUM_GROUPS {NUM_GROUPS}", "NUM_MOMENTS 1", "", "SIGMA_T_BEGIN"]
        lines += [f"{g} {SIGMA_T[g]!r}" for g in range(NUM_GROUPS)]
        lines += ["SIGMA_T_END", "", "VELOCITY_BEGIN"]
        lines += [f"{g} {VELOCITY[g]!r}" for g in range(NUM_GROUPS)]
        lines += ["VELOCITY_END", "", "TRANSFER_MOMENTS_BEGIN"]
        lines += [f"M_GFROM_GTO_VAL 0 {gf} {gt} {float(s[gf][gt])!r}"
                  for gf in range(NUM_GROUPS) for gt in range(NUM_GROUPS) if s[gf][gt] != 0.0]
        lines += ["TRANSFER_MOMENTS_END", ""]
        with open(XS_FILE, "w") as f:
            f.write("\n".join(lines))
    MPI.COMM_WORLD.Barrier()


def removal_matrix():
    """A[g][g'] = delta sigma_t,g - sigma_s,g'->g."""
    return np.diag(SIGMA_T) - scattering().T


def steady_reference():
    return np.linalg.solve(removal_matrix(), np.array(SOURCE))


def transient_reference():
    tau = np.diag([1.0 / (v * DT) for v in VELOCITY])
    phi = np.zeros(NUM_GROUPS)
    history = []
    for _ in range(NUM_STEPS):
        phi = np.linalg.solve(tau + removal_matrix(), np.array(SOURCE) + tau @ phi)
        history.append(phi.copy())
    return history


def quad_mesh():
    nodes = [i * 0.25 for i in range(5)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    return grid


def polygon_mesh():
    mesh_file = "../../../../assets/mesh/hex_clipped_square.obj"
    grid = FromFileMeshGenerator(filename=mesh_file).Execute()
    grid.SetUniformBlockID(0)
    grid.SetOrthogonalBoundaries()
    return grid


def make_problem(grid, xs, sweep_type, time_dependent):
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=NUM_GROUPS,
        time_dependent=time_dependent,
        sweep_type=sweep_type,
        groupsets=[
            {
                "groups_from_to": (0, NUM_GROUPS - 1),
                "angular_quadrature": GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=4,
                                                               scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 500,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=SOURCE)],
        boundary_conditions=[{"name": name, "type": "reflecting"}
                             for name in ("xmin", "xmax", "ymin", "ymax")],
        options={"save_angular_flux": True, "verbose_inner_iterations": False},
    )


def max_rel_error(problem, reference):
    """Max over groups and cells of |phi / phi_ref - 1|, from the largest and smallest value."""
    err = 0.0
    fields = problem.GetScalarFluxFieldFunction()
    for g in range(NUM_GROUPS):
        for op in ("max", "min"):
            ffi = FieldFunctionInterpolationVolume()
            ffi.SetOperationType(op)
            ffi.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, infz=True))
            ffi.AddFieldFunction(fields[g])
            ffi.Execute()
            err = max(err, abs(ffi.GetValue() / reference[g] - 1.0))
    return err


if __name__ == "__main__":
    write_xs()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(XS_FILE)

    steady_ref = steady_reference()
    transient_ref = transient_reference()

    steady_err, transient_err = 0.0, 0.0
    for mesh_name, make_mesh in (("quadrilaterals", quad_mesh), ("polygons", polygon_mesh)):
        grid = make_mesh()
        for sweep_type in ("AAH", "CBC"):
            problem = make_problem(grid, xs, sweep_type, time_dependent=False)
            solver = SteadyStateSourceSolver(problem=problem)
            solver.Initialize()
            solver.Execute()
            err = max_rel_error(problem, steady_ref)
            steady_err = max(steady_err, err)
            if rank == 0:
                print(f"{mesh_name} {sweep_type} steady: max relative error {err:.3e}")

            problem = make_problem(grid, xs, sweep_type, time_dependent=True)
            solver = TransientSolver(problem=problem, dt=DT, stop_time=1.0e9, theta=1.0,
                                     initial_state="zero", verbose=False)
            solver.Initialize()
            for n in range(NUM_STEPS):
                solver.Advance()
                err = max_rel_error(problem, transient_ref[n])
                transient_err = max(transient_err, err)
                if rank == 0:
                    print(f"{mesh_name} {sweep_type} step {n + 1}: max relative error {err:.3e}")

    MPI.COMM_WORLD.Barrier()
    if rank == 0:
        os.remove(XS_FILE)
        print(f"GROUP_BLOCKS_STEADY_MAX_REL_ERR {steady_err:.6e}")
        print(f"GROUP_BLOCKS_TRANSIENT_MAX_REL_ERR {transient_err:.6e}")
