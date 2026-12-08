#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Compare AAH with both CBC cycle modes on two meshes with vacuum boundaries.

The two meshes have acyclic cell graphs.
"""

from itertools import combinations
from math import inf, isfinite
import os
import re
from tempfile import TemporaryFile

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank


def MPIAllReduce(value, op="max"):
    return MPI.COMM_WORLD.allreduce(value, op=MPI.MAX)


from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.mesh import (
    FromFileMeshGenerator, KBAGraphPartitioner, LinearGraphPartitioner, OrthogonalMeshGenerator
)
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


SOLVER_TOL = 1.0e-11
NUM_GROUPS = 2
ASSETS = "../../../../assets"
USE_GPUS = globals().get("use_gpus", False)


def solve(grid, xs_map, sweep_type, allow_cycles):
    quad = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=4, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=NUM_GROUPS,
        groupsets=[{
            "groups_from_to": (0, NUM_GROUPS - 1),
            "angular_quadrature": quad,
            "angle_aggregation_type": "single",
            "allow_cycles": allow_cycles,
            "inner_linear_method": "classic_richardson",
            "l_abs_tol": SOLVER_TOL,
            "l_max_its": 200,
        }],
        xs_map=xs_map,
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0, 0.4])],
        options={"verbose_inner_iterations": True, "deterministic_sweeps": True},
        sweep_type=sweep_type,
        use_gpus=USE_GPUS,
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()

    # Check the count for this solve separately so a later solve cannot satisfy the check.
    lagged, psi_change = -1, 0.0
    if rank == 0:
        with TemporaryFile() as log, os.fdopen(os.dup(1), "wb") as stdout:
            os.dup2(log.fileno(), 1)
            try:
                solver.Execute()
            finally:
                os.dup2(stdout.fileno(), 1)
            log.seek(0)
            output = log.read()
            stdout.write(output)
        counts = re.findall(rb"lagged_unknowns\s*=\s*(\d+)", output)
        lagged = int(counts[0]) if len(counts) == 1 else -1
        changes = re.findall(rb"psi_change\s*=\s*([\d.eE+-]+)", output)
        if lagged > 0:
            # The convergence test bounds the global change in lagged angular flux by SOLVER_TOL.
            # Rank 0 omits psi_change when that rank has no delayed values.
            psi_change = float(changes[-1]) if changes else SOLVER_TOL
    else:
        solver.Execute()
    lagged = MPIAllReduce(lagged, op="max")
    assert lagged >= 0, "Expected one lagged-unknown count per solve"
    if sweep_type == "CBC":
        assert lagged == 0, "Expected zero CBC lagged unknowns"
    else:
        assert lagged > 0, "Expected AAH lagged unknowns from the rank cycles"
    psi_change = MPIAllReduce(psi_change, op="max")
    assert solver.IsConverged(), f"{sweep_type} did not converge"
    return list(problem.GetPhiNewLocal()), solver.ComputeBalanceTable(), psi_change


def compare_flux(left, right):
    error = 0.0
    for g in range(NUM_GROUPS):
        pairs = list(zip(left[g::NUM_GROUPS], right[g::NUM_GROUPS], strict=True))
        delta = max(abs(a - b) if isfinite(a) and isfinite(b) else inf for a, b in pairs)
        peak = MPIAllReduce(max(abs(a) for a, _ in pairs), op="max")
        delta = MPIAllReduce(delta, op="max")
        error = max(error, delta / peak if isfinite(peak) and peak > 0.0 else inf)
    return error


def compare_mesh(name, grid, xs_map, length):
    # The sloped material interface confines the source to block 0 and breaks symmetry in x, y, z.
    grid.SetBlockIDFromFunction(lambda p, _: int(p.x + 0.3 * p.y + 0.2 * p.z > 0.55 * length))
    modes = [("AAH", True), ("CBC", False), ("CBC", True)]
    results = [solve(grid, xs_map, *mode) for mode in modes]
    failures = []
    max_closure, max_error = 0.0, 0.0

    for mode, (_, balance, psi_change) in zip(modes, results, strict=True):
        scale = balance["production_rate"]
        assert scale > 0.0 and isfinite(scale), f"{name} {mode}: invalid production rate"
        closure = abs(balance["balance"]) / scale
        max_closure = max(max_closure, closure)
        if rank == 0:
            print(f"{name} {mode}: closure={closure:.6e}, final lagged change={psi_change:.6e}")
        if not closure <= 10 * (SOLVER_TOL + psi_change):
            failures.append(f"{name} {mode}: particle balance")

    for i, j in combinations(range(len(modes)), 2):
        left, left_balance, psi_change = results[i]
        right, right_balance, _ = results[j]
        flux_error = compare_flux(left, right)
        rates = zip(sorted(left_balance.items()), sorted(right_balance.items()), strict=True)
        balance_error = 0.0
        for (key, a), (other_key, b) in rates:
            assert key == other_key
            delta = abs(a - b) if isfinite(a) and isfinite(b) else inf
            balance_error = max(balance_error, delta / left_balance["production_rate"])
        # Allow for scalar flux iteration error and the final change in AAH lagged angular flux.
        tol = 5 * (SOLVER_TOL + psi_change)
        max_error = max(max_error, flux_error, balance_error)
        if rank == 0:
            print(
                f"{name} {modes[i]} vs {modes[j]}: flux={flux_error:.6e}, "
                f"balance={balance_error:.6e}, tolerance={tol:.6e}"
            )
        if not max(flux_error, balance_error) <= tol:
            failures.append(f"{name} {modes[i]} vs {modes[j]}: scalar flux or balance")
    # The final change in lagged angular flux is at most SOLVER_TOL at convergence. The limits of
    # the checks are thus 10 * (2 * SOLVER_TOL) for closure and 5 * (2 * SOLVER_TOL) for agreement.
    if rank == 0:
        print(f"CBC_ACYCLIC_{name.upper()}_MAX_CLOSURE={max_closure:.6e}")
        print(f"CBC_ACYCLIC_{name.upper()}_MAX_DIFFERENCE={max_error:.6e}")
    return failures


if __name__ == "__main__":
    tet_length = 0.032
    meshes = {
        "hex": OrthogonalMeshGenerator(
            # The linear partition splits some rows. This makes the rank interfaces step-shaped.
            node_sets=[[i / n for i in range(n + 1)] for n in (9, 7, 5)],
            partitioner=LinearGraphPartitioner(),
        ),
        "tet": FromFileMeshGenerator(
            filename=f"{ASSETS}/mesh/uncollided_cube_coarse.msh",
            partitioner=KBAGraphPartitioner(nx=4, xcuts=[tet_length * i / 4 for i in (1, 2, 3)]),
        ),
    }
    xs_map = []
    for block, asset in enumerate(("cbc_cycles_2g.xs", "cbc_correction_2g.xs")):
        xs = MultiGroupXS()
        xs.LoadFromOpenSn(f"{ASSETS}/xs/{asset}")
        xs_map.append({"block_ids": [block], "xs": xs})
    failures = []
    for name, generator in meshes.items():
        grid = generator.Execute()
        cells = grid.GetGlobalNumberOfCells()
        if rank == 0:
            print(f"{name}: {cells} cells")
        length = tet_length if name == "tet" else 1.0
        failures.extend(compare_mesh(name, grid, xs_map, length))
    assert not failures, ", ".join(failures)
    if rank == 0:
        print("CBC acyclic modes agree")
