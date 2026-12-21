#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""A restart keeps the lagged angular flux of an AAH sweep on the host or on the device.

A 2D absorber with a source, 12 x 12 cells, on two ranks split at x = 0.5, with reflecting xmin
and xmax faces. The opposing pair lags the incoming angular flux. A converged solve (GMRES,
l_abs_tol 1e-12) with the sweep under test writes a restart with and without the lagged flux. A
new problem with the same sweep and one Richardson iteration reads each restart:

  phi_restart: from the restart with the lagged flux. One sweep from the converged flux moments
               and the converged lagged flux gives the converged flux again.
  phi_none:    from the restart without the lagged flux. One sweep starts from zero lagged flux.

The anchor is an uninterrupted converged solve with the host AAH sweep. The GMRES tolerance
1e-12 is absolute on a flux of order 1, so the converged fluxes of the two sweeps agree to about
1e-11 (relative).

The reset mode changes the partition or angular aggregation. The second solve of the
same problem must match a fresh problem that reads a restart with no lagged flux.

The physical reference for a converged solve is particle conservation on the unit
square. The source integral is 1, inflow is zero, and integrated absorption is
0.5 times the scalar flux integral. The remaining source leaves the vacuum faces.

Arguments:
  use_gpus: run the sweep under test on the device (default False).
  reset: test the layout and partition changes on the host (default False).

Checks:
  LAGGED_ROUNDTRIP_REL_DIFF: max |phi_restart - phi_anchor| / max |phi_anchor|.
  LAGGED_ROUNDTRIP_SENSITIVE: 1 when max |phi_none - phi_anchor| / max |phi_anchor| exceeds
    1e-2, so the restart must restore the lagged flux to pass.
"""

# The gold is the host AAH result with allow_cycles=True. Particle conservation checks the full
# restart independently of the comparison with the uninterrupted solve.

import os
import shutil
import sys

import numpy as np

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank
barrier = MPI.COMM_WORLD.Barrier

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.context import Log
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import KBAGraphPartitioner, OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def global_max(value):
    return MPI.COMM_WORLD.allreduce(value if np.isfinite(value) else np.inf, op=MPI.MAX)


def make_grid(xcut):
    nodes = [i / 12.0 for i in range(13)]
    partitioner = (KBAGraphPartitioner(nx=2, ny=1, nz=1, xcuts=[0.5]) if xcut
                   else KBAGraphPartitioner(nx=1, ny=2, nz=1, ycuts=[0.5]))
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes], partitioner=partitioner).Execute()
    grid.SetUniformBlockID(0)
    return grid


def make_problem(grid, converge, *, gpus=False, aggregation=None,
                 restart_read="", restart_write="", delayed=True):
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(1.0, 0.5, 1.0)
    options = {
        "verbose_inner_iterations": False,
        "verbose_outer_iterations": False,
    }
    if restart_read:
        options["read_restart_path"] = restart_read
    if restart_write:
        options.update(
            {
                "restart_writes_enabled": True,
                "write_delayed_psi_to_restart": delayed,
                "write_restart_path": restart_write,
            }
        )
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLCProductQuadrature2DXY(
                    n_polar=2, n_azimuthal=8, scattering_order=0
                ),
                **({"angle_aggregation_type": aggregation} if aggregation else {}),
                "inner_linear_method": "petsc_gmres" if converge else "classic_richardson",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 300 if converge else 1,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {"name": "xmax", "type": "reflecting"},
        ],
        use_gpus=gpus,
        options=options,
    )


def solve(problem, *, check_balance=False):
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    if check_balance:
        volume = FieldFunctionInterpolationVolume()
        volume.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, infz=True))
        volume.SetOperationType("sum")
        volume.AddFieldFunction(problem.GetScalarFluxFieldFunction()[0])
        volume.Execute()
        balance = solver.ComputeBalanceTable()
        leak = balance["outflow_rate"] - balance["inflow_rate"]
        defect = abs(1.0 - (0.5 * volume.GetValue() + leak))
        if not solver.IsConverged() or not np.isfinite(defect) or defect > 1.0e-9:
            raise RuntimeError(f"The restart fixture violates particle balance: {defect:.6e}.")
    return np.array(problem.GetPhiNewLocal(), copy=True)


def rel_diff(phi, reference):
    scale = global_max(float(np.max(np.abs(reference))))
    error = global_max(float(np.max(np.abs(phi - reference))))
    return error / scale if np.isfinite(scale) and scale > 0.0 else np.inf


def run_roundtrip(grid, use_gpus, stem):
    anchor = solve(make_problem(grid, True), check_balance=True)
    solve(make_problem(grid, True, gpus=use_gpus, restart_write=stem + "lagged"),
          check_balance=True)
    solve(make_problem(grid, True, gpus=use_gpus, restart_write=stem + "none", delayed=False))
    phi_restart = solve(make_problem(grid, False, gpus=use_gpus, restart_read=stem + "lagged"))
    phi_none = solve(make_problem(grid, False, gpus=use_gpus, restart_read=stem + "none"))

    roundtrip = rel_diff(phi_restart, anchor)
    unmatched = rel_diff(phi_none, anchor)
    sensitive = int(np.isfinite(unmatched) and unmatched > 1.0e-2)
    if rank == 0:
        Log(f"LAGGED_ROUNDTRIP_REL_DIFF={roundtrip:.6e}")
        Log(f"LAGGED_ROUNDTRIP_SENSITIVE={sensitive}")


def run_reset(x_grid, stem):
    y_grid = make_grid(xcut=False)

    solve(make_problem(x_grid, True, aggregation="single", restart_write=stem + "single"),
          check_balance=True)
    solve(make_problem(x_grid, True, aggregation="quadrant", restart_write=stem + "quadrant"))
    solve(make_problem(x_grid, True, aggregation="quadrant",
                       restart_write=stem + "none", delayed=False))

    layout_problem = make_problem(x_grid, False, aggregation="quadrant",
                                  restart_read=stem + "single")
    solve(layout_problem)
    layout_second = solve(layout_problem)
    layout_anchor = solve(make_problem(x_grid, False, aggregation="quadrant",
                                       restart_read=stem + "none"))

    partition_problem = make_problem(y_grid, False, aggregation="quadrant",
                                     restart_read=stem + "single")
    solve(partition_problem)
    partition_second = solve(partition_problem)
    partition_anchor = solve(make_problem(y_grid, False, aggregation="quadrant",
                                          restart_read=stem + "none"))

    # One sweep from the converged lagged flux of the same layout.
    matched = solve(make_problem(x_grid, False, aggregation="quadrant",
                                 restart_read=stem + "quadrant"))

    results = {
        "LAGGED_RESET_LAYOUT_REL_DIFF": rel_diff(layout_second, layout_anchor),
        "LAGGED_RESET_PARTITION_REL_DIFF": rel_diff(partition_second, partition_anchor),
    }
    matched_change = rel_diff(matched, layout_anchor)
    sensitive = int(np.isfinite(matched_change) and matched_change > 1.0e-2)
    if rank == 0:
        for key, value in results.items():
            Log(f"{key}={value:.6e}")
        Log(f"LAGGED_RESET_SENSITIVE={sensitive}")


if __name__ == "__main__":
    if size != 2:
        raise RuntimeError(f"Expected two MPI ranks. Got {size}.")

    reset = globals().get("reset", False)
    use_gpus = globals().get("use_gpus", False)
    suffix = "reset" if reset else ("roundtrip_gpu" if use_gpus else "roundtrip")
    stem = f"restart_lagged_flux_{suffix}/"
    if rank == 0:
        os.makedirs(stem, exist_ok=True)
    barrier()

    grid = make_grid(xcut=True)
    if reset:
        run_reset(grid, stem)
    else:
        run_roundtrip(grid, use_gpus, stem)

    barrier()
    if rank == 0:
        shutil.rmtree(stem)
    barrier()
