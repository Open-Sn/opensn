# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check device CBC on a cyclic mesh with received and local faces.

The exact constant flux is (1, 2). Within-group absorption and net scattering
give volumetric sources (0.6, 2.2). Matching isotropic inflow makes streaming
zero. Check scalar flux, angular flux and balance after rebuild and restart.

gpu_cbc_sweep_workers (default 1) sets the number of GPU CBC sweep workers.
"""

from pathlib import Path

import numpy as np

from mpi4py import MPI

rank, size = MPI.COMM_WORLD.rank, MPI.COMM_WORLD.size


def MPIAllReduce(value, op):
    if op != "max":
        raise RuntimeError(f"Unsupported reduction {op}")
    return MPI.COMM_WORLD.allreduce(value, op=MPI.MAX)


from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.context import Log
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


HERE = Path(__file__).resolve().parent
ASSETS = HERE.parents[3] / "assets"
EXACT = (1.0, 2.0)


def solve(grid, xs, read="", write="", rebuild=False):
    xs_map = [{"block_ids": [0], "xs": xs}]
    quad = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=8, scattering_order=0)
    options = dict(save_angular_flux=True, max_mpi_message_size=1024,
                   verbose_inner_iterations=False, verbose_outer_iterations=False,
                   gpu_cbc_sweep_workers=globals().get("gpu_cbc_sweep_workers", 1))
    if read:
        options["read_restart_path"] = read
    if write:
        options.update(restart_writes_enabled=True, write_restart_path=write,
                       write_delayed_psi_to_restart=True)
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=2, sweep_type="CBC", use_gpus=True,
        groupsets=[
            dict(groups_from_to=(g, g), angular_quadrature=quad, angle_aggregation_type="polar",
                 allow_cycles=True, inner_linear_method="classic_richardson",
                 l_abs_tol=1e-12, l_max_its=1 if read else 100)
            for g in range(2)
        ],
        xs_map=xs_map,
        # Total minus in-scatter at the constant solution in both groups.
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[0.6, 2.2])],
        boundary_conditions=[dict(name="outer", type="isotropic", group_strength=list(EXACT))],
        options=options,
    )
    solver = SteadyStateSourceSolver(problem=problem, max_ags_iterations=1 if read else 120,
                                     ags_tolerance=1e-12)
    solver.Initialize()
    if rebuild:
        solver.Execute()
        problem.SetXSMap(xs_map=xs_map)
    solver.Execute()
    flux = np.asarray(problem.GetPhiNewLocal()).reshape(-1, 2)
    psi = problem.GetPsi()
    if not flux.size or len(psi) != 2 or not all(len(v) for v in psi):
        raise RuntimeError("Expected scalar flux and angular flux for both groupsets")
    valid = np.isfinite(flux).all() and all(np.isfinite(v).all() for v in psi)
    balance = solver.ComputeBalanceTable()
    incoming = balance["production_rate"] + balance["inflow_rate"]
    outgoing = balance["absorption_rate"] + balance["outflow_rate"]
    balance_error = abs(incoming - outgoing) / incoming if incoming > 0.0 else np.inf
    # The constant solution (1, 2) satisfies both inflow and volume balance.
    # CBC lags faces on cycles, so the flux can differ within the iteration tolerance.
    error = max(float(np.max(np.abs(flux - EXACT))),
                *(float(np.max(np.abs(psi[g] - EXACT[g]))) for g in range(2)))
    if not valid or not np.isfinite(balance_error):
        error = np.inf
    error = MPIAllReduce(max(error, balance_error) if np.isfinite(error) else np.inf, "max")
    if not error < 5e-10:
        raise RuntimeError(f"Arrival chain flux or balance error {error} exceeds tolerance")
    return error


if __name__ == "__main__":
    if size != 2:
        raise RuntimeError("This two-partition fixture requires two ranks")
    grid = ExtruderMeshGenerator(
        inputs=[FromFileMeshGenerator(filename=str(ASSETS / "mesh/cbc_mixed_receive.obj"))],
        layers=[dict(z=0.75, n=3)],
        partitioner=KBAGraphPartitioner(ny=2, ycuts=[0.6]),
    ).Execute()
    grid.SetUniformBlockID(0)
    grid.SetUniformBoundaryID("outer")
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(str(ASSETS / "xs/cbc_cycles_2g.xs"))
    errors = (solve(grid, xs, write="arrival_chain", rebuild=True),
              solve(grid, xs, read="arrival_chain"))
    if rank == 0:
        Log(f"CBCD_CHAIN_ERROR {max(errors):.12e}")
