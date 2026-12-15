# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Verify device CBC's two-group time history with the reflecting slab recurrence.

The exact solution is uniform and isotropic. At each stage, solve the two
triangular balance equations with time absorption 1/(v * theta * dt). Each
endpoint flux then follows from the theta update. Distinct velocities and
quadratures test the velocity index, groupset stride and angular indexing.
"""

from pathlib import Path

from mpi4py import MPI
import numpy as np

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def relative_error(actual, expected, scale):
    return float(np.max(np.abs(actual - expected), initial=0.0)) / scale


def solve(use_gpu, sweep_type, workers, deterministic=False, *, keep_history=False):
    grid = OrthogonalMeshGenerator(node_sets=[np.linspace(0.0, 1.0, 9).tolist()]).Execute()
    grid.SetUniformBlockID(0)
    assets = Path(__file__).absolute().parents[4] / "assets" / "xs"
    cross_sections = []
    for name in ("simple_2g_downscatter_td.cxs", "simple_2g_downscatter_td_swap.cxs"):
        xs = MultiGroupXS()
        xs.LoadFromOpenSn(str(assets / name))
        cross_sections.append(xs)

    quadratures = [
        GLProductQuadrature1DSlab(n_polar=angles, scattering_order=0) for angles in (4, 8)
    ]
    source = [1.0, 0.2]
    options = dict(save_angular_flux=True, use_precursors=False, verbose_inner_iterations=False,
                   deterministic_sweeps=deterministic)
    if use_gpu and sweep_type == "CBC":
        options["gpu_cbc_sweep_workers"] = workers
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=2, time_dependent=True, use_gpus=use_gpu, sweep_type=sweep_type,
        groupsets=[
            dict(groups_from_to=(g, g), angular_quadrature=quad, angle_aggregation_type="single",
                 allow_cycles=sweep_type == "AAH", inner_linear_method="petsc_gmres",
                 l_abs_tol=1e-13, l_max_its=100)
            for g, quad in enumerate(quadratures)
        ],
        xs_map=[dict(block_ids=[0], xs=cross_sections[0])],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=source)],
        boundary_conditions=[dict(name=name, type="reflecting") for name in ("zmin", "zmax")],
        options=options,
    )
    solver = TransientSolver(problem=problem, dt=0.1, theta=0.5, initial_state="zero",
                             max_ags_iterations=20, ags_tolerance=1e-12, verbose=False)
    solver.Initialize()
    old = np.zeros(2)
    flux_error, angular_error, balance_error = 0.0, 0.0, 0.0
    history = [] if keep_history else None
    for step, (dt, theta) in enumerate(((0.1, 1.0), (0.07, 0.5), (0.1, 0.7), (0.07, 0.5))):
        if step == 2:
            problem.SetXSMap(xs_map=[dict(block_ids=[0], xs=cross_sections[1])])
        sigma_t, downscatter = ([1.0, 0.8], 0.5) if step < 2 else ([2.0, 1.2], 0.6)
        tau = np.array([0.5, 2.0]) / (theta * dt)
        stage0 = (tau[0] * old[0] + source[0]) / (tau[0] + sigma_t[0])
        stage1 = (tau[1] * old[1] + downscatter * stage0 + source[1]) / (tau[1] + sigma_t[1])
        old += (np.array([stage0, stage1]) - old) / theta

        solver.SetTimeStep(dt)
        solver.SetTheta(theta)
        solver.Advance()
        phi = np.array(problem.GetPhiNewLocal(), copy=True).reshape(-1, 2)
        psi = problem.GetPsi()
        balance = solver.ComputeBalanceTable()
        relative_balance = abs(balance["inventory_residual"] / balance["actual_inventory_change"])
        if not solver.IsConverged() or not np.isfinite(relative_balance):
            raise RuntimeError("The transient slab did not converge with finite balance.")
        if not all(np.isfinite(values).all() for values in (phi, *psi)):
            raise RuntimeError("The transient slab has nonfinite flux.")
        # The two-group theta recurrence gives the scalar flux. Isotropy distributes it
        # over the quadrature weights. Delayed faces can leave iteration error.
        flux_error = max(flux_error, relative_error(phi, old, np.max(old)))
        for g, quad in enumerate(quadratures):
            expected = old[g] / sum(quad.weights)
            angular_error = max(angular_error, relative_error(psi[g], expected, expected))
        balance_error = max(balance_error, relative_balance)
        if keep_history:
            history.append((phi, *psi))
    return (flux_error, angular_error, balance_error), history


def check():
    workers = globals().get("gpu_cbc_sweep_workers", 1)
    deterministic = globals().get("deterministic_sweeps", False)
    compare = globals().get("compare_controls", False)
    errors, device = solve(True, "CBC", workers, deterministic, keep_history=compare)
    comm = MPI.COMM_WORLD
    for name, error in zip(("PHI", "PSI", "BALANCE"), errors):
        maximum = comm.allreduce(error, op=MPI.MAX)
        if comm.rank == 0:
            Log(f"CBCD_TRANSIENT_{name}_ERROR {maximum:.16e}")

    if compare:
        for gpu, sweep_type, label in ((False, "CBC", "CPU_CBC"), (True, "AAH", "DEVICE_AAH")):
            _, control = solve(gpu, sweep_type, workers, keep_history=True)
            error = 0.0
            for actual, expected in zip(device, control):
                for actual_field, expected_field in zip(actual, expected):
                    scale = comm.allreduce(np.max(np.abs(expected_field), initial=0.0), op=MPI.MAX)
                    error = max(error, relative_error(actual_field, expected_field, scale))
            maximum = comm.allreduce(error, op=MPI.MAX)
            if comm.rank == 0:
                Log(f"CBCD_TRANSIENT_{label}_DIFF {maximum:.16e}")
            # An iteration residual of 1e-13 passes through four theta steps with
            # theta >= 1/2. The 1e-11 ceiling allows both solves' residuals.
            if maximum > 1.0e-11:
                raise RuntimeError(f"CBC transient flux differs from {label}.")


if __name__ == "__main__":
    check()
