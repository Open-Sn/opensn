# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Restart a CBC transient with two groupsets on a mesh with a cell cycle."""

# The uniform backward Euler solution in reference() fixes both group fluxes. Reload must preserve
# the checkpoint exactly. The 1e-10 limit on resumed fluxes allows for accumulated inner and outer
# iteration errors at 1e-12 per solve.

from pathlib import Path

import numpy as np

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size


def MPIAllReduce(value, op):
    return MPI.COMM_WORLD.allreduce(value, op={"max": MPI.MAX, "min": MPI.MIN}[op])


from pyopensn.context import Log
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.math import AngularFluxTimeFunction
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


DT = 0.1
LAST_STEP = 4
CHECKPOINT_STEP = 2
CHECKPOINT = "cbc_spatial_restart_"
SOURCE = [1.0, 2.0]


def reference():
    # Zero streaming gives (V/dt + T - S) phi[n+1] = Q + (V/dt) phi[n] for inverse speeds V.
    time_term = np.diag([1.0, 2.0]) / DT
    operator = time_term + np.array([[0.8, -0.1], [-0.2, 1.2]])
    values = [np.zeros(2)]
    for _ in range(LAST_STEP):
        values.append(np.linalg.solve(operator, SOURCE + time_term @ values[-1]))
    return values


def make_grid(here, assets):
    if size == 4:
        filename = assets / "mesh" / "square2x2_partition_cyclic3.obj"
        partitioner = KBAGraphPartitioner(nx=4, ny=1, xcuts=[-0.67, -0.6242, 0.6266])
    else:
        filename = here.parent / "transport_steady" / "cbc_distributed_cycle.obj"
        partitioner = KBAGraphPartitioner(**({"ny": 2, "ycuts": [0.6]} if size == 2 else {}))
    grid = ExtruderMeshGenerator(
        inputs=[FromFileMeshGenerator(filename=str(filename))],
        layers=[dict(z=0.25, n=1)],
        partitioner=partitioner,
    ).Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)
    return grid


def make_problem(grid, xs, quad, exact, *, allow_cycles=True, read=False, write=False):
    def boundary_value(group, direction, time):
        return float(exact[round(time / DT)][group])

    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        time_dependent=True,
        use_gpus=globals().get("use_gpus", False),
        sweep_type="CBC",
        groupsets=[
            dict(groups_from_to=(group, group), angular_quadrature=quad,
                 angle_aggregation_type="single", allow_cycles=allow_cycles,
                 inner_linear_method="petsc_gmres", l_max_its=100, l_abs_tol=1e-12)
            for group in range(2)
        ],
        xs_map=[dict(block_ids=[0], xs=xs)],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=SOURCE)],
        boundary_conditions=[
            dict(name=name, type="arbitrary", time_function=AngularFluxTimeFunction(boundary_value))
            for name in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
        ],
        options=dict(
            save_angular_flux=True, use_precursors=False,
            gpu_cbc_sweep_workers=globals().get("gpu_cbc_sweep_workers", 1),
            read_restart_path=CHECKPOINT if read else "",
            restart_writes_enabled=write, write_restart_path=CHECKPOINT if write else "",
            verbose_inner_iterations=False, verbose_outer_iterations=False,
        ),
    )


def run(problem, last_step):
    solver = TransientSolver(problem=problem, dt=DT, stop_time=last_step * DT, theta=1.0,
                             verbose=False, max_ags_iterations=100, ags_tolerance=1e-12)
    solver.Initialize()
    initial_psi = problem.GetPsi()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("The CBC transient did not converge.")
    return initial_psi, problem.GetPsi(), np.array(problem.GetPhiNewLocal(), copy=True)


def check():
    here = Path(__file__).resolve().parent
    assets = here.parents[3] / "assets"
    grid = make_grid(here, assets)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(str(assets / "xs" / "cbc_cycles_2g.xs"))
    quad = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=8, scattering_order=0)
    exact = reference()

    cycle_detected = False
    try:
        make_problem(grid, xs, quad, exact, allow_cycles=False)
    except RuntimeError as error:
        if not any(message in str(error) for message in (
            "cell dependency cycle", "Cyclic dependencies found in the local cell graph"
        )):
            raise
        cycle_detected = True
    if not MPIAllReduce(int(cycle_detected), "min"):
        raise RuntimeError("The restart mesh must cause a spatial sweep cycle.")

    _, uninterrupted_psi, uninterrupted_phi = run(make_problem(grid, xs, quad, exact), LAST_STEP)
    _, checkpoint_psi, _ = run(make_problem(grid, xs, quad, exact, write=True), CHECKPOINT_STEP)
    restored_psi, resumed_psi, resumed_phi = run(
        make_problem(grid, xs, quad, exact, read=True), LAST_STEP
    )
    load_error = np.max([np.max(np.abs(restored_psi[g] - checkpoint_psi[g])) for g in range(2)])
    resume_error = np.max([
        np.max(np.abs(resumed_phi - uninterrupted_phi)),
        *(np.max(np.abs(resumed_psi[g] - uninterrupted_psi[g])) for g in range(2)),
    ])
    exact_error = np.max([
        np.max(np.abs(resumed_phi.reshape(-1, 2) - exact[-1])),
        *(np.max(np.abs(resumed_psi[g] - exact[-1][g])) for g in range(2)),
    ])
    for name, local_error, tolerance in (
        ("CBC_SPATIAL_RESTART_LOAD_ERROR", load_error, 0.0),
        ("CBC_SPATIAL_RESTART_RESUME_ERROR", resume_error, 1e-10),
        ("CBC_SPATIAL_RESTART_EXACT_ERROR", exact_error, 1e-10),
    ):
        error = MPIAllReduce(float(local_error) if np.isfinite(local_error) else np.inf, "max")
        if rank == 0:
            Log(f"{name} {error:.12e}")
        if error > tolerance:
            raise RuntimeError(f"{name} exceeds {tolerance}.")
    Path(f"{CHECKPOINT}{rank}.restart.h5").unlink()


if __name__ == "__main__":
    check()
