# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check device source assembly against the two-family theta recurrence.

The reflecting slab has a spatially constant solution. The built-in source
lets the GPU assemble both the GMRES operator and its right-hand side. The
operator includes implicit production. Only the right-hand side includes
decay of the previous precursor inventory.
"""

# The gold is the host AAH result with allow_cycles=True. AAH may lag at rank boundaries and CBC
# only at face cycles, so differences within the iteration tolerance are expected. The precursor
# recurrence sets the source independently of the sweep.

from pathlib import Path

import numpy as np
from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def check():
    grid = OrthogonalMeshGenerator(node_sets=[[0.0, 0.25, 0.5, 0.75, 1.0]]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    assets = Path(__file__).absolute().parents[4] / "assets" / "xs"
    xs.LoadFromOpenSn(str(assets / "xs1g_delayed_deep_sub_2p_decay_test.cxs"))
    sweep_type = globals().get("sweep_type", "AAH")
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        use_gpus=globals().get("use_gpus", True),
        time_dependent=True,
        sweep_type=sweep_type,
        groupsets=[
            dict(groups_from_to=(0, 0),
                 angular_quadrature=GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
                 allow_cycles=sweep_type == "AAH", inner_linear_method="petsc_gmres",
                 l_abs_tol=1e-13, l_max_its=100)
        ],
        xs_map=[dict(block_ids=[0], xs=xs)],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        boundary_conditions=[dict(name=name, type="reflecting") for name in ("zmin", "zmax")],
        options=dict(save_angular_flux=True, use_precursors=True, verbose_inner_iterations=False),
    )
    solver = TransientSolver(problem=problem, dt=0.2, theta=0.5, initial_state="zero",
                             verbose=False)
    solver.Initialize()

    # Each step solves one scalar flux equation and two precursor equations.
    # The velocity is 1 and sigma_a = 1 - 0.7. Use the XS file's production rates.
    decay = np.array([0.1, 1.0])
    production = np.array([0.6, 0.4]) * (0.013 * 0.05)
    flux, previous = 0.0, np.zeros(2)
    flux_error, balance_error = 0.0, 0.0
    for dt, theta in ((0.2, 0.5), (0.2, 0.5), (0.5, 0.7), (0.5, 0.7)):
        h = theta * dt
        emission = decay / (1.0 + h * decay)
        stage = (flux / h + 1.0 + emission @ previous) / (
            1.0 / h + 0.3 - 1.987 * 0.05 - h * (emission @ production)
        )
        stage_inventory = (previous + h * production * stage) / (1.0 + h * decay)
        previous += (stage_inventory - previous) / theta
        flux += (stage - flux) / theta

        solver.SetTimeStep(dt)
        solver.SetTheta(theta)
        solver.Advance()
        actual = np.asarray(problem.GetPhiNewLocal())
        if not solver.IsConverged() or not np.all(np.isfinite(actual)):
            raise RuntimeError("The precursor source test did not converge to finite flux.")
        flux_error = max(flux_error, np.max(np.abs(actual - flux), initial=0.0) / flux)
        balance = solver.ComputeBalanceTable()
        relative_balance = abs(balance["inventory_residual"] / balance["actual_inventory_change"])
        if not np.isfinite(relative_balance):
            raise RuntimeError("The precursor source test has a nonfinite balance.")
        balance_error = max(balance_error, relative_balance)

    comm = MPI.COMM_WORLD
    flux_error = comm.allreduce(flux_error, op=MPI.MAX)
    balance_error = comm.allreduce(balance_error, op=MPI.MAX)
    if comm.rank == 0:
        Log(f"DEVICE_PRECURSOR_SOURCE_ERROR {flux_error:.16e}")
        Log(f"DEVICE_PRECURSOR_BALANCE_ERROR {balance_error:.16e}")


if __name__ == "__main__":
    check()
