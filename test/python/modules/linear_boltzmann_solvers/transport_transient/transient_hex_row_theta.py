# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check the discrete theta recurrence on reflecting hexahedra.

Constant isotropic flux satisfies the streaming equation exactly under
reflection. With a constant source Q, no scatter, and inverse velocity 1/v,
the stage flux in each group is (Q + tau * phi_old) / (sigma_t + tau),
where tau = 1 / (v * theta * dt). The stored endpoint follows from
phi_stage = (1 - theta) * phi_old + theta * phi_new.
"""

# The gold is the host AAH result with allow_cycles=True. AAH may lag at rank boundaries and CBC
# only at face cycles, so differences within the iteration tolerance are expected. The uniform
# theta recurrence gives the reference flux for every group.

from pathlib import Path

import numpy as np

from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.context import Log, SetVerbosityLevel
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def check():
    sweep = globals().get("sweep_type", "AAH")
    fused = globals().get("fused_aao_sweep", False)
    # A partial last group tile exercises padded lanes in the fused AAH launch.
    groups = 63 if fused else 64
    sigma = np.linspace(1.0, 2.0, groups)
    inv_v = np.linspace(0.5, 2.0, groups)
    source = np.linspace(0.25, 1.0, groups)
    xs_path = Path("hex_row_theta_generated.xs")
    try:
        with xs_path.open("w") as xs_file:
            xs_file.write(f"NUM_GROUPS {groups}\nNUM_MOMENTS 1\n")
            for name, values in (("SIGMA_T", sigma), ("INV_VELOCITY", inv_v)):
                xs_file.write(f"\n{name}_BEGIN\n")
                for g, value in enumerate(values):
                    xs_file.write(f"{g} {value:.17g}\n")
                xs_file.write(f"{name}_END\n")
        xs = MultiGroupXS()
        xs.LoadFromOpenSn(str(xs_path))
    finally:
        xs_path.unlink(missing_ok=True)

    SetVerbosityLevel(1)
    grid = OrthogonalMeshGenerator(node_sets=[[0.0, 0.5, 1.0], [0.0, 1.0], [0.0, 1.0]]).Execute()
    grid.SetUniformBlockID(0)
    quad = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=4, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=groups, time_dependent=True, use_gpus=True, sweep_type=sweep,
        groupsets=[dict(groups_from_to=(0, groups - 1), angular_quadrature=quad,
                        allow_cycles=sweep == "AAH", inner_linear_method="petsc_gmres",
                        l_abs_tol=1e-13, l_max_its=150)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=source.tolist())],
        boundary_conditions=[dict(name=name, type="reflecting")
                             for name in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")],
        options=dict(save_angular_flux=True, fused_aao_sweep=fused,
                     verbose_inner_iterations=False, verbose_outer_iterations=False),
    )
    solver = TransientSolver(problem=problem, dt=0.1, theta=0.5, initial_state="zero",
                             max_ags_iterations=10, ags_tolerance=1e-12, verbose=False)
    solver.Initialize()
    expected = np.zeros(groups)
    flux_error = angular_error = balance_error = 0.0
    for dt, theta in ((0.1, 1.0), (0.07, 0.5), (0.09, 0.7)):
        tau = inv_v / (theta * dt)
        stage = (source + tau * expected) / (sigma + tau)
        expected += (stage - expected) / theta
        solver.SetTimeStep(dt)
        solver.SetTheta(theta)
        solver.Advance()

        phi = np.asarray(problem.GetPhiNewLocal()).reshape(-1, groups)
        psi = np.asarray(problem.GetPsi()[0]).reshape(-1, groups)
        if not solver.IsConverged() or not (np.isfinite(phi).all() and np.isfinite(psi).all()):
            raise RuntimeError("The transient hex solve did not converge to finite flux.")
        flux_error = max(flux_error, np.max(np.abs(phi / expected - 1.0)))
        angular_error = max(angular_error, np.max(np.abs(psi * sum(quad.weights) / expected - 1.0)))

        balance = solver.ComputeBalanceTable()
        relative_balance = abs(balance["inventory_residual"] / balance["actual_inventory_change"])
        if not np.isfinite(relative_balance):
            raise RuntimeError("The transient hex solve produced a nonfinite inventory balance.")
        balance_error = max(balance_error, relative_balance)

    # Three solves at 1e-13 absolute residual and theta >= 1/2 allow a 1e-10
    # relative tolerance at the smallest endpoint, which is above 0.04.
    Log(f"TD_HEX_ROW_PHI_RELERR {flux_error:.12e}")
    Log(f"TD_HEX_ROW_PSI_RELERR {angular_error:.12e}")
    Log(f"TD_HEX_ROW_BALANCE_RELERR {balance_error:.12e}")


if __name__ == "__main__":
    check()
