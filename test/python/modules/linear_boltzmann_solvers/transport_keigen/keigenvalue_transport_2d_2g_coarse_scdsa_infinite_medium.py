#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D two-group infinite medium with coarse-mesh SCDSA.

A 6 cm x 6 cm box of one material with reflecting boundaries on all sides is an infinite medium,
so k must equal k_inf, the largest eigenvalue of (T - S)^-1 F of the cross sections. The material
(cmfd_material_a_2g.xs) has upscatter and fission in both groups. Opposing reflecting boundaries
make the sweep lag the incoming angular fluxes, so the test also covers the surface residual of
the lagged fluxes, without which the correction is wrong. The coarse mesh is a Cartesian overlay
of 3 x 2 cells, each of 4 x 6 fine cells. With two ranks the partition cuts coarse cells. The
coarse cells are 2 to 6 mean free paths thick, and the accelerator would split the thicker ones.
The test keeps them (max_coarse_cell_mfp 0), so that the sweep-ratio bound below still tells a
correction with the surface residual from one without it.

Options: sweeps (sweeps per update, 1 or 2) and adjoint (True or False). The adjoint problem has
the same k_inf.
"""

import os
import sys

import numpy as np

if "opensn_console" not in globals():
    from mpi4py import MPI
    size = MPI.COMM_WORLD.size
    rank = MPI.COMM_WORLD.rank
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLCProductQuadrature2DXY
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import CoarseSCDSAAcceleration, DiscreteOrdinatesProblem
    from pyopensn.solver import PowerIterationKEigenSolver
    from pyopensn.xs import MultiGroupXS


def get_option(name, default):
    return globals().get(name, default)


if __name__ == "__main__":
    sweeps = int(get_option("sweeps", 1))
    adjoint = bool(get_option("adjoint", False))

    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/cmfd_material_a_2g.xs")

    # The cross sections of the asset. S[g, gp] is the transfer from gp to g.
    sigma_t = np.array([1.0, 2.0])
    transfer = np.array([[0.6, 0.02], [0.1, 1.8]])
    chi = np.array([0.8, 0.2])
    nu_sigma_f = np.array([0.2, 0.1])
    # Guard against a change of the asset: its absorption is sigma_t minus the out-scatter.
    assert np.allclose(np.array(xs.sigma_a), sigma_t - transfer.sum(axis=0), rtol=0, atol=1e-12)
    k_inf = max(np.linalg.eigvals(
        np.linalg.solve(np.diag(sigma_t) - transfer, np.outer(chi, nu_sigma_f))).real)

    nodes = [0.5 * i for i in range(13)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)

    def make_problem():
        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=2,
            groupsets=[
                {
                    "groups_from_to": (0, 1),
                    "angular_quadrature": GLCProductQuadrature2DXY(
                        n_polar=2, n_azimuthal=4, scattering_order=0
                    ),
                    "inner_linear_method": "classic_richardson",
                    "l_max_its": 1,
                    "l_abs_tol": 1.0e-12,
                }
            ],
            xs_map=[{"block_ids": [0], "xs": xs}],
            boundary_conditions=[
                {"name": name, "type": "reflecting"} for name in ["xmin", "xmax", "ymin", "ymax"]
            ],
            options={
                "verbose_inner_iterations": False,
                "verbose_outer_iterations": False,
                "adjoint": adjoint,
            },
        )

    reference = PowerIterationKEigenSolver(problem=make_problem(), max_iters=2000, k_tol=1.0e-11)
    reference.Initialize()
    reference.Execute()

    problem = make_problem()
    acceleration = CoarseSCDSAAcceleration(
        problem=problem,
        coarse_mesh={"type": "cartesian", "x_edges": [0.0, 2.0, 4.0, 6.0],
                     "y_edges": [0.0, 3.0, 6.0]},
        max_coarse_cell_mfp=0.0,
    )
    solver = PowerIterationKEigenSolver(
        problem=problem,
        acceleration=acceleration,
        sweeps_per_update=sweeps,
        max_iters=500,
        k_tol=1.0e-11,
    )
    solver.Initialize()
    solver.Execute()

    k = solver.GetEigenvalue()
    if rank == 0:
        print(f"Python k_inf: {k_inf:.12f}")
        print(f"Python k-eigenvalue: {k:.12f}")
        print(f"Python k_inf error: {abs(k - k_inf):.3e}")
        print(f"Python converged: {int(solver.IsConverged())}")
        print(f"Python skipped corrections: {acceleration.GetNumSkippedCorrections()}")
        print(f"Python coarse cells: {acceleration.GetNumCoarseCells()}")
        # Unaccelerated PI needs about 425 sweeps and coarse SCDSA about 80, a ratio of 0.18.
        # Without the surface residual of the lagged reflecting fluxes the ratio is 0.34, so the
        # bound 0.25 fails a correction that misses that residual even though it still converges.
        accelerates = solver.GetNumSweeps() < 0.25 * reference.GetNumSweeps()
        print(f"Python accelerates: {int(accelerates)}")
        print(f"Python sweep ratio: {solver.GetNumSweeps() / reference.GetNumSweeps():.3f}")
