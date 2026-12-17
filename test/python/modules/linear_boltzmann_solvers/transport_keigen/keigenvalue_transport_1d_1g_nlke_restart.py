# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Nonlinear k-eigenvalue restarts in a 1D 1G vacuum slab.

A converged power-iteration restart is the solution of the nonlinear problem, so a
nonlinear solve that resumes from it converges in one Newton step and returns the same
eigenvalue. A power iteration that resumes from the nonlinear restart converges within
three iterations. From a flat flux, neither solver converges in that many steps.

SetAdjoint after the restart read zeroes the flux and discards the restart, so the next
nonlinear solve starts from a flat flux with reset_phi0. In one group the adjoint
eigenvalue equals the forward one.
"""

from mpi4py import MPI
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (
    DiscreteOrdinatesProblem,
    NonLinearKEigenSolver,
    PowerIterationKEigenSolver,
)
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
n_cells = 40
nodes = [20.0 * i / n_cells for i in range(n_cells + 1)]
grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
grid.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.LoadFromOpenSn("../../../../assets/xs/simple_fissile.xs")


def problem(**restart):
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            dict(
                groups_from_to=(0, 0),
                angular_quadrature=GLProductQuadrature1DSlab(n_polar=8, scattering_order=0),
                inner_linear_method="petsc_gmres",
                l_abs_tol=1.0e-12,
            )
        ],
        xs_map=[dict(block_ids=[0], xs=xs)],
        options=dict(verbose_inner_iterations=False, verbose_outer_iterations=False, **restart),
    )


def power_iteration(max_iters, **restart):
    solver = PowerIterationKEigenSolver(
        problem=problem(**restart), max_iters=max_iters, k_tol=1.0e-12
    )
    solver.Initialize()
    solver.Execute()
    return solver.GetEigenvalue(), int(solver.IsConverged())


def nonlinear(nl_max_its, **restart):
    solver = NonLinearKEigenSolver(
        problem=problem(**restart), nl_max_its=nl_max_its, nl_abs_tol=1.0e-8
    )
    solver.Initialize()
    solver.Execute()
    return solver.GetEigenvalue(), int(solver.IsConverged())


k_ref, _ = power_iteration(1000, restart_writes_enabled=True, write_restart_path="nlke_restart_pi")
k_nl, nl_converged = nonlinear(
    1,
    read_restart_path="nlke_restart_pi",
    restart_writes_enabled=True,
    write_restart_path="nlke_restart_nl",
)
_, nl_flat_converged = nonlinear(1)
k_pi, pi_converged = power_iteration(3, read_restart_path="nlke_restart_nl")

reset_problem = problem(read_restart_path="nlke_restart_pi")
reset_solver = NonLinearKEigenSolver(problem=reset_problem, nl_abs_tol=1.0e-11)
reset_solver.Initialize()
reset_problem.SetAdjoint(True)
reset_solver.Execute()
k_adjoint = reset_solver.GetEigenvalue()
adjoint_converged = int(reset_solver.IsConverged())
_, pi_flat_converged = power_iteration(3)

if comm.rank == 0:
    print(f"NLKE_RESTART_CONVERGED {nl_converged}")
    print(f"NLKE_FLAT_CONVERGED {nl_flat_converged}")
    print(f"NLKE_RESTART_K_ERROR {abs(k_nl - k_ref):.6e}")
    print(f"PI_FROM_NLKE_CONVERGED {pi_converged}")
    print(f"PI_FLAT_CONVERGED {pi_flat_converged}")
    print(f"PI_FROM_NLKE_K_ERROR {abs(k_pi - k_ref):.6e}")
    print(f"ADJOINT_AFTER_RESET_CONVERGED {adjoint_converged}")
    print(f"ADJOINT_AFTER_RESET_K_ERROR {abs(k_adjoint - k_ref):.6e}")
