#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""CMFD with a coarse linear solver that never converges skips every correction for that reason.

petsc_options replace the automatic LU with GMRES limited to zero iterations, so no coarse linear
solve is accepted by its backward-error test. That includes the solve of the M-matrix witness
y = A^-1 1 that certifies the coarse operator. A witness from a rejected solve decides nothing
about the operator, so every skip must be reported as coarse_linear_solve_not_converged, not as an
operator that is not certified. The log must contain the persistent-skip warning with that reason.

Once the last three updates were all skipped, the power iteration may converge unaccelerated. It
must then reach the eigenvalue of an unaccelerated power iteration on the same problem. Both stop
at a relative k change of 1e-11, so the two eigenvalues agree to well below 1e-8.
"""
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import CMFDAcceleration, DiscreteOrdinatesProblem
    from pyopensn.solver import PowerIterationKEigenSolver
    from pyopensn.xs import MultiGroupXS

ASSETS = "../../../../assets/xs/"
NAME = "failing_coarse_"
FAILING_COARSE_SOLVER = (f"-{NAME}ksp_type gmres -{NAME}ksp_max_it 0 -{NAME}pc_type jacobi")


def solve(cmfd):
    """Return the eigenvalue, the convergence flag and the CMFD correction counts."""
    grid = OrthogonalMeshGenerator(node_sets=[[0.5 * i for i in range(21)]]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(ASSETS + "simple_fissile_1g.xs")
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=1,
        groupsets=[dict(groups_from_to=(0, 0),
                        angular_quadrature=GLProductQuadrature1DSlab(n_polar=8,
                                                                     scattering_order=0),
                        inner_linear_method="petsc_gmres", l_max_its=100, l_abs_tol=1e-12)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        options=dict(verbose_inner_iterations=False, verbose_outer_iterations=False))
    options = dict(problem=problem, max_iters=500, k_tol=1e-11, fission_source_tol=1e-9)
    acceleration = None
    if cmfd:
        acceleration = CMFDAcceleration(problem=problem, name=NAME, coarse_mesh="identity",
                                        petsc_options=FAILING_COARSE_SOLVER)
        options["acceleration"] = acceleration
    solver = PowerIterationKEigenSolver(**options)
    solver.Initialize()
    solver.Execute()
    applied = acceleration.GetNumAppliedCorrections() if acceleration else 0
    skipped = acceleration.GetNumSkippedCorrections() if acceleration else 0
    return solver.GetEigenvalue(), solver.IsConverged(), applied, skipped


if __name__ == "__main__":
    k_pi, converged_pi, _, _ = solve(cmfd=False)
    k_cmfd, converged_cmfd, applied, skipped = solve(cmfd=True)
    if rank == 0:
        print(f"CMFD_FAILING_SOLVER_CONVERGED {int(converged_pi and converged_cmfd)}")
        print(f"CMFD_FAILING_SOLVER_APPLIED {applied}")
        print(f"CMFD_FAILING_SOLVER_ALL_SKIPPED {int(skipped > 0 and applied == 0)}")
        print(f"CMFD_FAILING_SOLVER_K_DIFFERENCE {abs(k_cmfd - k_pi):.3e}")
