#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""CMFD accepts or rejects a coarse linear solve independently of the unit of length.

Multiplying every length by s and dividing every cross section by s gives the same problem in
another unit of length. The optical thicknesses and the eigenvalue do not change, and neither do
the iterates, up to a common factor. In two dimensions the rows of the coarse operator of an active
group are multiplied by s, as are the right-hand sides, so the backward error of a coarse solve,
|r| / (|A| |x| + |b|), is the same in both units when |A| is the norm of those rows.

Group 0 multiplies. Nothing feeds group 1, which only scatters, so it is inactive and has identity
rows in the coarse operator. They do not change with s. If |A| counted them, they would dominate
it for s = 1e-6 by a factor of about 1e6, and the test would accept every solve in that unit.

The coarse solver is GMRES limited to two iterations, set through petsc_options. It does not solve
the coarse systems: the test rejects its solves even with a relative tolerance of 1e-3. The
relative tolerance here is 1e-5, so every correction must be skipped in both units, and the
eigenvalues after the same four power iterations must agree to round-off. A correction from such a
solve changes the eigenvalue of the fourth iteration by more than 10%.
"""

from mpi4py import MPI

from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import CMFDAcceleration, DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.xs import MultiGroupXS

WEAK_COARSE_SOLVER = "-ksp_type gmres -ksp_max_it 2 -pc_type jacobi -ksp_rtol 1e-5"
POWER_ITERATIONS = 4


def material(name, scale):
    """Write and read the cross sections of the unit of length `scale` cm."""
    if MPI.COMM_WORLD.rank == 0:
        with open(f"{name}.xs", "w") as f:
            f.write("NUM_GROUPS 2\nNUM_MOMENTS 1\n")
            f.write(f"SIGMA_T_BEGIN\n0 {1. / scale!r}\n1 {1. / scale!r}\nSIGMA_T_END\n")
            f.write(f"SIGMA_F_BEGIN\n0 {.05 / scale!r}\n1 0.0\nSIGMA_F_END\n")
            f.write(f"PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 0 {.12 / scale!r}\n"
                    "PRODUCTION_MATRIX_END\n")
            f.write("TRANSFER_MOMENTS_BEGIN\n")
            f.write(f"M_GFROM_GTO_VAL 0 0 0 {.9 / scale!r}\n")
            f.write(f"M_GFROM_GTO_VAL 0 1 1 {.5 / scale!r}\n")
            f.write("TRANSFER_MOMENTS_END\n")
    MPI.COMM_WORLD.barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(f"{name}.xs")
    return xs


def solve(name, scale):
    """Return the eigenvalue and the numbers of applied and skipped corrections."""
    nodes = [scale * i for i in range(9)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    quad = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=4, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=2,
        groupsets=[dict(groups_from_to=(0, 1), angular_quadrature=quad,
                        inner_linear_method="classic_richardson", l_max_its=1, l_abs_tol=1.e-12)],
        xs_map=[dict(block_ids=[0], xs=material(name, scale))],
        options=dict(use_precursors=False, verbose_inner_iterations=False,
                     verbose_outer_iterations=False))
    cmfd = CMFDAcceleration(problem=problem, name=name, coarse_mesh="identity",
                            petsc_options=WEAK_COARSE_SOLVER)
    solver = PowerIterationKEigenSolver(problem=problem, acceleration=cmfd, k_tol=1.e-12,
                                        max_iters=POWER_ITERATIONS)
    solver.Initialize()
    solver.Execute()
    return solver.GetEigenvalue(), cmfd.GetNumAppliedCorrections(), cmfd.GetNumSkippedCorrections()


k_reference, applied_reference, skipped_reference = solve("length_unit_reference", 1.)
k_scaled, applied_scaled, skipped_scaled = solve("length_unit_scaled", 1.e-6)
Log(f"CMFD_LENGTH_UNIT_REFERENCE_SKIPPED {skipped_reference}")
Log(f"CMFD_LENGTH_UNIT_SCALED_SKIPPED {skipped_scaled}")
Log(f"CMFD_LENGTH_UNIT_APPLIED {applied_reference + applied_scaled}")
Log(f"CMFD_LENGTH_UNIT_K_DIFFERENCE {abs(k_scaled - k_reference) / k_reference:.3e}")
