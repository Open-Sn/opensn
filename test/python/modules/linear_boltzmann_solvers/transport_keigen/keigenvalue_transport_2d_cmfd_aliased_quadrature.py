#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""CMFD requires a quadrature that integrates the harmonics of the scattering source exactly.

The coarse balance models scattering with the zeroth moment only. It is the restriction of the
transport balance only if the angular integral of the discrete source, row 0 of D^T M applied to
the source moments, is its zeroth moment. A product quadrature with one polar level per
hemisphere puts both polar directions at mu = 1/sqrt(3), so the sphere integral of the
harmonic (4, 0) becomes (2 * 4 + 1) P_4(1/sqrt(3)) = 9 * (-7/18) = -3.5 instead of zero. With P4
scattering the transport balance then contains the moment-(4, 0) scattering source, which the
coarse balance omits, and CMFD would converge to another eigenvalue. Setup must reject this
quadrature and report |(D^T M)_0j| = 3.5.

With two polar levels per hemisphere the Gauss-Legendre rule integrates every P_l(mu) through
degree 7, so row 0 is exact although the products of harmonics, which reach degree 8, are not:
OpenSn warns that D^T M is not the identity, and CMFD is valid. Its eigenvalue must then equal
that of an unaccelerated power iteration on the same discretization. Both stop at a relative k
change of 1e-11 with the inner solves converged to 1e-12, so the two eigenvalues agree to well
below 1e-8 unless CMFD converges to another fixed point.

The check covers the scattering source that transport uses, whose order is the smaller of the
cross-section and quadrature orders. The one-polar-level quadrature with scattering order 3
integrates P_l(mu) through degree 3 exactly, and transport truncates the P4 data to P3, so setup
must accept it, and CMFD must again reproduce the unaccelerated eigenvalue of that problem.

The problems set allow_quadrature_aliasing, because the problem's own check would otherwise reject
the first quadrature before CMFD does.

The one-group cross section is written into the working directory: a fissile medium with
k_inf = 1 and P4 scattering with the Henyey-Greenstein moments sigma_s,l = 0.6 * 0.5^l.
"""
import os
import re
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import CMFDAcceleration, DiscreteOrdinatesProblem
from pyopensn.solver import PowerIterationKEigenSolver
from pyopensn.xs import MultiGroupXS

XS_FILE = "cmfd_aliased_quadrature_p4.xs"
SCATTERING_ORDER = 4


def write_cross_section():
    """Write the P4 fissile cross section on rank 0."""
    if rank == 0:
        moments = "\n".join(f"M_GFROM_GTO_VAL {ell} 0 0 {0.6 * 0.5 ** ell}"
                            for ell in range(SCATTERING_ORDER + 1))
        with open(XS_FILE, "w") as f:
            f.write(f"""NUM_GROUPS 1
NUM_MOMENTS {SCATTERING_ORDER + 1}
NUM_PRECURSORS 0

SIGMA_T_BEGIN
0 1.0
SIGMA_T_END

SIGMA_F_BEGIN
0 0.2
SIGMA_F_END

NU_PROMPT_BEGIN
0 2.0
NU_PROMPT_END

CHI_PROMPT_BEGIN
0 1.0
CHI_PROMPT_END

TRANSFER_MOMENTS_BEGIN
{moments}
TRANSFER_MOMENTS_END
""")
    MPI.COMM_WORLD.Barrier()


def make_problem(n_polar, scattering_order=SCATTERING_ORDER):
    """A 4 x 4 cm square with reflection at x = 0 and y = 0 and vacuum elsewhere."""
    nodes = [0.5 * i for i in range(9)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(XS_FILE)
    return DiscreteOrdinatesProblem(
        mesh=grid, num_groups=1,
        groupsets=[dict(
            groups_from_to=(0, 0),
            angular_quadrature=GLCProductQuadrature2DXY(
                n_polar=n_polar, n_azimuthal=16, scattering_order=scattering_order),
            inner_linear_method="petsc_gmres", l_max_its=500, l_abs_tol=1e-12)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        boundary_conditions=[dict(name="xmin", type="reflecting"),
                             dict(name="ymin", type="reflecting")],
        options=dict(verbose_inner_iterations=False, verbose_outer_iterations=False,
                     allow_quadrature_aliasing=True))


def solve(n_polar, cmfd, scattering_order=SCATTERING_ORDER):
    """Return the eigenvalue and whether the power iteration converged."""
    problem = make_problem(n_polar, scattering_order)
    options = dict(problem=problem, max_iters=2000, k_tol=1e-11, fission_source_tol=1e-9)
    if cmfd:
        options["acceleration"] = CMFDAcceleration(problem=problem, coarse_mesh="identity")
    solver = PowerIterationKEigenSolver(**options)
    solver.Initialize()
    solver.Execute()
    return solver.GetEigenvalue(), solver.IsConverged()


if __name__ == "__main__":
    write_cross_section()

    rejected = 0
    aliasing = -1.0
    try:
        solve(2, cmfd=True)
    except Exception as error:  # Setup rejects the quadrature with a validation error.
        match = re.search(r"largest \|\(D\^T M\)_0j\| = ([0-9.eE+-]+)", str(error))
        if match:
            rejected = 1
            aliasing = float(match.group(1))

    k_pi, converged_pi = solve(4, cmfd=False)
    k_cmfd, converged_cmfd = solve(4, cmfd=True)
    k_pi_p3, converged_pi_p3 = solve(2, cmfd=False, scattering_order=3)
    k_cmfd_p3, converged_cmfd_p3 = solve(2, cmfd=True, scattering_order=3)

    if rank == 0:
        print(f"CMFD_ALIASED_QUADRATURE_REJECTED {rejected}")
        print(f"CMFD_ALIASED_QUADRATURE_ZEROTH_ROW {aliasing:.12f}")
        print(f"CMFD_ALIASED_QUADRATURE_CONVERGED {int(converged_pi and converged_cmfd)}")
        print(f"CMFD_ALIASED_QUADRATURE_K_DIFFERENCE {abs(k_cmfd - k_pi):.3e}")
        print(f"CMFD_ALIASED_QUADRATURE_K {k_cmfd:.10f}")
        print(f"CMFD_ALIASED_QUADRATURE_P3_CONVERGED {int(converged_pi_p3 and converged_cmfd_p3)}")
        print(f"CMFD_ALIASED_QUADRATURE_P3_K_DIFFERENCE {abs(k_cmfd_p3 - k_pi_p3):.3e}")
