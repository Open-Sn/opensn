#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""S2 slab with a mirror and a vacuum on the same cell.

In S2 both second-moment and boundary corrections vanish. For one element
the PWLC and PWLD low-order equations agree. Check the two weak equations
directly. Interchanging the boundary conditions reverses the eigenmode
without changing k, so checking k alone misses an incorrect face index.
"""
from math import isfinite, sqrt

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver, SMMAcceleration
from pyopensn.xs import MultiGroupXS


def residual(mesh, xs, length, sdm, mirror):
    quad = GLProductQuadrature1DSlab(n_polar=2, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=mesh,
        num_groups=1,
        groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quad,
                        inner_linear_method="classic_richardson", l_max_its=3, l_abs_tol=1.0e-13)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        boundary_conditions=[dict(name=tag, type="reflecting" if j == mirror else "vacuum")
                             for j, tag in enumerate(("zmin", "zmax"))],
        options=dict(save_angular_flux=True, verbose_inner_iterations=False,
                     verbose_outer_iterations=False),
    )
    acceleration = SMMAcceleration(problem=problem, sdm=sdm, pi_k_tol=1.0e-13, pi_max_its=150,
                                   l_abs_tol=1.0e-13)
    solver = PowerIterationKEigenSolver(problem=problem, acceleration=acceleration,
                                        k_tol=1.0e-12, fission_source_tol=1.0e-12, max_iters=80)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("SMM did not converge")

    # sigma_t = sigma_a = nu*sigma_f = 1/cm. The vacuum contributes
    # |mu|*phi = phi/sqrt(3) only to the equation at that endpoint.
    k = solver.GetEigenvalue()
    phi = problem.GetPhiNewLocal()
    mean = (phi[0] + phi[1]) / 2.0
    errors = []
    for j in range(2):
        gradient = (phi[j] - phi[1 - j]) / (3.0 * length)
        reaction = (1.0 - 1.0 / k) * length * (2.0 * phi[j] + phi[1 - j]) / 6.0
        leakage = 0.0 if j == mirror else phi[j] / sqrt(3.0)
        error = abs((gradient + reaction + leakage) / mean)
        if not isfinite(error):
            raise ArithmeticError("Non-finite weak residual")
        errors.append(error)
    return max(errors)


if __name__ == "__main__":
    length = 2.25
    grid = OrthogonalMeshGenerator(node_sets=[[0.0, length]]).Execute()
    grid.SetUniformBlockID(0)
    material = MultiGroupXS()
    material.LoadFromOpenSn("../../../../assets/xs/simple_fissile_1g.xs")
    worst = max(residual(grid, material, length, sdm, mirror)
                for sdm in ("pwld", "pwlc") for mirror in (0, 1))
    print(f"SMMMirrorResidual={worst:.12e}")
