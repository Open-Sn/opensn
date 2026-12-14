#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Cellwise current balance for SMM with discontinuous diffusion functions.

Use four one-centimetre cells, vacuum ends, S4 and unit total, absorption
and production cross sections. On every interior face the current contains
minus the average of the tensor divergence, in addition to the MIP penalty
and the diffusion flux. S2 would miss a sign error because mu**2 = 1/3
makes its tensor correction zero. A global balance alone cannot detect it
either, since the current cancels between the two adjacent cells.
"""
import numpy as np

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver, SMMAcceleration
from pyopensn.xs import MultiGroupXS


if __name__ == "__main__":
    grid = OrthogonalMeshGenerator(node_sets=[[0., 1., 2., 3., 4.]]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/simple_fissile_1g.xs")
    quad = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quad,
                        inner_linear_method="classic_richardson", l_max_its=3, l_abs_tol=1.0e-13)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        options=dict(save_angular_flux=True, verbose_inner_iterations=False,
                     verbose_outer_iterations=False),
    )
    acceleration = SMMAcceleration(problem=problem, sdm="pwld", pi_k_tol=1.0e-13, pi_max_its=150,
                                   l_abs_tol=1.0e-13)
    solver = PowerIterationKEigenSolver(problem=problem, acceleration=acceleration,
                                        k_tol=1.0e-12, fission_source_tol=1.0e-12, max_iters=100)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("SMM did not converge")

    # SMM normalizes the low-order solution after the update. Compare both
    # fields at unit production, the integral of the scalar flux here.
    phi = np.asarray(problem.GetPhiNewLocal()).reshape(4, 2)
    psi = np.asarray(problem.GetPsi()[0]).reshape(4, 2, 4)
    mu = np.array([d.z for d in quad.omegas])
    w = np.array(quad.weights)
    phi = phi / (0.5 * phi.sum())
    psi = psi / (0.5 * (psi @ w).sum())
    tensor = psi @ (w * (mu**2 - 1.0 / 3.0))
    factor = w @ abs(mu)
    boundary = factor * phi + psi @ (w * (abs(mu) - factor))

    # D = 1/3, h_perp = h/2 and the MIP penalty is 4*D/h_perp.
    gradient = (phi[:, 1] - phi[:, 0]) / 3.0 + tensor[:, 1] - tensor[:, 0]
    jump = phi[:-1, 1] - phi[1:, 0]
    current = np.empty(5)
    current[0] = -boundary[0, 0]
    current[1:-1] = (8.0 / 3.0) * jump - 0.5 * (gradient[:-1] + gradient[1:])
    current[-1] = boundary[-1, 1]
    balance = np.diff(current) + (1.0 - 1.0 / solver.GetEigenvalue()) * phi.mean(axis=1)
    worst = np.max(np.abs(balance))
    print(f"SMMCellResidual={worst:.12e}")
