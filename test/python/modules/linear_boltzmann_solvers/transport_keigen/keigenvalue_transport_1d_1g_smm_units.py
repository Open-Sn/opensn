#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""An S4 slab expressed in cm and km must have identical k and layer production.

The second cell has width 6.9e-7 km. Its two distinct endpoints are
closer than 1e-6 in one unit system. Shared vertices must map to the
same physical endpoint on either side, including across partitions.
"""
import numpy as np
from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.post import VolumePostprocessor
from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver, SMMAcceleration
from pyopensn.xs import MultiGroupXS


def solve(sdm, cm_per_unit):
    z = np.array([0.0, 0.78, 0.849, 2.069, 2.639]) / cm_per_unit
    grid = OrthogonalMeshGenerator(node_sets=[z.tolist()]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/simple_fissile_1g.xs")
    xs.Scale(cm_per_unit)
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
    acceleration = SMMAcceleration(problem=problem, sdm=sdm, pi_k_tol=1.0e-13, pi_max_its=250,
                                   l_abs_tol=1.0e-13)
    solver = PowerIterationKEigenSolver(
        problem=problem, acceleration=acceleration,
        k_tol=1.0e-12, fission_source_tol=1.0e-12, max_iters=250,
    )
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise ArithmeticError("SMM did not converge")

    layers = [RPPLogicalVolume(infx=True, infy=True, zmin=a, zmax=b) for a, b in zip(z, z[1:])]
    tally = VolumePostprocessor(problem=problem, logical_volumes=layers, value_type="integral",
                                xs_multiplier="nu_sigma_f")
    tally.Execute()
    production = np.asarray(tally.GetValue()).ravel()
    result = np.r_[solver.GetEigenvalue(), production / production.sum()]
    if not np.isfinite(result).all():
        raise ArithmeticError("Non-finite SMM result")
    return result


if __name__ == "__main__":
    worst = max(np.max(np.abs(solve(sdm, 1.0) - solve(sdm, 1.0e5))) for sdm in ("pwlc", "pwld"))
    if MPI.COMM_WORLD.rank == 0:
        print(f"SMMUnitError={worst:.12e}")
