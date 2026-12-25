#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Convergence rate of classic Richardson with WGDSA between opposing reflecting boundaries.

The sweep lags the incoming flux of one boundary of each reflecting pair. WGDSA gives the change of
that flux to its diffusion correction as a boundary current J, and then corrects the lagged flux
itself with delta phi - 3/2 mu J. If the term with J is missing, an error that is smooth along the
boundary decays by only about 0.43 per iteration.

Cases, one group with sigma_t = 1 and all faces reflecting:
  slab    20 mean free paths, 80 cells, scattering ratio 0.99, source in one quarter
  square  10 x 10 mean free paths, 10 x 10 cells, scattering ratio 0.5, source in one corner

Reference: the same discrete problem solved by GMRES without acceleration to 1e-12, so the reference
does not depend on WGDSA. Each case runs exactly 12 iterations from zero. The error is the largest
error of the scalar flux relative to its largest value.

Measured errors: 9.5e-9 (slab) and 5.2e-8 (square) with the term, and 2.3e-7 and 7.5e-7 without it.
The bound of 1.5e-7 on the largest error lies between the two.

Check:
  DSA_REFLECTING_RATE_ERROR  the largest error over the cases
"""

import os
import sys

import numpy as np
from mpi4py import MPI

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY, GLProductQuadrature1DSlab
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
sweep_type = globals().get("sweep_type", "AAH")
NUM_ITERATIONS = 12


def solve(dim, width, num_cells, ratio, accelerated):
    nodes = [width * i / num_cells for i in range(num_cells + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes] * dim).Execute()
    grid.SetUniformBlockID(0)
    if dim == 1:
        corner = RPPLogicalVolume(infx=True, infy=True, zmin=0.0, zmax=width / 4)
        quadrature = GLProductQuadrature1DSlab(n_polar=8, scattering_order=0)
        names = ("zmin", "zmax")
    else:
        corner = RPPLogicalVolume(xmin=0.0, xmax=width / 4, ymin=0.0, ymax=width / 3, infz=True)
        quadrature = GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=16, scattering_order=0)
        names = ("xmin", "xmax", "ymin", "ymax")
    grid.SetBlockIDFromLogicalVolume(corner, 1, True)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=ratio)
    if accelerated:
        # The tolerance is out of reach, so the solve runs all iterations.
        inner = dict(inner_linear_method="classic_richardson", l_abs_tol=1.0e-17,
                     l_max_its=NUM_ITERATIONS, apply_wgdsa=True, wgdsa_l_abs_tol=1.0e-12,
                     wgdsa_l_max_its=500)
    else:
        inner = dict(inner_linear_method="petsc_gmres", l_abs_tol=1.0e-12, l_max_its=1000,
                     gmres_restart_interval=100)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        sweep_type=sweep_type,
        groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quadrature, **inner)],
        xs_map=[dict(block_ids=[0, 1], xs=xs)],
        volumetric_sources=[VolumetricSource(block_ids=[1], group_strength=[1.0])],
        boundary_conditions=[dict(name=name, type="reflecting") for name in names],
        options=dict(verbose_inner_iterations=False),
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    return np.array(problem.GetPhiNewLocal())


if __name__ == "__main__":
    max_error = 0.0
    for name, case in (("slab", (1, 20.0, 80, 0.99)), ("square", (2, 10.0, 10, 0.5))):
        reference = solve(*case, accelerated=False)
        phi = solve(*case, accelerated=True)
        error = comm.allreduce(np.max(np.abs(phi - reference)), op=MPI.MAX)
        error /= comm.allreduce(np.max(np.abs(reference)), op=MPI.MAX)
        max_error = max(max_error, error)
        if comm.rank == 0:
            print(f"{name}: relative error after {NUM_ITERATIONS} iterations = {error:.3e}")
    if comm.rank == 0:
        print(f"DSA_REFLECTING_RATE_ERROR={max_error:.6e}")
