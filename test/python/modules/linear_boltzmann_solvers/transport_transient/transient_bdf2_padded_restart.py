#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Continue BDF2 after two steps with one triangle per rank and one group per block.

Each P0 block holds three nodal values, so a SIMD width above one pads the first block.
The file holds just six unknowns per rank. Reflecting walls and a uniform unit source
give a spatially constant solution. For simple_2g_downscatter_td.cxs the balance is
D dphi/dt + A phi = (1, 1), with D = diag(1/v) and A = total minus inscattering.
The first step uses backward Euler and the next two use constant-step BDF2.
PWLD and the quadrature represent this isotropic solution exactly. A 1e-10 absolute
tolerance allows for iterative errors at 1e-13 and roundoff in the three steps.
"""

from mpi4py import MPI
import numpy as np

from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.context import Log
from pyopensn.mesh import FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def reference(dt):
    d = np.diag([0.5, 2.0]) / dt
    a = np.array([[1.0, 0.0], [-0.5, 0.8]])
    q = np.ones(2)
    previous = np.zeros(2)
    current = np.linalg.solve(a + d, q)
    for _ in range(2):
        rhs = q + d @ (2.0 * current - 0.5 * previous)
        previous, current = current, np.linalg.solve(a + 1.5 * d, rhs)
    return current


def solve(grid, xs, dt, stop, **restart):
    quad = GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=8, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        time_dependent=True,
        sweep_type="AAH",
        groupsets=[
            dict(groups_from_to=[g, g], angular_quadrature=quad, allow_cycles=True,
                 inner_linear_method="petsc_gmres", l_abs_tol=1.0e-13, l_max_its=100)
            for g in range(2)
        ],
        xs_map=[dict(block_ids=[0], xs=xs)],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0, 1.0])],
        boundary_conditions=[
            dict(name=face, type="reflecting") for face in ("xmin", "xmax", "ymin", "ymax")
        ],
        options=dict(save_angular_flux=True, verbose_inner_iterations=False,
                     verbose_outer_iterations=False, **restart),
    )
    initial = {} if "read_restart_path" in restart else dict(initial_state="zero")
    solver = TransientSolver(problem=problem, dt=dt, stop_time=stop, time_scheme="bdf2",
                             verbose=False, **initial)
    solver.Initialize()
    solver.Execute()
    return np.array(problem.GetPhiNewLocal()).reshape(3, 2)


if __name__ == "__main__":
    mesh = FromFileMeshGenerator(
        filename="../../../../assets/mesh/two_triangles_unit_square.msh",
        partitioner=KBAGraphPartitioner(nx=2, ny=1, nz=1, xcuts=[0.5]),
    ).Execute()
    mesh.SetOrthogonalBoundaries()
    mesh.SetUniformBlockID(0)
    material = MultiGroupXS()
    material.LoadFromOpenSn("../../../../assets/xs/simple_2g_downscatter_td.cxs")
    dt = 0.1
    full = solve(mesh, material, dt, 0.3)
    solve(mesh, material, dt, 0.2, restart_writes_enabled=True, write_restart_path="padded_")
    resumed = solve(mesh, material, dt, 0.3, read_restart_path="padded_")
    expected = reference(dt)
    comm = MPI.COMM_WORLD
    difference = comm.allreduce(np.max(np.abs(resumed - full)), op=MPI.MAX)
    error = comm.allreduce(np.max(np.abs(np.stack((full, resumed)) - expected)), op=MPI.MAX)
    if comm.rank == 0:
        Log(f"BDF2_PADDED_RESTART_DIFF={difference:.16e}")
        Log(f"BDF2_PADDED_BALANCE_ERROR={error:.16e}")
