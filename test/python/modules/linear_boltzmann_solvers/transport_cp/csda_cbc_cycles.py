#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""CBC sweeps carry the CSDA energy slopes through cyclic dependencies.

The sweep graph of the mesh has cycles, so the sweep lags some interior faces. On one rank these
are local faces, and on four ranks they are faces between ranks. Ordinary and lagged messages are
split at 1024 bytes, and each rank may post one send at a time.

1. An isotropic flux enters through xmin, and the other boundaries are vacuum. The solution varies
   in space and angle, so a slope at a wrong node or direction changes it. The scalar flux and the
   integral of the conservative energy deposition, which contains the slope, must match an AAH
   solve. Agreement does not show that both are right, so the CBC particle and energy balances
   must also close. AAH and CBC lag different faces, but the converged solution does not depend on
   the lagged faces. GMRES converges to 1e-12, so allow 1e-9.
2. All boundaries reflect and the source is uniform, with Richardson and WGDSA. The solution is
   uniform in space and angle and satisfies the discrete equations of an infinite medium. The
   reference solves these equations for the flux and the slope of each group. WGDSA also corrects
   the lagged angular fluxes and slopes. Allow 1e-9 for an iterative tolerance of 1e-12.
"""

from pathlib import Path

import numpy as np

from mpi4py import MPI

from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.context import Log
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
ASSETS = Path("../../../../assets")
BOUNDARIES = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")

# Data of cepxs_synthetic_csda_3g.bxslib. Rows of TRANSFER are the arrival groups.
WIDTHS = np.array([1.0, 1.0, 1.0])
SIGMA_T = np.array([1.0, 1.2, 1.5])
STOPPING = np.array([0.4, 0.3, 0.2])
TRANSFER = np.array([[0.20, 0.0, 0.0], [0.10, 0.15, 0.0], [0.03, 0.12, 0.10]])
SOURCE = [1.0, 0.0, 0.0]


def make_grid():
    if comm.size == 4:
        # The cuts put the cells of every cycle on different ranks.
        partitioner = KBAGraphPartitioner(nx=4, ny=1, xcuts=[-0.67, -0.6242, 0.6266])
    elif comm.size == 1:
        partitioner = KBAGraphPartitioner()
    else:
        raise ValueError("Use one or four MPI ranks.")
    mesh = ASSETS / "mesh" / "square2x2_partition_cyclic3.obj"
    grid = ExtruderMeshGenerator(
        inputs=[FromFileMeshGenerator(filename=str(mesh))],
        layers=[dict(z=1.6, n=4)],
        partitioner=partitioner,
    ).Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)
    return grid


def solve(grid, xs, sweep_type, infinite):
    """Return the local scalar flux, the deposited energy, and the larger balance residual."""
    if infinite:
        boundaries = [dict(name=name, type="reflecting") for name in BOUNDARIES]
        sources = [VolumetricSource(block_ids=[0], group_strength=SOURCE)]
    else:
        boundaries = [dict(name="xmin", type="isotropic", group_strength=SOURCE)]
        sources = []
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=3,
        groupsets=[dict(
            groups_from_to=(0, 2),
            angular_quadrature=GLCProductQuadrature3DXYZ(
                n_polar=4, n_azimuthal=8, scattering_order=0),
            angle_aggregation_type="polar",
            allow_cycles=True,
            inner_linear_method="classic_richardson" if infinite else "petsc_gmres",
            apply_wgdsa=infinite,
            l_abs_tol=1e-12,
            l_max_its=1000,
        )],
        xs_map=[dict(block_ids=[0], xs=xs)],
        volumetric_sources=sources,
        boundary_conditions=boundaries,
        sweep_type=sweep_type,
        options=dict(csda_enabled=True, verbose_inner_iterations=False,
                     max_mpi_message_size=1024, max_mpi_outstanding_sends=1),
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError(f"The {sweep_type} solve did not converge.")
    integral = FieldFunctionInterpolationVolume()
    integral.SetOperationType("sum")
    integral.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, infz=True))
    integral.AddFieldFunction(problem.CreateFieldFunction("deposition", "csda_energy_deposition"))
    integral.Execute()
    balance = solver.ComputeBalanceTable()
    # max() can drop a NaN, but np.max() keeps it.
    residual = np.max(np.abs([balance["csda_particle_balance"], balance["csda_energy_balance"]]))
    return np.array(problem.GetPhiNewLocal()), integral.GetValue(), residual


def infinite_medium_flux():
    """Solve the equations of a uniform cell for the flux and slope of each group."""
    matrix = np.zeros((6, 6))
    matrix[:3, :3] = np.diag(SIGMA_T) - TRANSFER
    matrix[3:, 3:] = np.diag(SIGMA_T)
    for g in range(3):
        # The current S (phi / dE - slope) leaves group g and enters group g + 1.
        current = np.zeros(6)
        current[g] = STOPPING[g] / WIDTHS[g]
        current[3 + g] = -STOPPING[g]
        matrix[g] += current
        matrix[3 + g, g] += 3.0 * STOPPING[g] / WIDTHS[g] ** 2
        matrix[3 + g, 3 + g] += 3.0 * STOPPING[g] / WIDTHS[g]
        if g < 2:
            matrix[g + 1] -= current
            matrix[4 + g] -= 3.0 / WIDTHS[g + 1] * current
    return np.linalg.solve(matrix, np.array(SOURCE + [0.0] * 3))[:3]


def global_max(value):
    # max() can drop a NaN, so a nonfinite error counts as infinite.
    return comm.allreduce(float(value) if np.isfinite(value) else np.inf, op=MPI.MAX)


if __name__ == "__main__":
    grid = make_grid()
    xs = MultiGroupXS()
    xs.LoadFromCEPXS(str(ASSETS / "xs" / "cepxs_synthetic_csda_3g.bxslib"),
                     material_id=0, csda_format=True)

    aah_phi, aah_deposition, _ = solve(grid, xs, "AAH", infinite=False)
    cbc_phi, cbc_deposition, balance_error = solve(grid, xs, "CBC", infinite=False)
    difference = global_max(np.max(np.abs(cbc_phi - aah_phi))) / global_max(np.max(aah_phi))
    difference = max(difference, global_max(abs(cbc_deposition / aah_deposition - 1.0)))

    phi, _, _ = solve(grid, xs, "CBC", infinite=True)
    exact_error = global_max(np.max(np.abs(phi.reshape(-1, 3) / infinite_medium_flux() - 1.0)))

    if comm.rank == 0:
        Log(f"CSDA_CBC_AAH_DIFFERENCE={difference:.12e}")
        Log(f"CSDA_CBC_BALANCE_ERROR={balance_error:.12e}")
        Log(f"CSDA_CBC_INFINITE_MEDIUM_ERROR={exact_error:.12e}")
