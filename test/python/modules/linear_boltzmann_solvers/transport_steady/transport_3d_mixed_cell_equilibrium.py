#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Check every nodal flux and particle balance on a mixed 3D mesh."""

# The gold is the host AAH result with allow_cycles=True. AAH may lag at rank boundaries and CBC
# only at face cycles, so differences within the iteration tolerance are expected. The uniform
# equilibrium gives zero flux error on each cell type.

import math

from mpi4py import MPI

from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.context import Log
from pyopensn.mesh import FromFileMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


if __name__ == "__main__":
    comm = MPI.COMM_WORLD
    sweep = globals().get("sweep_type", "AAH")
    grid = FromFileMeshGenerator(filename="../../../../assets/mesh/gmsh_hybrid_v22.msh").Execute()
    grid.SetUniformBlockID(0)
    grid.SetUniformBoundaryID("outside")

    # For matching isotropic inflow, Q_g = sigma_t,g * phi_g gives a constant PWLD solution.
    num_groups = 17
    expected = [1.0 + g / num_groups for g in range(num_groups)]
    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/absorber_17g_td.cxs")
    source = [phi * (1.0 + g / 256.0) for g, phi in enumerate(expected)]

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=num_groups,
        sweep_type=sweep,
        use_gpus=False,
        groupsets=[{
            "groups_from_to": (0, num_groups - 1),
            "angular_quadrature": GLCProductQuadrature3DXYZ(
                n_polar=2, n_azimuthal=8, scattering_order=0),
            "allow_cycles": sweep == "AAH",
            "inner_linear_method": "petsc_gmres",
            "l_abs_tol": 1.0e-12,
            "l_max_its": 100,
        }],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=source)],
        boundary_conditions=[{"name": "outside", "type": "isotropic", "group_strength": expected}],
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()

    errors = (abs(phi / expected[i % num_groups] - 1.0)
              if math.isfinite(phi) else math.inf
              for i, phi in enumerate(problem.GetPhiNewLocal()))
    max_error = comm.allreduce(max(errors, default=0.0), op=MPI.MAX)
    balance = solver.ComputeBalanceTable()
    relative_balance = abs(balance["balance"]) / (
        balance["production_rate"] + balance["inflow_rate"])
    if comm.rank == 0:
        Log(f"MIXED_CELL_EQUILIBRIUM_ERROR={max_error:.16e}")
        Log(f"MIXED_CELL_EQUILIBRIUM_BALANCE={relative_balance:.16e}")
