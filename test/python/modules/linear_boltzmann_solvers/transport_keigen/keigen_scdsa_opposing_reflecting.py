#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
SCDSA must converge to the infinite-medium solution when opposing reflecting boundaries lag
angular fluxes.

Every face of a homogeneous one-group square reflects, so the exact solution is a flat flux with
k = nu sigma_f / (sigma_t - sigma_s) = 0.3 / (1.0 - 0.7) = 1. One face of each opposing pair
uses the outgoing angular flux of the previous sweep. The lagged flux starts at zero, so the first
iterates are not flat. The diffusion correction changes only the scalar flux. With one sweep per
iteration the lagged error can grow, so this input uses l_max_its=2.

The option sweep_type selects "AAH" (default) or "CBC". Both lag the same fluxes.

Checks:
  SCDSA_REFLECTING_CONVERGED: 1 if the power iteration converged.
  SCDSA_REFLECTING_K: the k-eigenvalue. The 1e-6 limit allows for k_tol=1e-8.
  SCDSA_REFLECTING_FLUX_MAX_REL_DEV: largest relative deviation of the nodal scalar flux from its
    mean. The 1e-5 limit allows for fission_source_tol=1e-8.
"""

import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.mesh import KBAGraphPartitioner, OrthogonalMeshGenerator
from pyopensn.solver import (DiscreteOrdinatesProblem, PowerIterationKEigenSolver,
                             SCDSAAcceleration)
from pyopensn.xs import MultiGroupXS

if __name__ == "__main__":
    num_procs = 4
    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} but got {size}.")

    # One mean free path in each direction
    n_cells = 40
    nodes = [i / n_cells for i in range(n_cells + 1)]
    grid = OrthogonalMeshGenerator(
        node_sets=[nodes, nodes],
        partitioner=KBAGraphPartitioner(nx=2, ny=2, xcuts=[0.5], ycuts=[0.5]),
    ).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/xs1g_prompt_crit.cxs")

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=16,
                                                               scattering_order=0),
                "inner_linear_method": "petsc_richardson",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 2,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": name, "type": "reflecting"} for name in ("xmin", "xmax", "ymin", "ymax")
        ],
        options={"save_angular_flux": True},
        sweep_type=globals().get("sweep_type", "AAH"),
    )
    solver = PowerIterationKEigenSolver(
        problem=problem,
        acceleration=SCDSAAcceleration(problem=problem, sdm="pwld"),
        k_tol=1.0e-8,
        fission_source_tol=1.0e-8,
        max_iters=200,
    )
    solver.Initialize()
    solver.Execute()

    phi = list(problem.GetPhiNewLocal())
    comm = MPI.COMM_WORLD
    mean = comm.allreduce(sum(phi), op=MPI.SUM) / comm.allreduce(len(phi), op=MPI.SUM)
    deviation = comm.allreduce(max(abs(value / mean - 1.0) for value in phi), op=MPI.MAX)
    if rank == 0:
        print(f"SCDSA_REFLECTING_CONVERGED {int(solver.IsConverged())}")
        print(f"SCDSA_REFLECTING_K {solver.GetEigenvalue():.10f}")
        print(f"SCDSA_REFLECTING_FLUX_MAX_REL_DEV {deviation:.6e}")
