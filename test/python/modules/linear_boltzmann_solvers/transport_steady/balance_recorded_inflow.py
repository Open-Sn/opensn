#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
The balance table uses the boundary inflow of the solve that produced the angular flux.

A unit square with one group, sigma_t = 1, and c = 0.5 has an isotropic source of strength 1 on
xmin, a reflecting xmax, and vacuum ymin and ymax. The angular flux is stored, so the solve records
the incoming angular flux and the boundary types it used. After the solve, SetBoundaryOptions
changes xmin and xmax to vacuum without a new solve.

- The inflow rate must not change. Reading the changed boundaries would drop the source current of
  xmin and the reflected current of xmax, which counts as inflow on a reflecting boundary.
- The balance must still close.
- The inflow rate before the change must equal the incoming current of the source,
  -sum(w * omega_x) over the entering directions of xmin, plus the outflow through xmax. That
  outflow is the outflow rate minus the outflow through the vacuum boundaries, which ComputeLeakage
  gives for xmin, ymin, and ymax once the incoming source current of xmin is added back.
"""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.xs import MultiGroupXS

S = 1.0

if __name__ == "__main__":
    nodes = [i / 8 for i in range(9)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.5)
    quadrature = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=8, scattering_order=0)

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": quadrature,
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": "xmin", "type": "isotropic", "group_strength": [S]},
            {"name": "xmax", "type": "reflecting"},
            {"name": "ymin", "type": "vacuum"},
            {"name": "ymax", "type": "vacuum"},
        ],
        options={"save_angular_flux": True},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()

    before = solver.ComputeBalanceTable()
    entering = sum(w * o.x for o, w in zip(quadrature.omegas, quadrature.weights) if o.x > 0.0)
    source_current = S * entering
    leakage = problem.ComputeLeakage(["xmin", "ymin", "ymax"])
    vacuum_outflow = sum(leakage[name][0] for name in leakage) + source_current
    reflected = before["outflow_rate"] - vacuum_outflow
    source_error = abs(before["inflow_rate"] - (source_current + reflected)) / before["inflow_rate"]

    problem.SetBoundaryOptions(
        boundary_conditions=[
            {"name": "xmin", "type": "vacuum"},
            {"name": "xmax", "type": "vacuum"},
        ]
    )
    after = solver.ComputeBalanceTable()
    inflow_error = abs(after["inflow_rate"] - before["inflow_rate"]) / before["inflow_rate"]
    closure = abs(after["balance"]) / before["inflow_rate"]

    if rank == 0:
        print(f"BAL_REC_SOURCE_INFLOW_REL_ERR={source_error:.6e}")
        print(f"BAL_REC_INFLOW_AFTER_CHANGE_REL_ERR={inflow_error:.6e}")
        print(f"BAL_REC_CLOSURE_AFTER_CHANGE={closure:.6e}")
