#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SurfacePostprocessor example for the user guide (2 ranks).

A uniform source in a homogeneous unit square with vacuum boundaries. The net current over all
four boundaries equals the leakage from ComputeLeakage and the outflow in the balance table, and
it closes the particle balance: production - absorption - leakage = 0.
"""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLCProductQuadrature2DXY
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.post import SurfacePostprocessor
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
    from pyopensn.source import VolumetricSource
    from pyopensn.xs import MultiGroupXS

if __name__ == "__main__":
    # [surface-pps-example-start]
    nodes = [i / 10 for i in range(11)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.5)
    boundaries = ["xmin", "xmax", "ymin", "ymax"]
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLCProductQuadrature2DXY(
                    n_polar=2, n_azimuthal=8, scattering_order=0
                ),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-10,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        boundary_conditions=[{"name": name, "type": "vacuum"} for name in boundaries],
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()

    # Net outward current over all four boundaries: one row, one column per group.
    total = SurfacePostprocessor(
        problem=problem, value_type="integral", current_type="net", boundaries=boundaries
    )
    total.Execute()
    net_leakage = total.GetValue()[0][0]

    # Outgoing current through the lower half of xmin. Faces are selected by their centroid.
    lower_half = RPPLogicalVolume(infx=True, infz=True, ymin=0.0, ymax=0.5)
    xmin_lower = SurfacePostprocessor(
        problem=problem,
        value_type="integral",
        current_type="outgoing",
        boundaries=["xmin"],
        logical_volumes=[lower_half],
    )
    xmin_lower.Execute()
    # [surface-pps-example-end]

    leakage = problem.ComputeLeakage(boundaries)
    leakage_total = sum(float(leakage[name][0]) for name in boundaries)
    balance = solver.ComputeBalanceTable()
    leakage_error = max(
        abs(net_leakage - leakage_total), abs(net_leakage - balance["outflow_rate"])
    ) / net_leakage
    balance_residual = (
        balance["production_rate"] - balance["absorption_rate"] - net_leakage
    ) / balance["production_rate"]

    if rank == 0:
        print(f"Net leakage={net_leakage:.10e}")
        print(f"Lower-half xmin outgoing current={xmin_lower.GetValue()[0][0]:.10e}")
        print(f"SURF_EXAMPLE_LEAKAGE_ERR={leakage_error:.6e}")
        print(f"SURF_EXAMPLE_BALANCE_RESIDUAL={balance_residual:.6e}")
