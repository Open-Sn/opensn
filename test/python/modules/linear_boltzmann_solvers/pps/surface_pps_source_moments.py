#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Surface currents and leakage with source moments and no stored angular flux.

With use_source_moments=True the sweeps apply no boundary source, so a boundary with a source acts
as a vacuum boundary. Without a stored angular flux the solve records no boundary inflow, and the
SurfacePostprocessor and ComputeLeakage read the boundaries as they are when called. They must
then take zero inflow on a boundary that is not reflecting, as the sweeps did.

A unit square with one group, sigma_t = 1, and c = 0.5 has a uniform volumetric source of 1. Its
flux moments are written to a file and read back as the source moments of two problems with
use_source_moments=True. Problem A has an isotropic source of strength 1 on xmin, and problem B a
vacuum xmin. Both have a reflecting xmax and vacuum ymin and ymax, and both solve the same
equations.

- The incoming current on xmin of A must be zero.
- The net current on xmin and the leakage through xmin of A must equal those of B. Reading the
  configured source would add -sum(w * omega_x) over the entering directions to them.
- The incoming current on xmax of A, which is reflecting, must equal that of B.
- The inflow rate of the balance table of A must equal that of B, and the balance of A must close.
  Reading the configured source would add the source current to the inflow rate of A.
"""

import os
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.post import SurfacePostprocessor
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

FILE_BASE = "surface_pps_source_moments_q"


def make_problem(xmin_bc, use_source_moments, sources=None):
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
        volumetric_sources=sources or [],
        boundary_conditions=[
            xmin_bc,
            {"name": "xmax", "type": "reflecting"},
            {"name": "ymin", "type": "vacuum"},
            {"name": "ymax", "type": "vacuum"},
        ],
        options={"use_source_moments": use_source_moments},
    )
    return problem


def surface_value(problem, current_type, boundary):
    pps = SurfacePostprocessor(
        problem=problem, value_type="integral", current_type=current_type, boundaries=[boundary]
    )
    pps.Execute()
    return pps.GetValue()[0][0]


def solve_from_moments(xmin_bc):
    problem = make_problem(xmin_bc, True)
    problem.ReadSourceMoments(FILE_BASE, False)
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    return problem, solver


if __name__ == "__main__":
    nodes = [i / 8 for i in range(9)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.5)
    quadrature = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=8, scattering_order=0)

    source = VolumetricSource(block_ids=[0], group_strength=[1.0])
    vacuum = {"name": "xmin", "type": "vacuum"}
    prepare = make_problem(vacuum, False, [source])
    prepare_solver = SteadyStateSourceSolver(problem=prepare)
    prepare_solver.Initialize()
    prepare_solver.Execute()
    prepare.WriteFluxMoments(FILE_BASE)

    problem_a, solver_a = solve_from_moments(
        {"name": "xmin", "type": "isotropic", "group_strength": [1.0]}
    )
    problem_b, solver_b = solve_from_moments(vacuum)

    entering = sum(w * o.x for o, w in zip(quadrature.omegas, quadrature.weights) if o.x > 0.0)
    incoming_a = surface_value(problem_a, "incoming", "xmin")
    net_error = abs(
        surface_value(problem_a, "net", "xmin") - surface_value(problem_b, "net", "xmin")
    ) / entering
    leakage_a = problem_a.ComputeLeakage(["xmin"])["xmin"][0]
    leakage_b = problem_b.ComputeLeakage(["xmin"])["xmin"][0]
    leakage_error = abs(leakage_a - leakage_b) / entering
    reflecting_b = surface_value(problem_b, "incoming", "xmax")
    reflecting_error = abs(surface_value(problem_a, "incoming", "xmax") - reflecting_b) / abs(
        reflecting_b
    )

    balance_a = solver_a.ComputeBalanceTable()
    balance_b = solver_b.ComputeBalanceTable()
    balance_inflow_error = abs(balance_a["inflow_rate"] - balance_b["inflow_rate"]) / balance_b[
        "inflow_rate"
    ]
    balance_closure = abs(balance_a["balance"]) / balance_a["production_rate"]

    if rank == 0:
        print(f"SPP_SRCMOM_INCOMING_XMIN={abs(incoming_a):.6e}")
        print(f"SPP_SRCMOM_NET_XMIN_REL_ERR={net_error:.6e}")
        print(f"SPP_SRCMOM_LEAKAGE_XMIN_REL_ERR={leakage_error:.6e}")
        print(f"SPP_SRCMOM_REFLECTING_INCOMING_REL_ERR={reflecting_error:.6e}")
        print(f"SPP_SRCMOM_BALANCE_INFLOW_REL_ERR={balance_inflow_error:.6e}")
        print(f"SPP_SRCMOM_BALANCE_CLOSURE={balance_closure:.6e}")
