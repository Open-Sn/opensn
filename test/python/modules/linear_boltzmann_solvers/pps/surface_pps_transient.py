#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SurfacePostprocessor after time steps: incoming currents are at the time of the sweeps.

A unit square with one group, sigma_t = 1, c = 0.5, and v = 1 starts from zero. xmin has an
isotropic source of strength s = 1 that is active on [0, 0.75], xmax is reflecting, and ymin and
ymax are vacuum.

The first step is Crank-Nicolson (theta = 0.5) with dt = 1. Its sweeps, and their outflow tallies,
are at t = 0.5, where the source is active, and the problem ends the step at t = 1, where it is not.

- The incoming current on xmin equals -s * sum(w * omega_x) over the quadrature directions that
  enter through xmin (the weights sum to 1, and the edge has unit length).
- The transient balance table evaluates the rates at t = 0.5. Its inflow rate equals the incoming
  current on the non-reflecting boundaries plus the outflow through the reflecting boundary, and
  its outflow rate equals the outgoing current through every boundary.
- The incoming current on the reflecting boundary is recorded as the reflection of psi^{n+1}, not
  what the sweeps used at t = 0.5, so incoming and net currents on xmax must raise ValueError on
  every rank. The outgoing current must not.

The second step is backward Euler (theta = 1). Its sweeps are at t = 2, where the source is off.
The incoming current on xmin must be zero, and the net current on xmax must vanish.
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
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.xs import MultiGroupXS


def surface_value(problem, value_type, current_type, boundaries):
    pps = SurfacePostprocessor(
        problem=problem, value_type=value_type, current_type=current_type, boundaries=boundaries
    )
    pps.Execute()
    return pps.GetValue()[0][0]


def ranks_raising(func):
    """Return how many ranks raise ValueError from func."""
    try:
        func()
    except ValueError:
        return comm.allreduce(1, op=MPI.SUM)
    return comm.allreduce(0, op=MPI.SUM)


if __name__ == "__main__":
    S = 1.0
    nodes = [i / 8 for i in range(9)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.5, velocity=1.0)
    quadrature = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=8, scattering_order=0)

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        time_dependent=True,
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
            {
                "name": "xmin",
                "type": "isotropic",
                "group_strength": [S],
                "start_time": 0.0,
                "end_time": 0.75,
            },
            {"name": "xmax", "type": "reflecting"},
            {"name": "ymin", "type": "vacuum"},
            {"name": "ymax", "type": "vacuum"},
        ],
        options={"save_angular_flux": True},
    )
    solver = TransientSolver(problem=problem, dt=1.0, theta=0.5, initial_state="zero",
                             verbose=False)
    solver.Initialize()
    solver.Advance()

    # The outward normal of xmin is -x, so the entering directions have omega_x > 0.
    entering = sum(w * o.x for o, w in zip(quadrature.omegas, quadrature.weights) if o.x > 0.0)
    reference = -S * entering
    incoming = surface_value(problem, "integral", "incoming", ["xmin"])
    incoming_error = abs(incoming - reference) / abs(reference)

    open_boundaries = ["xmin", "ymin", "ymax"]
    open_incoming = surface_value(problem, "integral", "incoming", open_boundaries)
    reflected = surface_value(problem, "integral", "outgoing", ["xmax"])
    outgoing = surface_value(problem, "integral", "outgoing", open_boundaries + ["xmax"])
    balance = solver.ComputeBalanceTable()
    inflow_error = abs(-open_incoming + reflected - balance["inflow_rate"]) / balance["inflow_rate"]
    outflow_error = abs(outgoing - balance["outflow_rate"]) / balance["outflow_rate"]

    rejected = all(
        ranks_raising(lambda ct=ct: surface_value(problem, "integral", ct, ["xmax"])) == comm.size
        for ct in ("incoming", "net")
    )
    outgoing_accepted = (
        ranks_raising(lambda: surface_value(problem, "integral", "outgoing", ["xmax"])) == 0
    )

    solver.SetTheta(1.0)
    solver.Advance()
    incoming_off = surface_value(problem, "integral", "incoming", ["xmin"])
    reflecting_net = abs(surface_value(problem, "integral", "net", ["xmax"])) / surface_value(
        problem, "integral", "outgoing", ["xmax"]
    )

    if rank == 0:
        print(f"SPP_TD_CN_INCOMING_REL_ERR={incoming_error:.6e}")
        print(f"SPP_TD_CN_BALANCE_INFLOW_REL_ERR={inflow_error:.6e}")
        print(f"SPP_TD_CN_BALANCE_OUTFLOW_REL_ERR={outflow_error:.6e}")
        print(f"SPP_TD_CN_REFLECTING_REJECTED={int(rejected and outgoing_accepted)}")
        print(f"SPP_TD_BE_INCOMING_OFF={abs(incoming_off):.6e}")
        print(f"SPP_TD_BE_REFLECTING_NET_OVER_OUTGOING={reflecting_net:.6e}")
