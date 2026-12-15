#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
ComputeLeakage after time steps: the incoming currents are those the sweeps used.

A unit square with one group, sigma_t = 1, c = 0.5, and v = 1 starts from zero. xmin has an
isotropic source of strength s = 1, xmax is reflecting, and ymin and ymax are vacuum. The angular
flux is stored. In problem A the source is active on [0, 0.75]. In problem B it is always active.

The first step is Crank-Nicolson (theta = 0.5) with dt = 1. Its sweeps, and their outflow tallies,
are at t = 0.5, where the source of both problems is active, so both solve the same equations. At
the end of the step, t = 1, the source of A is off and that of B is on.

- The leakage of A through xmin equals that of B. A leakage that read the boundary source of A at
  t = 1 would omit its incoming current, -s * sum(w * omega_x) over the entering directions.
- The transient balance table evaluates the rates at t = 0.5 and counts the outflow through a
  reflecting boundary as inflow too. The net leakage summed over xmin, ymin, and ymax then equals
  outflow_rate - inflow_rate.
- The net leakage through the reflecting boundary vanishes at convergence. The incoming current
  there is the reflection of psi^{n+1/2}, which the sweeps used, not of the stored psi^{n+1}.

The second step of A is backward Euler (theta = 1). Its sweeps are at t = 2, where the source is
off, and the same balance identity and vanishing reflecting leakage must hold.

Problem C has an arbitrary time-dependent source on xmin whose function raises after t = 0.75. Its
Crank-Nicolson step sweeps at t = 0.5 and then fails when the problem moves the boundaries to t = 1,
after the sweeps began to overwrite the angular flux. The stored angular flux then mixes two time
levels, so ComputeLeakage must raise ValueError on every rank.

The options use_gpus (default False) and sweep_type (default "AAH") select the sweep.
"""

# The gold is the host AAH result with allow_cycles=True. AAH may lag at rank boundaries and CBC
# only at face cycles, so differences within the iteration tolerance are expected. The discrete
# inventory balance fixes the leakage at the theta stage.

import os
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.math import AngularFluxTimeFunction
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
from pyopensn.xs import MultiGroupXS

S = 1.0
OPEN_BOUNDARIES = ["xmin", "ymin", "ymax"]


def ranks_raising(func):
    """Return how many ranks raise ValueError from func."""
    try:
        func()
    except ValueError:
        return comm.allreduce(1, op=MPI.SUM)
    return comm.allreduce(0, op=MPI.SUM)


def make_problem(xmin_bc):
    nodes = [i / 8 for i in range(9)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.5, velocity=1.0)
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
            xmin_bc,
            {"name": "xmax", "type": "reflecting"},
            {"name": "ymin", "type": "vacuum"},
            {"name": "ymax", "type": "vacuum"},
        ],
        options={"save_angular_flux": True},
        use_gpus=globals().get("use_gpus", False),
        sweep_type=globals().get("sweep_type", "AAH"),
    )
    solver = TransientSolver(problem=problem, dt=1.0, theta=0.5, initial_state="zero",
                             verbose=False)
    solver.Initialize()
    return problem, solver


def balance_errors(problem, solver):
    """Return the open-boundary balance error and the reflecting leakage, relative to inflow."""
    leakage = problem.ComputeLeakage(OPEN_BOUNDARIES + ["xmax"])
    balance = solver.ComputeBalanceTable()
    inflow = balance["inflow_rate"]
    open_net = sum(leakage[name][0] for name in OPEN_BOUNDARIES)
    open_error = abs(open_net - (balance["outflow_rate"] - inflow)) / inflow
    reflecting = abs(leakage["xmax"][0]) / inflow
    return open_error, reflecting


def failing_source(group, direction, time):
    if time > 0.75:
        raise RuntimeError("the boundary source is undefined after t = 0.75")
    return S


if __name__ == "__main__":
    quadrature = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=8, scattering_order=0)
    xmin_source = {"name": "xmin", "type": "isotropic", "group_strength": [S]}
    problem_a, solver_a = make_problem(dict(xmin_source, start_time=0.0, end_time=0.75))
    problem_b, solver_b = make_problem(xmin_source)
    solver_a.Advance()
    solver_b.Advance()

    xmin_a = problem_a.ComputeLeakage(["xmin"])["xmin"][0]
    xmin_b = problem_b.ComputeLeakage(["xmin"])["xmin"][0]
    entering = sum(w * o.x for o, w in zip(quadrature.omegas, quadrature.weights) if o.x > 0.0)
    xmin_error = abs(xmin_a - xmin_b) / (S * entering)
    cn_open_error, cn_reflecting = balance_errors(problem_a, solver_a)

    solver_a.SetTheta(1.0)
    solver_a.Advance()
    be_open_error, be_reflecting = balance_errors(problem_a, solver_a)

    failing_bc = AngularFluxTimeFunction(failing_source)
    problem_c, solver_c = make_problem(
        {"name": "xmin", "type": "arbitrary", "time_function": failing_bc}
    )
    try:
        solver_c.Advance()
        step_failed = 0
    except Exception:
        step_failed = 1
    mixed_rejected = (
        comm.allreduce(step_failed, op=MPI.MIN) == 1
        and ranks_raising(lambda: problem_c.ComputeLeakage(["xmin"])) == comm.size
    )

    if rank == 0:
        print(f"LEAK_TD_CN_XMIN_REL_ERR={xmin_error:.6e}")
        print(f"LEAK_TD_CN_OPEN_BALANCE_REL_ERR={cn_open_error:.6e}")
        print(f"LEAK_TD_CN_REFLECTING_OVER_INFLOW={cn_reflecting:.6e}")
        print(f"LEAK_TD_BE_OPEN_BALANCE_REL_ERR={be_open_error:.6e}")
        print(f"LEAK_TD_BE_REFLECTING_OVER_INFLOW={be_reflecting:.6e}")
        print(f"LEAK_TD_MIXED_REJECTED={int(mixed_rejected)}")
