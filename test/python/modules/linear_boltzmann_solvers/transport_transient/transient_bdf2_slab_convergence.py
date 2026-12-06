#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
BDF2 convergence order and balance in a heterogeneous slab with leakage.

A 1D slab on [0, 4] cm with vacuum faces: a scatterer (sigma_t = 1, c = 0.9, v = 1) on [0, 2]
that holds a constant isotropic source switched on at t = 0, and an absorber (sigma_t = 2,
c = 0.2, v = 2) on [2, 4]. The transient starts from zero. After the spatial and angular
discretization, the transport equation is a linear system of ODEs with constant coefficients, so
its solution is smooth in time and BDF2 converges at second order. With dt = 0.00625, 0.003125 and
0.0015625 to t = 0.8, the observed order is log2(|phi_dt - phi_dt/2| / |phi_dt/2 - phi_dt/4|) in
the max norm over all nodes. Streaming across a cell takes as little as h / v = 0.05, and steps
not much smaller than that are not yet in the asymptotic range: dt = 0.2, 0.1 and 0.05 give 1.47
for BDF2 and 1.68 for Crank-Nicolson.

The input variable sweep_type selects the AAH or CBC sweep.

Checks:
  BDF2_SLAB_ORDER: the observed order; second order gives 2 (1.98 at these steps).
  BDF2_SLAB_BALANCE_MAX_REL_RESIDUAL: max over the eight steps of a dt = 0.1 run of
    |inventory_residual| / (production_rate * dt).
"""

import math
import os
import sys
import numpy as np

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank
size = comm.size

_mpi_ops = {"sum": MPI.SUM, "max": MPI.MAX, "min": MPI.MIN}


def MPIAllReduce(value, op="sum"):
    return comm.allreduce(value, op=_mpi_ops[op])


if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.xs import MultiGroupXS
    from pyopensn.aquad import GLProductQuadrature1DSlab
    from pyopensn.source import VolumetricSource
    from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver
    from pyopensn.logvol import RPPLogicalVolume

END_TIME = 0.8


def build_problem(sweep):
    nodes = [0.1 * i for i in range(41)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(infx=True, infy=True, zmin=2.0, zmax=4.0), 1, True
    )
    scatterer = MultiGroupXS()
    scatterer.CreateSimpleOneGroup(1.0, 0.9, 1.0)
    absorber = MultiGroupXS()
    absorber.CreateSimpleOneGroup(2.0, 0.2, 2.0)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        time_dependent=True,
        sweep_type=sweep,
        groupsets=[
            {
                "groups_from_to": [0, 0],
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=8, scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 200,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": scatterer}, {"block_ids": [1], "xs": absorber}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0], start_time=0.0)],
        boundary_conditions=[
            {"name": "zmin", "type": "vacuum"},
            {"name": "zmax", "type": "vacuum"},
        ],
        options={
            "save_angular_flux": True,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )


if __name__ == "__main__":
    if "sweep_type" not in globals():
        sweep_type = "AAH"

    def make_solver(problem, dt):
        transient = TransientSolver(
            problem=problem, dt=dt, stop_time=END_TIME, time_scheme="bdf2", initial_state="zero",
            verbose=False,
        )
        transient.Initialize()
        return transient

    fluxes = []
    for dt in (0.00625, 0.003125, 0.0015625):
        problem = build_problem(sweep_type)
        make_solver(problem, dt).Execute()
        fluxes.append(np.array(problem.GetPhiNewLocal()))

    def max_diff(a, b):
        return MPIAllReduce(float(np.max(np.abs(a - b))) if a.size else 0.0, "max")

    order = math.log2(max_diff(fluxes[0], fluxes[1]) / max_diff(fluxes[1], fluxes[2]))

    dt = 0.1
    transient = make_solver(build_problem(sweep_type), dt)
    residual = 0.0
    for _ in range(8):
        transient.Advance()
        table = transient.ComputeBalanceTable()
        residual = max(residual, abs(table["inventory_residual"]) / (table["production_rate"] * dt))

    if rank == 0:
        print(f"BDF2_SLAB_ORDER={order:.10e}")
        print(f"BDF2_SLAB_BALANCE_MAX_REL_RESIDUAL={residual:.10e}")
