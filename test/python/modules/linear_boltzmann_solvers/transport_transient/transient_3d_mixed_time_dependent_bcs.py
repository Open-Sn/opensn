#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
3D mixed time-dependent boundary-condition test.

Uses a small orthogonal mesh with:
  xmin: reflecting
  xmax: time-dependent isotropic
  ymin: time-dependent arbitrary
  ymax/zmin/zmax: vacuum

The pulse is active for t <= 0.1. Boundary conditions are evaluated at
t^{n+theta}, which is t^{n+1} for backward Euler, so with dt = 0.1 only the
first step sees the pulse and the second step is source-free.

Checks:
  TD_MIXED_3D_MAX_PHI is max |phi| after the two steps. Its gold value is a regression baseline
  from a CPU run, not an independent reference.
  TD_MIXED_3D_BALANCE is the largest |inventory_residual / actual_inventory_change| of the balance
  tables of the two steps. The theta scheme conserves particles exactly,
  (N^{n+1} - N^n) / dt = R(t^{n+theta}). The table takes the inventories N from the scalar flux,
  and each sweep conserves particles against the stored angular flux psi^n, so the two agree only
  if psi^n is the angular flux at the end of the previous step. If the stored angular flux were not
  advanced, the second step would start from psi = 0 and its residual would be of order one.
  The medium is a pure absorber, so the last sweep of a step computes the scalar flux and the
  outflows from its own sources, and the residual is round-off.
  TD_MIXED_3D_PSI_MOMENT_ERR is max |sum_d w_d psi_d - phi| / max |phi| after the second step.
  With theta = 1 the scalar flux is the zeroth moment of the angular flux that the last sweep
  stored, so this is round-off unless the stored angular flux (on GPUs, its host copy) is not the
  one that sweep wrote.

Options: ``use_gpus`` (default False) runs the sweeps on GPUs, and ``fused_aao_sweep`` (default
False, GPU only) uses the fused all-at-once scheduler.

The option sweep_type selects "AAH" (default) or "CBC".
"""

# The gold 0.08186206556045 is a regression baseline from host AAH sweeps, not an independent
# reference. The inner solves converge to 1e-10, below the 1e-8 limit of the check. The inventory
# and angular moment identities hold to roundoff (1e-12).

import os
import sys

import numpy as np
from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank
size = comm.size

USE_GPUS = globals().get("use_gpus", False)
FUSED = globals().get("fused_aao_sweep", False)

_mpi_ops = {"sum": MPI.SUM, "max": MPI.MAX, "min": MPI.MIN, "bor": MPI.BOR}


def MPIAllReduce(value, op="sum"):
    return comm.allreduce(value, op=_mpi_ops[op])


def MPIBarrier():
    comm.Barrier()


sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.xs import MultiGroupXS
from pyopensn.math import AngularFluxTimeFunction
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver


if __name__ == "__main__":
    num_procs = 4
    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} but got {size}.")

    nodes = [i / 4 for i in range(5)]
    meshgen = OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes])
    grid = meshgen.Execute()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(1.0, 0.0, 1.0)

    quad = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=4, scattering_order=0)

    def ymin_inflow(group, angle, time):
        omega = quad.omegas[angle]
        return 0.25 if omega.y > 0.0 and time <= 0.1 else 0.0

    options = {
        "save_angular_flux": True,
        "use_precursors": False,
        "verbose_inner_iterations": False,
        "verbose_outer_iterations": False,
    }
    if USE_GPUS:
        options["fused_aao_sweep"] = FUSED
        if globals().get("sweep_type", "AAH") == "CBC":
            options["gpu_cbc_sweep_workers"] = globals().get("gpu_cbc_sweep_workers", 1)

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        time_dependent=True,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": quad,
                "inner_linear_method": "petsc_richardson",
                "l_abs_tol": 1.0e-10,
                "l_max_its": 300,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {
                "name": "xmax",
                "type": "isotropic",
                "group_strength": [0.5],
                "start_time": 0.0,
                "end_time": 0.1,
            },
            {
                "name": "ymin",
                "type": "arbitrary",
                "time_function": AngularFluxTimeFunction(ymin_inflow),
            },
            {"name": "ymax", "type": "vacuum"},
            {"name": "zmin", "type": "vacuum"},
            {"name": "zmax", "type": "vacuum"},
        ],
        options=options,
        use_gpus=USE_GPUS,
        sweep_type=globals().get("sweep_type", "AAH"),
    )

    solver = TransientSolver(problem=problem, dt=0.1, theta=1.0, initial_state="zero")
    solver.Initialize()
    solver.SetTimeStep(0.1)
    balance = 0.0
    for _ in range(2):
        solver.Advance()
        table = solver.ComputeBalanceTable()
        balance = max(balance, abs(table["inventory_residual"] / table["actual_inventory_change"]))

    phi = list(problem.GetPhiNewLocal())
    max_phi = MPIAllReduce(max([abs(v) for v in phi] + [0.0]), "max")

    # One group and one moment: the scalar flux of each node is the zeroth moment of its angular
    # flux, which GetPsi lists node by node.
    weights = np.array(quad.weights)
    moments = np.array(problem.GetPsi()[0]).reshape(-1, len(weights)) @ weights
    local_error = float(np.max(np.abs(moments - np.array(phi)))) if len(phi) > 0 else 0.0
    psi_moment_error = MPIAllReduce(local_error, "max")
    # A zero flux fails TD_MIXED_3D_MAX_PHI; report it here too rather than divide by zero.
    psi_moment_error = psi_moment_error / max_phi if max_phi > 0.0 else float("inf")

    if rank == 0:
        print(f"TD_MIXED_3D_MAX_PHI {max_phi:.12e}")
        print(f"TD_MIXED_3D_BALANCE {balance:.6e}")
        print(f"TD_MIXED_3D_PSI_MOMENT_ERR {psi_moment_error:.6e}")
