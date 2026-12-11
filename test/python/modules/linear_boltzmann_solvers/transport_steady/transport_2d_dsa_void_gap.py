#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Void-group diffusion coefficients in TGDSA, adjoint, and time-dependent solves (2 ranks).

A 20 cm square with reflecting xmin and ymin and vacuum xmax and ymax. A two-group scatterer with
down- and upscatter (c = 0.96 and 0.985) fills it, except for a void gap between 6 and 12 cm
around a source square [0, 6]^2. The gap has V / S = 108 / 36 = 3 cm (its faces on the reflecting
boundaries are not walls). Each mode solves once with classic Richardson, WGDSA, and TGDSA, and
once without acceleration (GMRES, tolerance 1e-12). The diffusion coefficient changes only the
convergence, so both solves must give the same flux.
  mode="tgdsa":     forward steady state.
  mode="adjoint":   adjoint steady state with a source in the detector square [14, 18]^2. The
                    accelerated adjoint response <q, phi_adj> over the source square must equal
                    the forward response <r, phi> over the detector square (reciprocity).
  mode="transient": three backward Euler steps of 0.5 from zero, with the time absorption of the
                    inverse velocities (0.01, 0.1) in the diffusion coefficients.
  DSA_VOID_REL_DIFF: max |phi - phi_ref| / max |phi_ref| (0 to the solver tolerances).
  DSA_VOID_RECIPROCITY_REL_DIFF: |R_adj - R_fwd| / R_fwd (0 to the solver tolerances).
  DSA_VOID_SWEEPS: sweeps of the accelerated steady solve. V / S gives 50 (tgdsa) and 55 (adjoint)
    and the bounded coefficient 1/(3e-12) of dsa_void_sigma_tr = 0 gives 60 and 66.
"""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver, TransientSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

SIGMA_T = (1.0, 2.0)
S0 = ((0.86, 0.04),  # S0[to][from]
      (0.10, 1.93))
INV_VELOCITY = (0.01, 0.1)
Q_A = (1.0, 0.5)
R_B = (0.3, 1.0)

mode = globals().get("mode", "tgdsa")
dsa_void_sigma_tr = globals().get("dsa_void_sigma_tr", 1.0e-12)


def write_xs(file_name, sigma_t, s0):
    if rank == 0:
        lines = ["NUM_GROUPS 2", "NUM_MOMENTS 1", "SIGMA_T_BEGIN"]
        lines += [f"{g} {sigma_t[g]}" for g in range(2)]
        lines += ["SIGMA_T_END", "INV_VELOCITY_BEGIN"]
        lines += [f"{g} {INV_VELOCITY[g]}" for g in range(2)]
        lines += ["INV_VELOCITY_END", "TRANSFER_MOMENTS_BEGIN"]
        for g_to in range(2):
            for g_from in range(2):
                lines.append(f"M_GFROM_GTO_VAL 0 {g_from} {g_to} {s0[g_to][g_from]}")
        lines += ["TRANSFER_MOMENTS_END"]
        with open(file_name, "w") as f:
            f.write("\n".join(lines) + "\n")
    MPI.COMM_WORLD.Barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(file_name)
    MPI.COMM_WORLD.Barrier()
    if rank == 0:
        os.remove(file_name)
    return xs


def make_grid():
    nodes = [float(i) for i in range(21)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=0.0, xmax=12.0, ymin=0.0, ymax=12.0, infz=True), 1, True)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=0.0, xmax=6.0, ymin=0.0, ymax=6.0, infz=True), 2, True)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=14.0, xmax=18.0, ymin=14.0, ymax=18.0, infz=True), 3, True)
    return grid


def make_problem(grid, scatterer, void, accelerated, adjoint=False, time_dependent=False):
    if adjoint:
        sources = [VolumetricSource(block_ids=[3], group_strength=list(R_B))]
    else:
        sources = [VolumetricSource(block_ids=[2], group_strength=list(Q_A))]
    groupset = {
        "groups_from_to": (0, 1),
        "angular_quadrature": GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=8,
                                                       scattering_order=0),
    }
    if accelerated:
        groupset.update({
            "inner_linear_method": "classic_richardson",
            "l_abs_tol": 1.0e-10,
            "l_max_its": 1000,
            "apply_wgdsa": True,
            "wgdsa_l_abs_tol": 1.0e-12,
            "wgdsa_l_max_its": 500,
            "apply_tgdsa": True,
            "tgdsa_l_abs_tol": 1.0e-12,
            "tgdsa_l_max_its": 500,
        })
    else:
        groupset.update({
            "inner_linear_method": "petsc_gmres",
            "gmres_restart_interval": 100,
            "l_abs_tol": 1.0e-12,
            "l_max_its": 3000,
        })
    kwargs = {"time_dependent": True} if time_dependent else {}
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[groupset],
        xs_map=[{"block_ids": [0, 2, 3], "xs": scatterer}, {"block_ids": [1], "xs": void}],
        volumetric_sources=sources,
        boundary_conditions=[{"name": "xmin", "type": "reflecting"},
                             {"name": "ymin", "type": "reflecting"}],
        options={
            "adjoint": adjoint,
            "dsa_void_sigma_tr": dsa_void_sigma_tr,
            "save_angular_flux": time_dependent,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
        **kwargs,
    )


def solve_steady(problem):
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    return solver.GetNumSweeps()


def solve_transient(problem):
    solver = TransientSolver(problem=problem, dt=0.5, theta=1.0, stop_time=1.5,
                             initial_state="zero")
    solver.Initialize()
    solver.Execute()


def max_rel_diff(values, reference):
    local = max((abs(x - y) for x, y in zip(values, reference)), default=0.0)
    scale = max((abs(y) for y in reference), default=0.0)
    return (MPI.COMM_WORLD.allreduce(local, op=MPI.MAX)
            / MPI.COMM_WORLD.allreduce(scale, op=MPI.MAX))


def square_response(problem, lo, hi, weights):
    total = 0.0
    for g, weight in enumerate(weights):
        ffi = FieldFunctionInterpolationVolume()
        ffi.SetOperationType("avg")
        ffi.SetLogicalVolume(RPPLogicalVolume(xmin=lo, xmax=hi, ymin=lo, ymax=hi, infz=True))
        ffi.AddFieldFunction(problem.GetScalarFluxFieldFunction()[g])
        ffi.Execute()
        total += weight * ffi.GetValue()
    return total * (hi - lo) ** 2


if __name__ == "__main__":
    scatterer = write_xs("transport_2d_dsa_void_gap_scatterer.xs", SIGMA_T, S0)
    void = write_xs("transport_2d_dsa_void_gap_void.xs", (0.0, 0.0), ((0.0, 0.0), (0.0, 0.0)))
    grid = make_grid()

    if mode in ("tgdsa", "adjoint"):
        adjoint = mode == "adjoint"
        reference = make_problem(grid, scatterer, void, False, adjoint=adjoint)
        solve_steady(reference)
        problem = make_problem(grid, scatterer, void, True, adjoint=adjoint)
        sweeps = solve_steady(problem)
        diff = max_rel_diff(list(problem.GetPhiNewLocal()), list(reference.GetPhiNewLocal()))
        if rank == 0:
            print(f"DSA_VOID_SWEEPS {sweeps}")
            print(f"DSA_VOID_REL_DIFF {diff:.6e}")
        if adjoint:
            forward = make_problem(grid, scatterer, void, False)
            solve_steady(forward)
            r_fwd = square_response(forward, 14.0, 18.0, R_B)
            r_adj = square_response(problem, 0.0, 6.0, Q_A)
            if rank == 0:
                print(f"DSA_VOID_RECIPROCITY_REL_DIFF {abs(r_adj - r_fwd) / r_fwd:.6e}")
    elif mode == "transient":
        reference = make_problem(grid, scatterer, void, False, time_dependent=True)
        solve_transient(reference)
        problem = make_problem(grid, scatterer, void, True, time_dependent=True)
        solve_transient(problem)
        diff = max_rel_diff(list(problem.GetPhiNewLocal()), list(reference.GetPhiNewLocal()))
        if rank == 0:
            print(f"DSA_VOID_REL_DIFF {diff:.6e}")
    else:
        raise ValueError(f"Unknown mode {mode}")
