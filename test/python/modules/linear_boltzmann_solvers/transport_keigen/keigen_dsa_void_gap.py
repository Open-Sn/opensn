#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Void-group diffusion coefficients in SCDSA and CMFD k-eigenvalue acceleration (2 ranks).

A 20 cm square with reflecting xmin and ymin and vacuum xmax and ymax: two-group fuel in
[0, 6]^2, a void gap out to 12 cm (V / S = 108 / 36 = 3 cm), and water outside it, on 0.5 cm
cells. The void has an explicit zero transfer matrix. Power iteration with the acceleration
(accel="scdsa" or "cmfd") is compared with unaccelerated power iteration, which does not use a
diffusion coefficient. Both use k_tol = 1e-10.
  KV_K_DIFF_PCM: (k - k_ref) / k_ref in pcm (0 to the k tolerance).
  KV_CONVERGED: 1 if the accelerated power iteration converged within 1000 iterations.
  KV_POWER_ITERATIONS: power iterations of the accelerated solve. V / S gives 19 (scdsa) and the
    bounded coefficient 1/(3e-12) of dsa_void_sigma_tr = 0 gives 23. The sweep count is not
    checked because the GMRES iterations within each power iteration vary with the platform.
    CMFD takes about 85 power iterations, but it converges slowly on this problem and the count
    varies with the platform, so only its convergence is checked. With the bounded coefficient
    it does not converge within 1000 iterations.
"""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (CMFDAcceleration, DiscreteOrdinatesProblem,
                             PowerIterationKEigenSolver, SCDSAAcceleration)
from pyopensn.xs import MultiGroupXS

accel = globals().get("accel", "scdsa")
dsa_void_sigma_tr = globals().get("dsa_void_sigma_tr", 1.0e-12)


def void_xs(file_name):
    if rank == 0:
        with open(file_name, "w") as f:
            f.write("NUM_GROUPS 2\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n0 0.0\n1 0.0\nSIGMA_T_END\n"
                    "TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 0.0\nTRANSFER_MOMENTS_END\n")
    MPI.COMM_WORLD.Barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(file_name)
    MPI.COMM_WORLD.Barrier()
    if rank == 0:
        os.remove(file_name)
    return xs


def solve(acceleration):
    nodes = [0.5 * i for i in range(41)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=0.0, xmax=12.0, ymin=0.0, ymax=12.0, infz=True), 1, True)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=0.0, xmax=6.0, ymin=0.0, ymax=6.0, infz=True), 2, True)
    water = MultiGroupXS()
    water.LoadFromOpenSn("../../../../assets/xs/xs_water_g2.xs")
    fuel = MultiGroupXS()
    fuel.LoadFromOpenSn("../../../../assets/xs/xs_fuel_g2.xs")
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[{
            "groups_from_to": (0, 1),
            "angular_quadrature": GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=8,
                                                           scattering_order=0),
            "inner_linear_method": "petsc_gmres",
            "l_abs_tol": 1.0e-10,
            "l_max_its": 500,
        }],
        xs_map=[{"block_ids": [0], "xs": water},
                {"block_ids": [1], "xs": void_xs("keigen_dsa_void_gap_void.xs")},
                {"block_ids": [2], "xs": fuel}],
        boundary_conditions=[{"name": "xmin", "type": "reflecting"},
                             {"name": "ymin", "type": "reflecting"}],
        options={
            "dsa_void_sigma_tr": dsa_void_sigma_tr,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    )
    kwargs = {}
    if acceleration == "scdsa":
        kwargs["acceleration"] = SCDSAAcceleration(problem=problem, sdm="pwld",
                                                   l_abs_tol=1.0e-12, pi_k_tol=1.0e-12)
    elif acceleration == "cmfd":
        kwargs["acceleration"] = CMFDAcceleration(problem=problem)
    elif acceleration is not None:
        raise ValueError(f"Unknown acceleration {acceleration}")
    solver = PowerIterationKEigenSolver(problem=problem, k_tol=1.0e-10, max_iters=1000,
                                        **kwargs)
    solver.Initialize()
    solver.Execute()
    return solver.GetEigenvalue(), solver.GetNumPowerIterations(), int(solver.IsConverged())


if __name__ == "__main__":
    k_ref, _, _ = solve(None)
    k, iterations, converged = solve(accel)
    if rank == 0:
        print(f"KV_POWER_ITERATIONS {iterations}")
        print(f"KV_CONVERGED {converged}")
        print(f"KV_K_DIFF_PCM {(k - k_ref) / k_ref * 1.0e5:.6e}")
