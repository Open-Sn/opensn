#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
SCDSA in adjoint mode with a material that has more groups than the problem.

A 1D slab has a two-group fuel, reflecting at z=0, and a water reflector. The three-group water is
the two-group water with a third group, into which part of the absorption of group 1 scatters
instead. The problem transports two groups, so the third is omitted, which is exact because
nothing scatters out of it. In adjoint mode the transfer matrix is transposed, and its rows then
hold the scattering into the omitted group, which SCDSA must ignore. Both waters must give the same
adjoint eigenpair, with every correction applied.

Checks:
  SCDSA_OMITTED_K_DIFF: |k(three-group water) - k(two-group water)|.
  SCDSA_OMITTED_CONVERGED: 1 when both power iterations converged.
  SCDSA_OMITTED_SKIPPED: skipped corrections of both solves (0).
"""

import os
import sys

from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (DiscreteOrdinatesProblem, PowerIterationKEigenSolver,
                             SCDSAAcceleration)
from pyopensn.xs import MultiGroupXS

SIGMA_T = (6.823244e-01, 1.869892e+00, 2.0)
# (from, to, value). Group 1 absorbs 1.06e-2, of which the third group takes 5e-3.
TRANSFERS = ((0, 0, 6.531980e-01), (1, 0, 2.143626e-03), (0, 1, 2.880764e-02),
             (1, 1, 1.857121e+00), (1, 2, 5.0e-03), (2, 2, 1.9))


def load_water(num_groups):
    file_name = f"scdsa_omitted_group_water_{num_groups}g.xs"
    if rank == 0:
        with open(file_name, "w") as xs_file:
            xs_file.write(f"NUM_GROUPS {num_groups}\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n")
            for g in range(num_groups):
                xs_file.write(f"{g} {SIGMA_T[g]:.12e}\n")
            xs_file.write("SIGMA_T_END\nTRANSFER_MOMENTS_BEGIN\n")
            for g_from, g_to, value in TRANSFERS:
                if g_from < num_groups and g_to < num_groups:
                    xs_file.write(f"M_GFROM_GTO_VAL 0 {g_from} {g_to} {value:.12e}\n")
            xs_file.write("TRANSFER_MOMENTS_END\n")
    comm.Barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(file_name)
    return xs


def solve(water, fuel):
    grid = OrthogonalMeshGenerator(node_sets=[[float(i) for i in range(31)]]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(zmin=-1.0, zmax=20.0, infx=True, infy=True), 1, True)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=2,
        groupsets=[
            {
                "groups_from_to": (0, 1),
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=8, scattering_order=0),
                "inner_linear_method": "classic_richardson",
                "l_max_its": 1,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": water}, {"block_ids": [1], "xs": fuel}],
        boundary_conditions=[{"name": "zmin", "type": "reflecting"}],
        options={"adjoint": True, "verbose_inner_iterations": False,
                 "verbose_outer_iterations": False},
    )
    scdsa = SCDSAAcceleration(problem=problem)
    solver = PowerIterationKEigenSolver(problem=problem, acceleration=scdsa, k_tol=1.0e-10,
                                        max_iters=200)
    solver.Initialize()
    solver.Execute()
    return solver.GetEigenvalue(), solver.IsConverged(), scdsa.GetNumSkippedCorrections()


if __name__ == "__main__":
    fuel = MultiGroupXS()
    fuel.LoadFromOpenSn("../../../../assets/xs/xs_fuel_g2.xs")
    k_two, converged_two, skipped_two = solve(load_water(2), fuel)
    k_three, converged_three, skipped_three = solve(load_water(3), fuel)
    if rank == 0:
        print(f"SCDSA_OMITTED_K {k_three:.10f}")
        print(f"SCDSA_OMITTED_K_DIFF {abs(k_three - k_two):.3e}")
        print(f"SCDSA_OMITTED_CONVERGED {int(converged_two and converged_three)}")
        print(f"SCDSA_OMITTED_SKIPPED {skipped_two + skipped_three}")
