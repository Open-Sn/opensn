#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
TGDSA with Richardson iteration and a group of zero adjoint flux (2 ranks).

A 20 cm slab in vacuum has three groups. Groups 0 and 1 scatter into each other, and both scatter
into group 2, which scatters only within itself. The adjoint source is in group 0, so the adjoint
flux of group 2 is zero. A correction there would only decay from one iteration to the next, and
the pointwise convergence test of classic Richardson iteration would not pass, so that method
leaves the zero flux alone. PETSc Richardson tests a residual norm and corrects zeros too. A
forward solve also has to correct them: with the source in group 0, the first sweep leaves
the flux of group 1 at zero, and only the TGDSA correction changes it in that iteration.
  ADJ_TGDSA_ZERO_GROUP_UNCONVERGED: the number of solves that do not converge.
  ADJ_TGDSA_ZERO_GROUP_MAX: the largest magnitude of the flux of group 2 with classic Richardson
    iteration, WGDSA, and TGDSA.
  ADJ_TGDSA_ZERO_GROUP_WGDSA_SWEEPS: classic Richardson sweeps with WGDSA alone.
  ADJ_TGDSA_ZERO_GROUP_SWEEPS: classic Richardson sweeps with WGDSA and TGDSA.
  ADJ_TGDSA_ZERO_GROUP_PETSC_SWEEPS: PETSc Richardson sweeps with WGDSA and TGDSA.
  ADJ_TGDSA_ZERO_GROUP_REL_DIFF: the largest difference between the solutions with TGDSA and the one
    without it, relative to the largest flux (0 to the solver tolerances).
  ADJ_TGDSA_ZERO_GROUP_FORWARD: the largest flux of group 1 after one forward classic Richardson
    iteration with WGDSA and TGDSA.
"""

import os
import sys

import numpy as np
from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

SIGMA_T = (1.0, 2.0, 1.0)
# Transfer from group to group.
TRANSFER = {(0, 0): 0.5, (0, 1): 0.45, (0, 2): 0.03, (1, 0): 0.3, (1, 1): 1.6, (1, 2): 0.05,
            (2, 2): 0.6}


def load_xs():
    name = "adjoint_tgdsa_zero_group_tmp.xs"
    if rank == 0:
        lines = ["NUM_GROUPS 3", "NUM_MOMENTS 1", "SIGMA_T_BEGIN"]
        lines += [f"{group} {value}" for group, value in enumerate(SIGMA_T)]
        lines += ["SIGMA_T_END", "TRANSFER_MOMENTS_BEGIN"]
        lines += [f"M_GFROM_GTO_VAL 0 {g} {gp} {value}" for (g, gp), value in TRANSFER.items()]
        lines += ["TRANSFER_MOMENTS_END"]
        with open(name, "w") as f:
            f.write("\n".join(lines) + "\n")
    comm.Barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(name)
    comm.Barrier()
    if rank == 0:
        os.remove(name)
    return xs


def solve(grid, xs, method, tgdsa, adjoint=True, max_its=300):
    """Return the solver and the flux by node and group."""
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=3,
        groupsets=[
            {
                "groups_from_to": (0, 2),
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=8, scattering_order=0),
                "inner_linear_method": method,
                "l_abs_tol": 1.0e-9,
                "l_max_its": max_its,
                "apply_wgdsa": True,
                "wgdsa_l_abs_tol": 1.0e-12,
                "apply_tgdsa": tgdsa,
                "tgdsa_l_abs_tol": 1.0e-12,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0, 0.0, 0.0])],
        options={"adjoint": adjoint, "verbose_inner_iterations": False},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    return solver, np.array(problem.GetPhiNewLocal()).reshape(-1, 3)


def global_max(values):
    # np.max keeps a NaN of any rank, max and MPI.MAX can drop it.
    return np.max(comm.allgather(np.abs(values).max()))


if __name__ == "__main__":
    grid = OrthogonalMeshGenerator(node_sets=[[float(i) for i in range(21)]]).Execute()
    grid.SetUniformBlockID(0)
    xs = load_xs()
    wgdsa, reference = solve(grid, xs, "classic_richardson", False)
    both, phi = solve(grid, xs, "classic_richardson", True)
    petsc, petsc_phi = solve(grid, xs, "petsc_richardson", True)
    _, forward_phi = solve(grid, xs, "classic_richardson", True, adjoint=False, max_its=1)
    forward_max = global_max(forward_phi[:, 1])
    zero_group_max = global_max(phi[:, 2])
    rel_diff = np.max([global_max(phi - reference), global_max(petsc_phi - reference)])
    rel_diff /= global_max(reference)
    if rank == 0:
        unconverged = sum(not solver.IsConverged() for solver in (wgdsa, both, petsc))
        print(f"ADJ_TGDSA_ZERO_GROUP_UNCONVERGED={unconverged}")
        print(f"ADJ_TGDSA_ZERO_GROUP_MAX={zero_group_max:.3e}")
        print(f"ADJ_TGDSA_ZERO_GROUP_WGDSA_SWEEPS={wgdsa.GetNumSweeps()}")
        print(f"ADJ_TGDSA_ZERO_GROUP_SWEEPS={both.GetNumSweeps()}")
        print(f"ADJ_TGDSA_ZERO_GROUP_PETSC_SWEEPS={petsc.GetNumSweeps()}")
        print(f"ADJ_TGDSA_ZERO_GROUP_REL_DIFF={rel_diff:.3e}")
        print(f"ADJ_TGDSA_ZERO_GROUP_FORWARD={forward_max:.8e}")
