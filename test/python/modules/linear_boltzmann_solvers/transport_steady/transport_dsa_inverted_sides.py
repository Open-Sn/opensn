#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
WGDSA on cells that are not star-shaped about the average of their vertices.

The piecewise linear basis splits a cell into side simplices around a center. With the average of
the vertices as the center, some sides of these cells are inverted, and the signed stiffness matrix
of the cell is indefinite. The diffusion operator must be positive definite.

Meshes, each extruded to one layer:
  inverted: square2x2_partition_cyclic3.obj, which has three such pentagons.
  shared: cbc_distributed_cycle.obj, whose two cells share two of their side faces.

The material has one group with sigma_t = 1 and c = 0.9, and a uniform source.

Checks:
  DSA_INVERTED_INFINITE_MAX_REL_ERR: all boundaries reflect, so the exact flux is 10 on both meshes.
    With an indefinite operator the iteration on the first mesh diverges on 2 ranks.
  DSA_INVERTED_VACUUM_MAX_REL_DIFF: every second boundary is a vacuum. The flux with WGDSA must
    equal the flux without it. The default vacuum closure needs the trace constant of the basis,
    which does not exist when the stiffness matrix is indefinite.
"""

import os
import sys

import numpy as np
from mpi4py import MPI

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD


def make_grid(filename, height, partition):
    grid = ExtruderMeshGenerator(
        inputs=[FromFileMeshGenerator(filename=filename)],
        layers=[{"z": height, "n": 1}],
        partitioner=KBAGraphPartitioner(**(partition if comm.size == 2 else {})),
    ).Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)
    return grid


def solve(grid, boundary_types, apply_wgdsa):
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=1.0, c=0.9)
    names = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{
            "groups_from_to": (0, 0),
            "angular_quadrature": GLCProductQuadrature3DXYZ(
                n_polar=2, n_azimuthal=4, scattering_order=0),
            "inner_linear_method": "classic_richardson",
            "apply_wgdsa": apply_wgdsa,
            "l_abs_tol": 1.0e-10,
            "l_max_its": 300,
        }],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        boundary_conditions=[{"name": n, "type": t} for n, t in zip(names, boundary_types)],
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("The transport solve did not converge.")
    phi = np.array(problem.GetPhiNewLocal())
    if not np.all(np.isfinite(phi)):
        raise RuntimeError("The flux is not finite.")
    return phi


def max_rel_diff(phi, reference):
    return comm.allreduce(float(np.max(np.abs(phi / reference - 1.0))), op=MPI.MAX)


if __name__ == "__main__":
    if comm.size > 2:
        raise RuntimeError("This test runs on 1 or 2 ranks.")
    inverted = make_grid("../../../../assets/mesh/square2x2_partition_cyclic3.obj", 0.4,
                         {"nx": 2, "xcuts": [0.0]})
    shared = make_grid("cbc_distributed_cycle.obj", 0.25, {"ny": 2, "ycuts": [0.6]})

    infinite_err = max(max_rel_diff(solve(grid, ("reflecting",) * 6, True), 10.0)
                       for grid in (inverted, shared))
    mixed = ("vacuum", "reflecting") * 3
    vacuum_diff = max_rel_diff(solve(inverted, mixed, True), solve(inverted, mixed, False))
    if comm.rank == 0:
        print(f"DSA_INVERTED_INFINITE_MAX_REL_ERR={infinite_err:.6e}")
        print(f"DSA_INVERTED_VACUUM_MAX_REL_DIFF={vacuum_diff:.6e}")
