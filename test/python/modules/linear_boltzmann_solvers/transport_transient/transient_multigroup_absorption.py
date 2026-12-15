#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Backward-Euler steps of a 17-group pure absorber in an infinite medium.

A box with reflecting boundaries on all faces holds a uniform pure absorber with a uniform
isotropic source Q_g. With zero initial flux, the scalar flux of group g after step k is uniform
and obeys the backward-Euler recurrence

  phi_g^k = (phi_g^{k-1} / (v_g dt) + Q_g) / (1 / (v_g dt) + sigma_g),

so phi_g^k = Q_g / sigma_g * (1 - (1 + v_g dt sigma_g)^(-k)). The test compares each node value
with this closed form. It is independent of the transport code.

The 17 groups fill full SIMD lanes of the sweep kernels and leave a remainder group. The sweep
computes the time history term (1 / (v dt)) M psi^{k-1} for each direction. Thus the test checks
the history term and the source term of the transient sweep kernels.

Options: sweep_type ("AAH" or "CBC"), mesh ("hex" for the fixed-node kernels, "poly" for the
generic kernels).
Check: MULTIGROUP_TRANSIENT_ERROR, the maximum absolute error over the nodes, groups and steps.
"""

# The gold is the host AAH result with allow_cycles=True. AAH may lag at rank boundaries and CBC
# only at face cycles, so differences within the iteration tolerance are expected. The backward
# Euler absorption solution gives a zero-error target for each group.

import os
import sys
from math import inf, isfinite

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.context import Log
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator, OrthogonalMeshGenerator
from pyopensn.xs import MultiGroupXS
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.source import VolumetricSource
from pyopensn.solver import DiscreteOrdinatesProblem, TransientSolver

if __name__ == "__main__":
    sweep_type = globals().get("sweep_type", "AAH")
    mesh = globals().get("mesh", "hex")
    if mesh == "hex":
        grid = OrthogonalMeshGenerator(node_sets=[[0.0, 0.5, 1.0]] * 3).Execute()
    else:
        # The extruded polygons give 6, 8 and 10 nodes per cell and create sweep cycles.
        grid = ExtruderMeshGenerator(
            inputs=[
                FromFileMeshGenerator(
                    filename="../../../../assets/mesh/square2x2_partition_cyclic3.obj"
                )
            ],
            layers=[{"z": 0.5, "n": 2}],
        ).Execute()
        grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)

    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/absorber_17g_td.cxs")
    groups = xs.num_groups
    sigma = list(xs.sigma_t)
    # The velocities in absorber_17g_td.cxs.
    velocity = [0.75 + g / 8.0 for g in range(groups)]
    sources = [0.25 + (g + 1) / 13.0 for g in range(groups)]

    quadrature = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=4, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        time_dependent=True,
        num_groups=groups,
        sweep_type=sweep_type,
        groupsets=[
            {
                "groups_from_to": (0, groups - 1),
                "angular_quadrature": quadrature,
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-13,
                "l_max_its": 300,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": face, "type": "reflecting"}
            for face in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
        ],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=sources)],
        options={"save_angular_flux": True},
    )
    dt = 0.125
    solver = TransientSolver(problem=problem, dt=dt, theta=1.0, initial_state="zero")
    solver.Initialize()

    max_error = 0.0
    for step in (1, 2, 3):
        solver.Advance()
        exact = [
            sources[g] / sigma[g] * (1.0 - (1.0 + velocity[g] * dt * sigma[g]) ** (-step))
            for g in range(groups)
        ]
        phi = problem.GetPhiNewLocal()
        # A rank can own no cells, but missing output on all ranks must fail.
        if MPI.COMM_WORLD.allreduce(len(phi), op=MPI.SUM) == 0:
            max_error = inf
        for index, value in enumerate(phi):
            if not isfinite(value):
                max_error = inf
                break
            max_error = max(max_error, abs(value - exact[index % groups]))

    max_error = MPI.COMM_WORLD.allreduce(max_error, op=MPI.MAX)
    if rank == 0:
        Log(f"MULTIGROUP_TRANSIENT_ERROR {max_error:.6e}")
