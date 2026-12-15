#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check that a second single-sweep WGS solve reads the first flux iterate."""

# The first sweep gives a uniform flux of 1. The second adds the response to the scattering source,
# which a separate host sweep with that source and no inflow gives. A solve that reads another flux
# iterate misses this response.

import numpy as np
from mpi4py import MPI
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def sweep(grid, quadrature, scattering, source, inflow, passes, use_gpus):
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(1.0, scattering)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        sweep_type="CBC" if use_gpus else "AAH",
        use_gpus=use_gpus,
        groupsets=[
            dict(
                groups_from_to=(0, 0),
                angular_quadrature=quadrature,
                angle_aggregation_type="single",
                allow_cycles=False,
                inner_linear_method="petsc_richardson",
                l_max_its=1,
            )
        ],
        xs_map=[dict(block_ids=[0], xs=xs)],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[source])],
        boundary_conditions=[
            dict(name=f"{axis}{side}", type="isotropic", group_strength=[inflow])
            for axis in "xyz"
            for side in ("min", "max")
        ],
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    iterates = []
    for _ in range(passes):
        solver.Execute()
        iterates.append(np.array(problem.GetPhiOldLocal()))
    return iterates


if __name__ == "__main__":
    grid = OrthogonalMeshGenerator(node_sets=[[0.0, 0.5, 1.0]] * 3).Execute()
    grid.SetUniformBlockID(0)
    quad = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=8, scattering_order=0)
    first, second = sweep(
        grid, quad, scattering=0.5, source=1.0, inflow=1.0, passes=2, use_gpus=True)
    increment, = sweep(
        grid, quad, scattering=0.0, source=0.5, inflow=0.0, passes=1, use_gpus=False)

    # The first sweep has unit source and inflow, so its exact flux is one.
    # By linearity the next sweep adds the response to uniform source 0.5 and zero inflow. The host
    # computes this response, so an error of the device sweep cannot cancel.
    # Single sweeps have no iteration error, so the limit of 1e-12 allows only for round-off.
    comm = MPI.COMM_WORLD

    def global_error(actual, expected):
        local = float(np.max(np.abs(actual - expected), initial=0.0))
        return comm.allreduce(local if np.isfinite(local) else float("inf"), op=MPI.MAX)

    first_error = global_error(first, 1.0)
    second_error = global_error(second, 1.0 + increment)
    if first_error >= 1.0e-12 or not np.isfinite(first_error):
        raise RuntimeError(f"First sweep error {first_error:.12e}")
    if second_error >= 1.0e-12 or not np.isfinite(second_error):
        raise RuntimeError(f"Second sweep error {second_error:.12e}")
    if comm.rank == 0:
        Log(f"WGS_ALIAS_MAX_ERROR={max(first_error, second_error):.16e}")
