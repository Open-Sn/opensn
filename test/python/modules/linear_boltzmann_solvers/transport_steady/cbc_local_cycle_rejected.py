#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Check that CBC setup rejects a local cell cycle on both ranks.

The x cut at 0.8 in the cyclic3 mesh leaves the cycle on rank 0 and an
acyclic outer strip on rank 1. A collective check is necessary for both ranks
to reject the cycle.
"""

# The expected rejection follows from the input constraints. This check has no host AAH flux gold.

import sys

from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

from pyopensn.context import Log
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.xs import MultiGroupXS
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver

if __name__ == "__main__":
    gpu = globals().get("use_gpus", False)
    if size != 2:
        sys.exit("This test requires two ranks.")
    grid = ExtruderMeshGenerator(
        inputs=[FromFileMeshGenerator(
            filename="../../../../assets/mesh/square2x2_partition_cyclic3.obj")],
        layers=[{"z": 1.0, "n": 1}],
        partitioner=KBAGraphPartitioner(nx=2, xcuts=[0.8]),
    ).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(1.0, 0.0)
    quadrature = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=8, scattering_order=0)
    try:
        problem = DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{
                "groups_from_to": (0, 0),
                "angular_quadrature": quadrature,
                "allow_cycles": False,
            }],
            xs_map=[{"block_ids": [0], "xs": xs}],
            sweep_type="CBC", use_gpus=gpu,
        )
        SteadyStateSourceSolver(problem=problem).Initialize()
    except RuntimeError as error:
        expected = ("CBC sweep setup failed on rank 0: CBC_SPDS: "
                    "Cyclic dependencies found in the local cell graph.")
        if not str(error).startswith(expected):
            raise
        rejected = 1
        Log(f"Rank {rank}: {error}", all_ranks=True)
    else:
        rejected = 0

    rejected_ranks = MPI.COMM_WORLD.allreduce(rejected, op=MPI.SUM)
    if rank == 0:
        Log(f"CBC_LOCAL_CYCLE_REJECTED_RANKS={rejected_ranks}")
    if rejected_ranks != size:
        raise RuntimeError(f"Only {rejected_ranks} of {size} ranks rejected the cycle")
