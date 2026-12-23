#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Check that CBC setup with allow_cycles=False rejects a cell cycle inside one rank.

Every oblique ordinate has a cycle of cells in the cyclic3 mesh. One rank owns the whole mesh,
so the cycle is in the local cell graph.
"""

# The expected rejection follows from the mesh geometry and allow_cycles=False.

import sys

from mpi4py import MPI

from pyopensn.context import Log
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.xs import MultiGroupXS
from pyopensn.solver import DiscreteOrdinatesProblem

if __name__ == "__main__":
    if MPI.COMM_WORLD.size != 1:
        sys.exit("This test requires one rank.")
    grid = ExtruderMeshGenerator(
        inputs=[FromFileMeshGenerator(
            filename="../../../../assets/mesh/square2x2_partition_cyclic3.obj")],
        layers=[{"z": 1.0, "n": 1}],
    ).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(1.0, 0.0)
    quadrature = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=8, scattering_order=0)
    rejected = 0
    try:
        DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{
                "groups_from_to": (0, 0),
                "angular_quadrature": quadrature,
                "allow_cycles": False,
            }],
            xs_map=[{"block_ids": [0], "xs": xs}],
            sweep_type="CBC",
            use_gpus=globals().get("use_gpus", False),
        )
    except ValueError as error:
        if not str(error).startswith(
                "CBC_SPDS: Cyclic dependencies found in the local cell graph."):
            raise
        rejected = 1
        Log(str(error))
    Log(f"CBC_LOCAL_CYCLE_REJECTED={rejected}")
