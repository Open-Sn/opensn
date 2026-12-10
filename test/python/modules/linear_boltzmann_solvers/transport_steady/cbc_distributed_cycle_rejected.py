#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Check that CBC setup rejects a two-cell cycle on all ranks.

Two faces connect the same cells. For an oblique ordinate, each cell is upwind
on one of those faces. Each rank owns one cell, so each local graph is acyclic.
"""
import sys

from mpi4py import MPI
rank, size = MPI.COMM_WORLD.rank, MPI.COMM_WORLD.size

from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.xs import MultiGroupXS
from pyopensn.solver import DiscreteOrdinatesProblem

if __name__ == "__main__":
    if size == 2:
        mesh = "cbc_distributed_cycle.obj"
        partitioner = KBAGraphPartitioner(ny=2, ycuts=[0.6])
    elif size == 3:
        # Rank zero sees only orthogonal faces. The notch between ranks one and two
        # gives the finer quadrature a cycle that the coarse quadrature does not have.
        mesh = "cbc_remote_notch.obj"
        partitioner = KBAGraphPartitioner(nx=3, xcuts=[0.5, 0.6])
    else:
        sys.exit("This test requires two or three ranks")
    grid = ExtruderMeshGenerator(
        inputs=[FromFileMeshGenerator(filename=mesh)],
        layers=[{"z": 0.25, "n": 1}],
        partitioner=partitioner,
    ).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    if size == 2:
        xs.CreateSimpleOneGroup(1.0, 0.0)
        azimuthal_counts = [8]
    else:
        xs.LoadFromOpenSn("../../../../assets/xs/cbc_cycles_2g.xs")
        azimuthal_counts = [4, 8]
    groupsets = [
        {"groups_from_to": (g, g), "allow_cycles": False,
         "angular_quadrature": GLCProductQuadrature3DXYZ(
             n_polar=2, n_azimuthal=n, scattering_order=0)}
        for g, n in enumerate(azimuthal_counts)
    ]
    try:
        DiscreteOrdinatesProblem(
            mesh=grid, num_groups=len(groupsets), groupsets=groupsets,
            xs_map=[{"block_ids": [0], "xs": xs}], sweep_type="CBC",
            use_gpus=globals().get("use_gpus", False),
        )
    except RuntimeError as error:
        message = str(error)
        if not all(token in message for token in
                   ("CBC", "ordering", "global cell dependency cycle", "rank", "cell")):
            raise
        print(f"CBC_GLOBAL_CYCLE_REJECTED_RANK_{rank}=1", flush=True)
        print(message, flush=True)
    else:
        sys.exit("CBC accepted a genuine cross-rank cell cycle")
