#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Check that every rank rejects CBC setup with allow_cycles=False.

With two ranks, two faces connect the same cells. For an oblique ordinate, each cell is
upwind on one face. Each rank owns one cell, so each local graph is acyclic. With three
ranks, the notch between ranks 1 and 2 creates a cycle only for the finer quadrature.
"""

# The expected rejection follows from the input constraints. This check has no host AAH flux gold.

import sys

from mpi4py import MPI
rank, size = MPI.COMM_WORLD.rank, MPI.COMM_WORLD.size

from pyopensn.context import Log
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator, KBAGraphPartitioner
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.xs import MultiGroupXS
from pyopensn.solver import DiscreteOrdinatesProblem

if __name__ == "__main__":
    if size == 2:
        mesh = "cbc_distributed_cycle.obj"
        partitioner = KBAGraphPartitioner(ny=2, ycuts=[0.6])
    elif size == 3:
        # Only the fine quadrature cycles at the notch between ranks one and two.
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
    if size == 3:
        # The notch must be acyclic for both groups on the coarse quadrature.
        coarse = [dict(groupset, angular_quadrature=groupsets[0]["angular_quadrature"])
                  for groupset in groupsets]
        DiscreteOrdinatesProblem(
            mesh=grid, num_groups=len(coarse), groupsets=coarse,
            xs_map=[{"block_ids": [0], "xs": xs}], sweep_type="CBC",
        )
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
        rejected = 1
        Log(message, all_ranks=True)
    else:
        rejected = 0

    rejected_ranks = MPI.COMM_WORLD.allreduce(rejected, op=MPI.SUM)
    if rank == 0:
        Log(f"CBC_GLOBAL_CYCLE_REJECTED_RANKS={rejected_ranks}")
    if rejected_ranks != size:
        raise RuntimeError(f"Only {rejected_ranks} of {size} ranks rejected the cycle")
