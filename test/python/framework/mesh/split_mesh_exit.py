#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Writing a split mesh with more parts than ranks ends the run after the files are complete (1 rank,
2 parts).

One rank cannot read two parts, so SplitFileMeshGenerator writes them, logs why the run ends, and
aborts with exit code 0. The test checks that both messages reach the output and that the input
does not continue.
"""

import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../")))
from pyopensn.mesh import OrthogonalMeshGenerator, SplitFileMeshGenerator

if __name__ == "__main__":
    if size != 1:
        sys.exit(f"Incorrect number of processors. Expected 1 processor but got {size}.")

    nodes = [0.0, 0.5, 1.0]
    SplitFileMeshGenerator(
        inputs=[OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes])],
        num_partitions=2,
        split_mesh_dir_path="split_mesh_exit",
    ).Execute()

    raise RuntimeError("The run continued after it wrote the split mesh.")
