#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Uncollided production and outflow totals of a file of many point sources, written as the sums of
the rates by group in group order, and read back by a problem with particle types.

One hexahedron, the unit cube, vacuum on every face, holds the two-group data of
uncollided_rates_by_group_parallel.py (a neutron group of sigma_t = 1 and a photon group of
sigma_t = 0.1, typed by PARTICLE_TYPES). 16385 point sources lie at P = (0.47, 0.52, 0.44): the
first with strengths (1, 0), the other 16384 with (0, 2^-53). The photon production adds up to
16384 * 2^-53 = 2^-39 exactly. Summed over the sources, each 2^-53 added to 1 rounds away, so a
total accumulated in source order stays 1, 2^-39 = 1.8e-12 relative off the sum of the rates by
group, which a reader refuses (its bound is 1e-12). The writer instead derives each total as the
sum of the rates by group in group order, the order in which the reader checks them.

The script prints, from the file:
  RBGM_PRODUCTION_BY_GROUP_EXACT: 1 when "production by group" is (1, 2^-39) exactly.
  RBGM_PRODUCTION_DIFF: the attribute "production" less the sum of "production by group" in group
    order, 0 exactly.
  RBGM_OUTFLOW_DIFF: the same for "out-flow" and "out-flow by group", 0 exactly.
  RBGM_READ: 1 when a two-group problem with particle types builds with the file as its
    uncollided flux, and the production of its balance table after a solve is the file's
    production, and that of its photons the photon production of the file.
The sources are traced one by one (about 10 ms each), so the test is long.
"""

import os
import sys

import h5py
from mpi4py import MPI

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (
    DiscreteOrdinatesProblem,
    SteadyStateSourceSolver,
    UncollidedProblem,
    UncollidedSolver,
)
from pyopensn.source import PointSource
from pyopensn.xs import MultiGroupXS

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

H2_TEXT = """NUM_GROUPS 2
NUM_MOMENTS 1
PARTICLE_TYPES_BEGIN
0 neutron
1 photon
PARTICLE_TYPES_END
SIGMA_T_BEGIN
0 1.0
1 0.1
SIGMA_T_END
TRANSFER_MOMENTS_BEGIN
M_GFROM_GTO_VAL 0 0 0 0.5
M_GFROM_GTO_VAL 0 0 1 0.3
M_GFROM_GTO_VAL 0 1 1 0.02
TRANSFER_MOMENTS_END
"""
P = [0.47, 0.52, 0.44]
TINY = 2.0**-53
NUM_TINY_SOURCES = 16384
FILE_NAME = f"uncollided_rates_by_group_many_sources_np{size}.h5"


def two_group_xs():
    # Each rank reads its own copy of the file.
    path = f"uncollided_rates_by_group_many_sources_h2_np{size}_r{rank}.xs"
    with open(path, "w") as f:
        f.write(H2_TEXT)
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def make_mesh():
    grid = OrthogonalMeshGenerator(node_sets=[[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]]).Execute()
    grid.SetUniformBlockID(0)
    grid.SetOrthogonalBoundaries()
    return grid


def in_group_order(rates):
    total = 0.0
    for rate in rates:
        total += rate
    return total


if __name__ == "__main__":
    if rank == 0 and os.path.exists(FILE_NAME):
        os.remove(FILE_NAME)
    MPI.COMM_WORLD.barrier()
    xs = two_group_xs()
    sources = [PointSource(location=P, strength=[1.0, 0.0])]
    sources += [PointSource(location=P, strength=[0.0, TINY]) for _ in range(NUM_TINY_SOURCES)]
    generator = UncollidedProblem(
        mesh=make_mesh(),
        num_groups=2,
        groupsets=[{"groups_from_to": [0, 1]}],
        xs_map=[{"block_ids": [0], "xs": xs}],
        point_sources=sources,
        method="ray_trace",
        scattering_order=0,
    )
    solver = UncollidedSolver(problem=generator, file_name=FILE_NAME, progress_interval=0)
    solver.Initialize()
    solver.Execute()
    MPI.COMM_WORLD.barrier()

    rates = None
    if rank == 0:
        with h5py.File(FILE_NAME, "r") as f:
            rates = {
                "production": float(f.attrs["production"]),
                "out-flow": float(f.attrs["out-flow"]),
                "production by group": [float(v) for v in f["production by group"][()]],
                "out-flow by group": [float(v) for v in f["out-flow by group"][()]],
            }
    rates = MPI.COMM_WORLD.bcast(rates, root=0)

    read = 0
    try:
        problem = DiscreteOrdinatesProblem(
            mesh=make_mesh(),
            num_groups=2,
            groupsets=[{
                "groups_from_to": [0, 1],
                "angular_quadrature": GLCProductQuadrature3DXYZ(
                    n_polar=2, n_azimuthal=4, scattering_order=0),
            }],
            xs_map=[{"block_ids": [0], "xs": xs}],
            uncollided_flux=FILE_NAME,
        )
        collided = SteadyStateSourceSolver(problem=problem)
        collided.Initialize()
        collided.Execute()
        table = collided.ComputeBalanceTable()
        read = int(table["production_rate"] == rates["production"]
                   and table["species"]["photon"]["production_rate"]
                   == rates["production by group"][1])
    except ValueError as error:
        if rank == 0:
            print(f"the file is refused: {error}")

    if rank == 0:
        print(f"RBGM_RATES {rates!r}")
        by_group_exact = rates["production by group"] == [1.0, NUM_TINY_SOURCES * TINY]
        print(f"RBGM_PRODUCTION_BY_GROUP_EXACT={int(by_group_exact)}")
        print("RBGM_PRODUCTION_DIFF="
              f"{rates['production'] - in_group_order(rates['production by group']):.6e}")
        print("RBGM_OUTFLOW_DIFF="
              f"{rates['out-flow'] - in_group_order(rates['out-flow by group']):.6e}")
        print(f"RBGM_READ={read}")
        sys.stdout.flush()
    MPI.COMM_WORLD.barrier()
    if rank == 0:
        os.remove(FILE_NAME)
