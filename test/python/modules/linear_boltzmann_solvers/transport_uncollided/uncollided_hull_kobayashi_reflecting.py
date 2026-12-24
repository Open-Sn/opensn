#!/usr/bin/env python3
"""Kobayashi problem 3 with reflecting planes, every cell ray traced in the material hull.

One eighth of OECD/NEA problem 3 (NSC/DOC(2000)4) with reflecting planes at x = 0, y = 0 and
z = 0. The source of 1 /cm^3/s in the cube [0, 10 cm]^3 is replaced by eight point sources of
strength 125 at the points of the two-point Gauss rule of the cube. Every cell is ray traced
(method="ray_trace") in the material hull. The seven images of each source across the
reflecting planes are traced in the hull unfolded across these planes.

The uncollided flux of this problem is the flux of case i of the benchmark (no scattering).
The test compares it at benchmark points outside the source cube with Table 4 of the
benchmark; the difference comes from the eight-point representation of the source and from
the coarse mesh (4,826 tetrahedra). tests.json also checks the production rate, which is the
strength of the eight sources in the octant, and the balance that the solver reports.
"""

import os
import sys
from itertools import product
from math import sqrt

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
from pyopensn.math import Vector3
from pyopensn.mesh import FromFileMeshGenerator
from pyopensn.solver import UncollidedProblem, UncollidedSolver
from pyopensn.source import PointSource
from pyopensn.xs import MultiGroupXS

sys.path.append(os.path.dirname(__file__))
from kobayashi_dog_leg_model import REFERENCE_POINTS

SIGMA_T = {1: 0.1, 2: 1.0e-4, 3: 0.1}
# Benchmark points sampled: (line, index on the line). The first point of line 3A is in the
# source cube, where eight point sources do not represent the source.
SAMPLES = [("3A", 1), ("3A", 3), ("3A", 5), ("3A", 9), ("3B", 2), ("3B", 5), ("3C", 0),
           ("3C", 3)]
# Largest relative difference from Table 4 accepted at a sample on this mesh.
MAX_RELATIVE_DIFFERENCE = 0.15


if __name__ == "__main__":
    mesh_file = os.path.abspath(os.path.join(
        os.path.dirname(__file__), "../../../../assets/mesh/kobayashi/kobayashi_dog_leg.msh"))
    grid = FromFileMeshGenerator(filename=mesh_file).Execute()
    grid.SetOrthogonalBoundaries()

    xs_map = []
    for block_id, sigma_t in SIGMA_T.items():
        xs = MultiGroupXS()
        xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=0.0)
        xs_map.append({"block_ids": [block_id], "xs": xs})

    nodes = (5.0 - 5.0 / sqrt(3.0), 5.0 + 5.0 / sqrt(3.0))
    sources = [PointSource(location=list(point), strength=[125.0])
               for point in product(nodes, repeat=3)]

    file_name = "uncollided_hull_kobayashi_reflecting.h5"
    if rank == 0 and os.path.exists(file_name):
        os.remove(file_name)
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=xs_map,
        point_sources=sources,
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"}, {"name": "xmax", "type": "vacuum"},
            {"name": "ymin", "type": "reflecting"}, {"name": "ymax", "type": "vacuum"},
            {"name": "zmin", "type": "reflecting"}, {"name": "zmax", "type": "vacuum"},
        ],
        method="ray_trace",
        ray_tracer="material_hull",
        exact_near_source_leakage=True,
        scattering_order=0,
    )
    solver = UncollidedSolver(problem=problem, file_name=file_name, progress_interval=0)
    solver.Initialize()
    solver.Execute()

    scalar_flux = problem.GetScalarFluxFieldFunction()[0]
    values, differences = [], []
    for line, index in SAMPLES:
        point, case_i, _ = REFERENCE_POINTS[line][index]
        interpolation = FieldFunctionInterpolationPoint()
        interpolation.SetPointOfInterest(Vector3(*point))
        interpolation.AddFieldFunction(scalar_flux)
        interpolation.Execute()
        values.append(interpolation.GetPointValue())
        differences.append(abs(values[-1] - case_i) / case_i)

    if rank == 0:
        if os.path.exists(file_name):
            os.remove(file_name)
        for (line, index), value in zip(SAMPLES, values):
            print(f"HullKobayashiReflecting_{line}_{index + 1}={value:.8e}")
        print(f"HullKobayashiReflectingMaxRelativeDifference={max(differences):.8e}")

    if max(differences) > MAX_RELATIVE_DIFFERENCE:
        raise RuntimeError(f"The flux is too far from Table 4 at a sample: {differences}")
