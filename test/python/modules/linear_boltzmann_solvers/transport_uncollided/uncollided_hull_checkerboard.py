#!/usr/bin/env python3
"""Point source in a checkerboard of two materials, every cell ray traced in the hull.

The cube [0, 24 cm]^3 is meshed with 24 hexahedra per side. Two materials with total cross
sections 0.05 /cm and 0.2 /cm alternate as a three-dimensional checkerboard of cubes of side
3 cm. A unit point source is at the origin, a corner of the mesh; its three planes are vacuum
boundaries, which is exact for the uncollided flux.

The material hull is large here: besides the boundary of the cube it holds the faces between
the 512 cubes of the checkerboard, 15,552 cell faces in all, kept as 62,208 triangles. A path
from the source to a far cell crosses up to 21 planes between cubes.

The exact flux at a point is exp(-tau) / (4 pi r^2). The optical depth tau is computed from
the planes between the cubes, not from the mesh: the straight path from the origin to the
point is cut at these planes and each piece takes the material at its middle.

The test samples the flux at points inside cubes of both materials and compares it with the
exact flux. tests.json also checks the extreme scale factors of the conservation correction
and the balance that the solver reports.
"""

import math
import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
from pyopensn.math import Vector3
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import UncollidedProblem, UncollidedSolver
from pyopensn.source import PointSource
from pyopensn.xs import MultiGroupXS

SIDE = 24.0
CELLS_PER_SIDE = 24
CUBE = 3.0
# Total cross section of the cubes of even and of odd parity (1/cm).
SIGMA_T = (0.05, 0.2)
SAMPLES = [
    ("Near", (1.4, 1.6, 1.3)),
    ("Odd", (4.4, 1.6, 1.3)),
    ("Diagonal", (10.4, 10.6, 10.3)),
    ("Axis", (22.4, 1.6, 1.3)),
    ("Face", (22.4, 19.6, 1.3)),
    ("Corner", (22.4, 22.6, 22.3)),
    ("Middle", (7.4, 16.6, 13.3)),
]
# Largest relative error accepted at a sample on this mesh.
MAX_RELATIVE_ERROR = 0.10


def parity(point):
    return sum(min(int(x / CUBE), int(SIDE / CUBE) - 1) for x in point) % 2


def exact_flux(point):
    radius = math.sqrt(sum(x * x for x in point))
    cuts = {0.0, 1.0}
    for x in point:
        plane = CUBE
        while plane < SIDE and plane < x:
            cuts.add(plane / x)
            plane += CUBE
    cuts = sorted(cuts)
    tau = 0.0
    for t0, t1 in zip(cuts[:-1], cuts[1:]):
        middle = [0.5 * (t0 + t1) * x for x in point]
        tau += SIGMA_T[parity(middle)] * (t1 - t0) * radius
    return math.exp(-tau) / (4.0 * math.pi * radius * radius)


if __name__ == "__main__":
    nodes = [SIDE * i / CELLS_PER_SIDE for i in range(CELLS_PER_SIDE + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes]).Execute()
    grid.SetBlockIDFromFunction(
        lambda centroid, block_id: parity((centroid.x, centroid.y, centroid.z)))

    xs_map = []
    for block_id, sigma_t in enumerate(SIGMA_T):
        xs = MultiGroupXS()
        xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=0.0)
        xs_map.append({"block_ids": [block_id], "xs": xs})

    file_name = "uncollided_hull_checkerboard.h5"
    if rank == 0 and os.path.exists(file_name):
        os.remove(file_name)
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=xs_map,
        point_sources=[PointSource(location=[0.0, 0.0, 0.0], strength=[1.0])],
        method="ray_trace",
        ray_tracer="material_hull",
        exact_near_source_leakage=True,
        scattering_order=0,
    )
    solver = UncollidedSolver(problem=problem, file_name=file_name, progress_interval=0)
    solver.Initialize()
    solver.Execute()

    scalar_flux = problem.GetScalarFluxFieldFunction()[0]
    values = []
    for _, point in SAMPLES:
        interpolation = FieldFunctionInterpolationPoint()
        interpolation.SetPointOfInterest(Vector3(*point))
        interpolation.AddFieldFunction(scalar_flux)
        interpolation.Execute()
        values.append(interpolation.GetPointValue())
    errors = [abs(value - exact_flux(point)) / exact_flux(point)
              for value, (_, point) in zip(values, SAMPLES)]

    if rank == 0:
        if os.path.exists(file_name):
            os.remove(file_name)
        for (name, _), value in zip(SAMPLES, values):
            print(f"HullCheckerboardFlux{name}={value:.8e}")
        print(f"HullCheckerboardMaxRelativeError={max(errors):.8e}")

    if max(errors) > MAX_RELATIVE_ERROR:
        raise RuntimeError(f"The flux is too far from the exact flux at a sample: {errors}")
