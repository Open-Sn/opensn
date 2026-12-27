#!/usr/bin/env python3
"""Point source at the corner of the Kobayashi dog-leg, every cell ray traced in the hull.

The geometry is one eighth of Kobayashi problem 3: the box [0, 60] x [0, 100] x [0, 60] cm
with a dog-leg duct made of four boxes. The total cross section is 0.1 /cm in the source
region and the shield and 1e-4 /cm in the duct. The cube source of the benchmark is replaced
by a point source of strength 1000 at the origin, a corner of the mesh, as in Woodsford,
Ragusa and Morel, Prog. Nucl. Energy 200 (2026) 106524. The three planes through the source
are vacuum boundaries, which is exact for the uncollided flux.

The exact flux at a point is S exp(-tau) / (4 pi r^2). The optical depth tau is computed from
the four boxes of the duct, not from the mesh: the straight path from the origin to the point
is clipped against each box.

The test samples the flux along the centerline of the duct and in the shield and compares it
with the exact flux. tests.json also checks the size of the material hull, the extreme scale
factors of the conservation correction and the balance that the solver reports.

Optional argument: conservation_correction (default True).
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
from pyopensn.mesh import FromFileMeshGenerator
from pyopensn.solver import UncollidedProblem, UncollidedSolver
from pyopensn.source import PointSource
from pyopensn.xs import MultiGroupXS

if "conservation_correction" not in globals():
    conservation_correction = True

STRENGTH = 1000.0
SIGMA_SHIELD = 0.1
SIGMA_DUCT = 1.0e-4
# The four boxes of the duct, (lower corner, upper corner), in cm.
DUCT = [
    ((0.0, 10.0, 0.0), (10.0, 50.0, 10.0)),
    ((0.0, 50.0, 0.0), (30.0, 60.0, 10.0)),
    ((30.0, 50.0, 0.0), (40.0, 60.0, 30.0)),
    ((30.0, 50.0, 30.0), (40.0, 100.0, 40.0)),
]
# Name of each sample and its point: the centerline of the duct in its four legs, the end of
# the duct, and two points in the shield.
SAMPLES = [
    ("SourceRegion", (5.0, 5.0, 5.0)),
    ("Leg1", (5.0, 30.0, 5.0)),
    ("Leg2", (20.0, 55.0, 5.0)),
    ("Leg3", (35.0, 55.0, 20.0)),
    ("Leg4", (35.0, 75.0, 35.0)),
    ("DuctEnd", (35.0, 95.0, 35.0)),
    ("ShieldNear", (25.0, 25.0, 25.0)),
    ("ShieldFar", (50.0, 80.0, 15.0)),
]
# Largest relative error accepted at a sample on the coarse mesh (4,826 tetrahedra).
MAX_RELATIVE_ERROR = 0.25


def fraction_in_box(point, lower, upper):
    """Fraction of the straight path from the origin to the point that lies in a box."""
    enter, leave = 0.0, 1.0
    for axis in range(3):
        x = point[axis]
        if x == 0.0:
            if lower[axis] > 0.0 or upper[axis] < 0.0:
                return 0.0
            continue
        t0, t1 = lower[axis] / x, upper[axis] / x
        enter = max(enter, min(t0, t1))
        leave = min(leave, max(t0, t1))
    return max(0.0, leave - enter)


def exact_flux(point):
    radius = math.sqrt(sum(x * x for x in point))
    in_duct = radius * sum(fraction_in_box(point, lower, upper) for lower, upper in DUCT)
    tau = SIGMA_DUCT * in_duct + SIGMA_SHIELD * (radius - in_duct)
    return STRENGTH * math.exp(-tau) / (4.0 * math.pi * radius * radius)


if __name__ == "__main__":
    mesh_file = os.path.abspath(os.path.join(
        os.path.dirname(__file__), "../../../../assets/mesh/kobayashi/kobayashi_dog_leg.msh"))
    grid = FromFileMeshGenerator(filename=mesh_file).Execute()

    xs_map = []
    for block_id, sigma_t in ((1, SIGMA_SHIELD), (2, SIGMA_DUCT), (3, SIGMA_SHIELD)):
        xs = MultiGroupXS()
        xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=0.0)
        xs_map.append({"block_ids": [block_id], "xs": xs})

    file_name = f"uncollided_hull_dog_leg_corner_source_{int(bool(conservation_correction))}.h5"
    if rank == 0 and os.path.exists(file_name):
        os.remove(file_name)
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=xs_map,
        point_sources=[PointSource(location=[0.0, 0.0, 0.0], strength=[STRENGTH])],
        method="ray_trace",
        ray_tracer="material_hull",
        conservation_correction=bool(conservation_correction),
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
            print(f"HullDogLegFlux{name}={value:.8e}")
        print(f"HullDogLegMaxRelativeError={max(errors):.8e}")

    if max(errors) > MAX_RELATIVE_ERROR:
        raise RuntimeError(f"The flux is too far from the exact flux at a sample: {errors}")
