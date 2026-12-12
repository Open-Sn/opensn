#!/usr/bin/env python3
"""Uncollided flux of a volumetric source seen from very far away.

The unit cube [0, 1]^3 (block 1) emits 1 /cm^3/s. The mesh continues along x with one cell to
x = distance and one cell to x = distance + 1, all in a nearly transparent material
(sigma_t = 1e-12 /cm), with vacuum boundaries. Seen from the far cell, the bounding sphere of the
source, of radius sqrt(3) / 2, subtends a cone of half-angle asin(s), s = sqrt(3) / (2 distance),
which holds the directions of the volumetric rays. Its width, 1 - cos = s^2 / (1 + cos), must not
be computed as 1 - sqrt(1 - s^2), which loses precision as s decreases and is exactly zero below
s = 1e-8: with distance = 1e9 the flux was zero. The mean flux of the far cell, its integral over
a volume of 1, is that of a point source of strength 1 at the centre of the cube,
exp(-sigma_t distance) / (4 pi distance^2), to a relative error of order 1 / distance, plus the
error of the quadrature over the cone, which integrates over the silhouette of the cube, 3.6%.
The flux is integrated over the cell rather than taken at a point, which
FieldFunctionInterpolationPoint does not locate beyond x = 1e6.

Prints:
  VolumetricFarSourceFlux: the mean scalar flux of the far cell.
  VolumetricFarSourceRelativeError: its relative error against the point source.
"""

import importlib
import math
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import UncollidedProblem, UncollidedSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

sys.path.append(os.path.dirname(__file__))
uncollided_utils = importlib.import_module("uncollided_unstructured_utils")
remove_file = uncollided_utils.remove_file
volume_integral = uncollided_utils.volume_integral

# Optional argument: the distance from the source to the far cell.
if "distance" not in globals():
    distance = 1.0e9

if __name__ == "__main__":
    grid = OrthogonalMeshGenerator(
        node_sets=[[0.0, 1.0, distance, distance + 1.0], [0.0, 1.0], [0.0, 1.0]]
    ).Execute()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=-0.1, xmax=1.1, ymin=-0.1, ymax=1.1, zmin=-0.1, zmax=1.1), 1, True
    )
    grid.SetOrthogonalBoundaries()

    sigma_t = 1.0e-12
    xs_map = []
    for block_id in (0, 1):
        xs = MultiGroupXS()
        xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=0.0)
        xs_map.append({"block_ids": [block_id], "xs": xs})

    file_name = f"uncollided_volumetric_far_source_np{size}.h5"
    remove_file(file_name)
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=xs_map,
        volumetric_sources=[VolumetricSource(block_ids=[1], group_strength=[1.0])],
        method="ray_trace",
        ray_tracer="material_hull",
        volumetric_source_directions=[12, 24, 8, 16],
        scattering_order=0,
    )
    solver = UncollidedSolver(problem=problem, file_name=file_name)
    solver.Initialize()
    solver.Execute()

    scalar_flux = problem.GetScalarFluxFieldFunction()[0]
    far_cell = RPPLogicalVolume(
        xmin=distance - 0.1, xmax=distance + 1.1, ymin=-0.1, ymax=1.1, zmin=-0.1, zmax=1.1
    )
    value = volume_integral(scalar_flux, far_cell, FieldFunctionInterpolationVolume)
    reference = math.exp(-sigma_t * distance) / (4.0 * math.pi * distance**2)
    error = abs(value / reference - 1.0)

    if rank == 0:
        print(f"VolumetricFarSourceFlux={value:.10e}")
        print(f"VolumetricFarSourceRelativeError={error:.6e}")
        sys.stdout.flush()
    remove_file(file_name)
    if not error < 0.05:
        raise RuntimeError(f"The flux far from the volumetric source is wrong: {value}")
