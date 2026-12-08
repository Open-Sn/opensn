#!/usr/bin/env python3
"""Ray tracing every cell of a mesh whose cells cannot be ordered outward from the source.

The mesh, extruded over z in [0, 1] in one layer, is a square cell around the origin and a ring
of four quadrilaterals around it. The faces between ring cells are all turned the same way, so
seen from the source near the origin each ring cell flows into the next one around the ring: the
outflow graph of the cells has a cycle. With method="ray_trace" a cell is traced without waiting
for any other.

- conservation_correction=False: no cell order is needed and generation succeeds, with the same
  flux on any number of ranks. The domain is convex and filled with a pure absorber, so the flux
  at a point is the point kernel; on cells this large, the projection is only roughly that.
- conservation_correction=True: the correction needs the upwind cells first. It reports the cycle
  on any number of ranks, whether or not the ranks split the cycle.

Prints:
  CyclicOutflowFluxSum: the sum of the scalar flux at the sample points (correction off).
  CyclicOutflowCorrectionRejected: 1 if generation failed with the cycle error (correction on).
"""

import importlib
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
    from pyopensn.math import Vector3
    from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator
    from pyopensn.solver import UncollidedProblem, UncollidedSolver
    from pyopensn.source import PointSource
    from pyopensn.xs import MultiGroupXS

sys.path.append(os.path.dirname(__file__))
uncollided_utils = importlib.import_module("uncollided_unstructured_utils")
extruded_mesh = uncollided_utils.extruded_mesh
point_value = uncollided_utils.point_value

if "correction" not in globals():
    correction = False


if __name__ == "__main__":
    grid = extruded_mesh(
        ExtruderMeshGenerator, FromFileMeshGenerator, "cyclic_ring_quads.obj", height=1.0,
        num_layers=1
    )
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=0.2, c=0.0)

    file_name = f"uncollided_cyclic_outflow_{int(correction)}_np{size}.h5"
    problem = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=[{"block_ids": [0], "xs": xs}],
        point_sources=[PointSource(location=[0.13, 0.21, 0.37], strength=[1.0])],
        scattering_order=0,
        method="ray_trace",
        ray_tracer="material_hull",
        conservation_correction=correction,
    )
    solver = UncollidedSolver(problem=problem, file_name=file_name)
    solver.Initialize()

    if correction:
        rejected = False
        try:
            solver.Execute()
        except Exception as error:
            rejected = "form a cycle" in str(error) or "failed on rank 0" in str(error)
        if rank == 0:
            print(f"CyclicOutflowCorrectionRejected={int(rejected)}")
            sys.stdout.flush()
        if not rejected:
            raise RuntimeError("The cyclic outflow graph was not reported.")
    else:
        solver.Execute()
        scalar_flux = problem.GetScalarFluxFieldFunction()[0]
        points = [(4.0, 3.0, 0.5), (-3.0, 4.0, 0.5), (-4.0, -3.0, 0.5), (3.0, -4.0, 0.5)]
        flux_sum = 0.0
        for point in points:
            flux_sum += point_value(scalar_flux, point, FieldFunctionInterpolationPoint, Vector3)
        if rank == 0:
            print(f"CyclicOutflowFluxSum={flux_sum:.14e}")
            sys.stdout.flush()
    if rank == 0 and os.path.exists(file_name):
        os.remove(file_name)
