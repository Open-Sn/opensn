#!/usr/bin/env python3
"""Uncollided flux by ray tracing every cell, on one or several MPI ranks.

With method="ray_trace" and ray_tracer="material_hull", every cell is traced against the
material hull of the mesh, which every rank holds, and then corrected for conservation from the
source outward. Each rank traces its own cells; the correction, which couples a cell to the cells
upwind of it, is done for all cells on one rank.

The argument mesh_type selects one of five problems, each with an analytic reference that does
not involve the mesh:

- "hexahedra": layers normal to x of an absorber, a void, a near-void and a second absorber. The
  optical depth to a point is the sum over the layers of sigma_t times the length of the path in
  the layer, which is the length of the path times the fraction of its x extent in the layer.
- "prisms": the same with three layers normal to z on extruded triangles. The P1 moments read back
  by a collided problem with no scattering are compared with phi Omega, which also checks that
  the file written from several ranks is read correctly on several ranks.
- "tetrahedra": a homogeneous cube, against the point kernel.
- "reflecting": a homogeneous box with two reflecting planes, against the point kernel of the
  source and of its three images.
- "polyhedra": a homogeneous box of general polyhedra, against the point kernel.

Each problem prints the largest relative error at sample points and the sum of the fluxes at
those points. The flux of a cell depends on the mesh only, not on how it is partitioned, so the
sum has the same reference value on 1, 2 and 4 ranks, to round-off. tests.json also checks that
the balance the solver reports, production = removal + outflow, closes to round-off in the
problems without reflecting planes, whose image sources are not corrected for conservation.

The optional arguments hull_tracer_search ("segment", "cell_shaft" or "source_directions"),
hull_tracer_backend and hull_tracer_direction_bins select how the tracer searches the hull, and
turn on the statistics of the tracer. The search does not change which triangles a path crosses,
so the flux sum and the number of crossings that the solver reports do not depend on it. These
runs also write a diagnostics file, for which the solver gathers the statistics of each cell:
the number of cells with paths, the sum of their paths and the largest number of crossings in a
cell must not depend on the search, on the number of ranks or on the number of threads either.
Which crossings of a path through an edge or a vertex of the hull are counted depends on
round-off, so the crossings are not compared with fixed numbers: the problem is solved again in
the same run with hull_tracer_search="segment", which searches the hierarchy for each path alone
(the unit tests compare it with hull_tracer_backend="brute_force", which tests every triangle
against every path, but is too slow here), and the script prints whether the two diagnostics
files hold the same number of crossings and the same number in each cell.

The optional argument compare_search names a search of the hull. The problem is then solved a
second time with it, and the script prints how many values of the scalar flux, over all ranks,
were compared and how many differ by at least one bit from those of the first solve, which
uses the default search unless hull_tracer_search is given. tests.json requires none to differ
and checks, in the log of the solver, that the two solves used different searches.

With the optional argument conservation_correction=False, the cells keep the flux projected
from their ray-traced values, without the conservation correction. The analytic reference and
the flux sum are checked as before; the balance the solver reports is that of the uncorrected
flux and does not close. With compare_correction=True as well, the problem is solved a second
time with the correction, and the script prints the smallest and the largest ratio of the
corrected to the uncorrected flux over all nodes, and the largest relative spread of that ratio
among the nodes of a cell. The correction scales the flux of a cell by one factor, so the
spread is round-off and the two ratios are the smallest and the largest scale factor that the
corrected solve reports.

With the optional argument num_groups > 1, for mesh_type="hexahedra" only, the source emits
1 / (g + 1) in group g and the total cross sections of group g are those of the layers times
1 + g / 2. On several ranks the conservation correction then splits the groups among
min(num_groups, ranks) correcting ranks, each of which corrects the whole mesh in its groups and
sends the scale factors back; with 3 groups on 4 ranks one rank corrects nothing. The flux of a
cell still does not depend on the partitioning, so the reference values are those of one rank.
The solver also writes a diagnostics file, whose scale factors rank 0 assembles from those of
every correcting rank; the script reads it and prints the number of cells and a checksum of the
scale factors, taken in the order of the global cell ids, which must not depend on the number
of ranks either.
"""

import importlib
import math
import os
import sys

import h5py
from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.fieldfunc import FieldFunctionInterpolationPoint
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.math import Vector3
from pyopensn.mesh import (
    ExtruderMeshGenerator,
    FromFileMeshGenerator,
    OrthogonalMeshGenerator,
)
from pyopensn.solver import (
    DiscreteOrdinatesProblem,
    SteadyStateSourceSolver,
    UncollidedProblem,
    UncollidedSolver,
)
from pyopensn.source import PointSource
from pyopensn.xs import MultiGroupXS

sys.path.append(os.path.dirname(__file__))
uncollided_utils = importlib.import_module("uncollided_unstructured_utils")
extruded_mesh = uncollided_utils.extruded_mesh
mesh_path = uncollided_utils.mesh_path
point_value = uncollided_utils.point_value
relative_error = uncollided_utils.relative_error
uncollided_3d = uncollided_utils.uncollided_3d

# Optional arguments: the problem to solve and its number of groups.
if "mesh_type" not in globals():
    mesh_type = "hexahedra"
if "num_groups" not in globals():
    num_groups = 1

# Factor of the total cross sections, and strength of the source, in each group.
GROUP_SCALES = [1.0 + 0.5 * g for g in range(num_groups)]
GROUP_STRENGTHS = [1.0 / (g + 1) for g in range(num_groups)]


def make_xs(sigma_t):
    xs = MultiGroupXS()
    if num_groups == 1:
        xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=0.0)
        return xs
    # A cross-section file of num_groups groups without scattering, written by rank 0.
    file_name = f"uncollided_ray_trace_parallel_{num_groups}g_np{size}_{sigma_t:.6e}.cxs"
    if rank == 0:
        with open(file_name, "w") as xs_file:
            xs_file.write(f"NUM_GROUPS {num_groups}\nNUM_MOMENTS 1\n\nSIGMA_T_BEGIN\n")
            for g, scale in enumerate(GROUP_SCALES):
                xs_file.write(f"{g} {sigma_t * scale!r}\n")
            xs_file.write("SIGMA_T_END\n")
    MPI.COMM_WORLD.barrier()
    xs.LoadFromOpenSn(file_name)
    MPI.COMM_WORLD.barrier()
    if rank == 0:
        os.remove(file_name)
    return xs


def layered_flux(source, point, layers, axis):
    """Point kernel through layers (lower, upper, sigma_t) normal to an axis."""
    radius = math.dist(source, point)
    x0, x1 = sorted((source[axis], point[axis]))
    optical_depth = 0.0
    for lower, upper, sigma_t in layers:
        overlap = max(0.0, min(x1, upper) - max(x0, lower))
        optical_depth += sigma_t * radius * overlap / (x1 - x0)
    return math.exp(-optical_depth) / (4.0 * math.pi * radius * radius)


def set_layers(grid, layers, axis):
    xs_map = []
    for block_id, (lower, upper, sigma_t) in enumerate(layers):
        bounds = {"infx": True, "infy": True, "infz": True}
        name = "xyz"[axis]
        del bounds[f"inf{name}"]
        bounds[f"{name}min"] = lower
        bounds[f"{name}max"] = upper
        grid.SetBlockIDFromLogicalVolume(RPPLogicalVolume(**bounds), block_id, True)
        xs_map.append({"block_ids": [block_id], "xs": make_xs(sigma_t)})
    return xs_map


if __name__ == "__main__":
    if num_groups > 1 and mesh_type != "hexahedra":
        raise ValueError("num_groups > 1 is supported for mesh_type=\"hexahedra\" only.")
    boundary_conditions = []
    scattering_order = 0
    if mesh_type == "hexahedra":
        layers = [(-1.0, -0.25, 0.8), (-0.25, 0.25, 0.0), (0.25, 0.5, 1.0e-8), (0.5, 1.0, 1.5)]
        nodes = [-1.0 + 0.125 * i for i in range(17)]
        grid = OrthogonalMeshGenerator(node_sets=[nodes] * 3).Execute()
        xs_map = set_layers(grid, layers, 0)
        source = (-0.6127, 0.0713, -0.0389)
        sample_points = [
            (-0.31, 0.44, 0.19),
            (-0.87, -0.52, 0.63),
            (-0.06, -0.31, 0.56),
            (0.19, 0.69, -0.44),
            (0.31, 0.19, 0.06),
            (0.44, -0.81, -0.69),
            (0.56, 0.06, -0.19),
            (0.94, 0.81, 0.69),
        ]

        def exact(point, group=0):
            scale = GROUP_SCALES[group]
            scaled = [(lower, upper, sigma_t * scale) for lower, upper, sigma_t in layers]
            return GROUP_STRENGTHS[group] * layered_flux(source, point, scaled, 0)

    elif mesh_type == "prisms":
        layers = [(0.0, 0.75, 0.8), (0.75, 1.25, 0.0), (1.25, 2.0, 1.5)]
        grid = extruded_mesh(
            ExtruderMeshGenerator, FromFileMeshGenerator, "triangle_mesh2x2.obj", num_layers=16
        )
        xs_map = set_layers(grid, layers, 2)
        source = (0.0441723, -0.0330477, 0.31)
        scattering_order = 1
        sample_points = [
            (0.46, 0.11, 0.57),
            (-0.39, 0.43, 0.12),
            (0.22, -0.58, 0.93),
            (-0.61, -0.27, 1.11),
            (0.33, 0.52, 1.44),
            (-0.18, 0.71, 1.87),
        ]

        def exact(point):
            return layered_flux(source, point, layers, 2)

    elif mesh_type == "tetrahedra":
        sigma_t = 35.0
        grid = FromFileMeshGenerator(filename=mesh_path("uncollided_cube_coarse.msh")).Execute()
        grid.SetUniformBlockID(0)
        xs_map = [{"block_ids": [0], "xs": make_xs(sigma_t)}]
        source = (0.0113, 0.0171, 0.0142)
        sample_points = [
            (0.0052, 0.0061, 0.0263),
            (0.0241, 0.0093, 0.0077),
            (0.0284, 0.0276, 0.0251),
            (0.0036, 0.0289, 0.0048),
            (0.0197, 0.0234, 0.0029),
        ]

        def exact(point):
            return uncollided_3d(1.0, sigma_t, source, point)

    elif mesh_type == "reflecting":
        sigma_t = 0.7
        nodes = [1.0 / 6.0 * i for i in range(13)]
        grid = OrthogonalMeshGenerator(node_sets=[nodes] * 3).Execute()
        grid.SetUniformBlockID(0)
        grid.SetOrthogonalBoundaries()
        xs_map = [{"block_ids": [0], "xs": make_xs(sigma_t)}]
        boundary_conditions = [
            {"name": "xmin", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
        ]
        source = (0.4127, 0.6713, 0.9389)
        sample_points = [
            (0.21, 0.34, 1.19),
            (1.47, 0.22, 0.63),
            (0.96, 1.71, 1.56),
            (1.81, 1.69, 0.44),
            (0.31, 1.19, 0.26),
        ]

        def exact(point):
            return sum(
                uncollided_3d(1.0, sigma_t, (sx * source[0], sy * source[1], source[2]), point)
                for sx in (1.0, -1.0)
                for sy in (1.0, -1.0)
            )

    elif mesh_type == "polyhedra":
        sigma_t = 0.1
        grid = FromFileMeshGenerator(
            filename=mesh_path("kobayashi/kobayashi_dog_leg_pmesh")
        ).Execute()
        xs_map = [{"block_ids": [1, 2, 3], "xs": make_xs(sigma_t)}]
        source = (17.3, 21.9, 19.1)
        sample_points = [
            (7.0, 9.0, 11.0),
            (33.0, 14.0, 22.0),
            (25.0, 58.0, 31.0),
            (48.0, 77.0, 12.0),
            (12.0, 91.0, 49.0),
        ]

        def exact(point):
            return uncollided_3d(1.0, sigma_t, source, point)

    else:
        raise ValueError(f"Unknown mesh_type {mesh_type}")

    file_name = f"uncollided_ray_trace_parallel_{mesh_type}.h5"
    if num_groups > 1:
        file_name = f"uncollided_ray_trace_parallel_{mesh_type}_{num_groups}g_np{size}.h5"
    # Options of the material-hull ray tracer given as arguments; any of them turns on the
    # statistics of the tracer.
    tracer_options = {
        name: globals()[name]
        for name in ("hull_tracer_search", "hull_tracer_backend", "hull_tracer_direction_bins")
        if name in globals()
    }
    solver_options = {}
    if tracer_options:
        tracer_options["hull_tracer_statistics"] = True
    if tracer_options or num_groups > 1:
        solver_options["diagnostics_file"] = file_name.replace(".h5", "_diagnostics.h5")
    if rank == 0:
        for name in (file_name, *solver_options.values()):
            if os.path.exists(name):
                os.remove(name)
    problem_options = dict(
        mesh=grid,
        num_groups=num_groups,
        groupsets=[{"groups_from_to": [0, num_groups - 1]}],
        xs_map=xs_map,
        point_sources=[PointSource(location=list(source), strength=GROUP_STRENGTHS)],
        boundary_conditions=boundary_conditions,
        exact_near_source_leakage=True,
        scattering_order=scattering_order,
        method="ray_trace",
        ray_tracer="material_hull",
    )
    if "conservation_correction" in globals():
        problem_options["conservation_correction"] = conservation_correction
    problem = UncollidedProblem(**problem_options, **tracer_options)
    solver = UncollidedSolver(problem=problem, file_name=file_name, **solver_options)
    solver.Initialize()
    solver.Execute()

    # The crossings of a solve that searches the hull for each path alone.
    crossings_match = cell_crossings_match = 0
    if tracer_options:
        reference_file_name = file_name.replace(".h5", "_segment.h5")
        reference_diagnostics = file_name.replace(".h5", "_segment_diagnostics.h5")
        reference_options = dict(tracer_options, hull_tracer_search="segment")
        reference_options.pop("hull_tracer_direction_bins", None)
        reference_problem = UncollidedProblem(**problem_options, **reference_options)
        reference_solver = UncollidedSolver(
            problem=reference_problem,
            file_name=reference_file_name,
            diagnostics_file=reference_diagnostics,
        )
        reference_solver.Initialize()
        reference_solver.Execute()
        if rank == 0:
            def cell_crossings(name):
                with h5py.File(name, "r") as diagnostics:
                    total = int(diagnostics.attrs["hull tracer crossings"])
                    ids = list(diagnostics["hull tracer cell ids"][()])
                    counts = list(diagnostics["hull tracer cell crossings"][()])
                return total, sorted(zip(ids, counts))

            total, by_cell = cell_crossings(solver_options["diagnostics_file"])
            reference_total, reference_by_cell = cell_crossings(reference_diagnostics)
            crossings_match = int(total == reference_total)
            cell_crossings_match = int(by_cell == reference_by_cell)
            for name in (reference_file_name, reference_diagnostics):
                if os.path.exists(name):
                    os.remove(name)

    num_compared_values = 0
    num_different_values = 0
    if "compare_search" in globals():
        other_file_name = file_name.replace(".h5", "_compare.h5")
        other_problem = UncollidedProblem(**problem_options, hull_tracer_search=compare_search)
        other_solver = UncollidedSolver(problem=other_problem, file_name=other_file_name)
        other_solver.Initialize()
        other_solver.Execute()
        if rank == 0 and os.path.exists(other_file_name):
            os.remove(other_file_name)
        # The local flux vectors as bytes, eight for each value.
        flux = bytes(problem.GetPhiNewLocal())
        other_flux = bytes(other_problem.GetPhiNewLocal())
        if len(flux) != len(other_flux):
            raise RuntimeError("The two solves have flux vectors of different sizes.")
        num_compared_values = MPI.COMM_WORLD.allreduce(len(flux) // 8)
        num_different_values = MPI.COMM_WORLD.allreduce(
            sum(flux[i:i + 8] != other_flux[i:i + 8] for i in range(0, len(flux), 8))
        )

    smallest_ratio = math.inf
    largest_ratio = 0.0
    largest_spread = 0.0
    if "compare_correction" in globals() and compare_correction:
        # Solve again with the conservation correction turned the other way.
        corrected_first = problem_options.get("conservation_correction", True)
        other_file_name = file_name.replace(".h5", "_compare.h5")
        other_options = dict(problem_options, conservation_correction=not corrected_first)
        other_problem = UncollidedProblem(**other_options, **tracer_options)
        other_solver = UncollidedSolver(problem=other_problem, file_name=other_file_name)
        other_solver.Initialize()
        other_solver.Execute()
        if rank == 0 and os.path.exists(other_file_name):
            os.remove(other_file_name)
        corrected = list((problem if corrected_first else other_problem).GetPhiNewLocal())
        uncorrected = list((other_problem if corrected_first else problem).GetPhiNewLocal())
        # One group, and the nodes of a cell follow one another in the flux vector.
        num_nodes = {"hexahedra": 8, "prisms": 6, "tetrahedra": 4, "reflecting": 8}[mesh_type]
        for first in range(0, len(corrected), num_nodes):
            ratios = [
                corrected[i] / uncorrected[i] for i in range(first, first + num_nodes)
            ]
            smallest_ratio = min(smallest_ratio, min(ratios))
            largest_ratio = max(largest_ratio, max(ratios))
            largest_spread = max(largest_spread, (max(ratios) - min(ratios)) / max(ratios))
        smallest_ratio = MPI.COMM_WORLD.allreduce(smallest_ratio, op=MPI.MIN)
        largest_ratio = MPI.COMM_WORLD.allreduce(largest_ratio, op=MPI.MAX)
        largest_spread = MPI.COMM_WORLD.allreduce(largest_spread, op=MPI.MAX)

    max_error = 0.0
    flux_sum = 0.0
    if num_groups == 1:
        scalar_flux = problem.GetScalarFluxFieldFunction()[0]
        for point in sample_points:
            value = point_value(scalar_flux, point, FieldFunctionInterpolationPoint, Vector3)
            max_error = max(max_error, relative_error(value, exact(point)))
            flux_sum += value
    else:
        for group, scalar_flux in enumerate(problem.GetScalarFluxFieldFunction()):
            for point in sample_points:
                value = point_value(scalar_flux, point, FieldFunctionInterpolationPoint, Vector3)
                max_error = max(max_error, relative_error(value, exact(point, group)))
                flux_sum += value

    # The scale factors of the diagnostics file, in the order of the global cell ids.
    diagnostics_cells = 0
    alpha_checksum = 0.0
    if num_groups > 1 and rank == 0:
        with h5py.File(solver_options["diagnostics_file"], "r") as diagnostics:
            cell_ids = list(diagnostics["cell ids 0"][()])
            alphas = list(diagnostics["alpha 0"][()])
        if len(alphas) != len(cell_ids) * num_groups:
            raise RuntimeError("The diagnostics file has the wrong number of scale factors.")
        diagnostics_cells = len(cell_ids)
        for position in sorted(range(len(cell_ids)), key=lambda i: cell_ids[i]):
            for g in range(num_groups):
                weight = (cell_ids[position] % 7 + 1) * (g + 1)
                alpha_checksum += weight * alphas[position * num_groups + g]

    max_p1_error = 0.0
    if scattering_order > 0:
        # Read the file back through a collided problem without scattering, whose flux is the
        # uncollided flux with all its moments.
        quadrature = GLCProductQuadrature3DXYZ(
            n_polar=4, n_azimuthal=16, scattering_order=scattering_order
        )
        collided = DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0], "angular_quadrature": quadrature}],
            xs_map=xs_map,
            uncollided_flux=file_name,
        )
        collided_solver = SteadyStateSourceSolver(problem=collided)
        collided_solver.Initialize()
        collided_solver.Execute()
        moments = collided.GetScalarFluxFieldFunction(only_scalar_flux=False)[0]
        for point in sample_points:
            dx, dy, dz = (p - q for p, q in zip(point, source))
            radius = math.sqrt(dx * dx + dy * dy + dz * dz)
            exact_scalar = exact(point)
            exact_p1 = (exact_scalar * dy / radius, exact_scalar * dz / radius,
                        exact_scalar * dx / radius)
            for moment, reference in zip(moments[1:], exact_p1):
                value = point_value(moment, point, FieldFunctionInterpolationPoint, Vector3)
                max_p1_error = max(max_p1_error, abs(value - reference) / exact_scalar)

    if rank == 0:
        print(f"RayTraceParallelMaxRelativeError={max_error:.8e}")
        print(f"RayTraceParallelFluxSum={flux_sum:.14e}")
        if "compare_search" in globals():
            print(f"RayTraceParallelComparedValues={num_compared_values}")
            print(f"RayTraceParallelDifferentValues={num_different_values}")
        if "compare_correction" in globals() and compare_correction:
            print(f"RayTraceParallelSmallestCorrectionRatio={smallest_ratio:.8e}")
            print(f"RayTraceParallelLargestCorrectionRatio={largest_ratio:.8e}")
            print(f"RayTraceParallelLargestRatioSpreadInACell={largest_spread:.3e}")
        if scattering_order > 0:
            print(f"RayTraceParallelMaxP1ScaledError={max_p1_error:.8e}")
        if tracer_options:
            print(f"RayTraceParallelCrossingsMatchSegmentSearch={crossings_match}")
            print(f"RayTraceParallelCellCrossingsMatchSegmentSearch={cell_crossings_match}")
        if num_groups > 1:
            print(f"RayTraceParallelDiagnosticsCells={diagnostics_cells}")
            print(f"RayTraceParallelDiagnosticsAlphaChecksum={alpha_checksum:.14e}")
        sys.stdout.flush()
        for name in (file_name, *solver_options.values()):
            if os.path.exists(name):
                os.remove(name)

    if max_error > 0.1:
        raise RuntimeError(f"Scalar-flux error is too large: {max_error}")
    if max_p1_error > 0.1:
        raise RuntimeError(f"P1-moment error is too large: {max_p1_error}")
