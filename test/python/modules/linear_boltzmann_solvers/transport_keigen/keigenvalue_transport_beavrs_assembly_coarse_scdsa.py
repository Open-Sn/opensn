#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""
Quarter BEAVRS assembly in 2D and 3D with CMFD and coarse SCDSA.

The central BEAVRS assembly (264 fuel pins of 1.6 % enrichment, 24 guide tubes and an instrument
tube, 975 ppm boron) is modeled in its first quadrant on a pin-resolved polygon mesh of 5153
cells, with 8-group P1 cross sections collapsed from the 361-group library of the BEAVRS CMFD
validation package (`assets/xs/beavrs_assembly_8g`). The groups form two groupsets, 0-3 and 4-7,
split at 4 eV, below which upscatter is significant. The mesh is partitioned by METIS, whose
partitions do not follow the sweep directions, so on several ranks the sweep lags the angular
fluxes of the cycles between ranks.

* dimension=2: the slice at the assembly midplane (z = 225 cm), with reflecting faces. The
  reference is the converged unaccelerated power iteration.
* dimension=3: the full height of 460 cm, with the axial materials of the package (end plugs,
  grids, plenum and the nozzle and reflector regions), reflecting radial faces and vacuum top and
  bottom. The axial layers follow every material interface and are at most `max_layer_cm` thick.
  The tall assembly has a dominance ratio close to 1, so the unaccelerated power iteration is too
  slow, and the reference is CMFD, an independent accelerator with its own tests.

CMFD and coarse SCDSA (with and without Anderson mixing) share a coarse mesh of one coarse cell per
pin cell and axial layer. In 3D, coarse SCDSA runs only with Anderson mixing: without it, the slow
axial mode of the tall assembly keeps it from meeting the stopping test in 400 updates (with 4 cm
layers), while mixing converges in 18 to 20.

The accelerators change only the iterative path, so every eigenvalue must agree with the reference
to within the eigenvalue tolerances of the solves (1e-10 each), measured within 1e-10. The fission
rates of the pin cells (and of 10 axial intervals in 3D), normalized to unit mean, agree to about
1e-7, the level of the fission-source tolerance. The acceptance tolerances are 1e-8 and 1e-6.

The collapsed cross sections weight every material by one infinite-medium spectrum, so the
eigenvalue is not a physical prediction of the assembly. The test checks the iterative methods on a
production geometry: an unstructured polygon mesh, a pin-cell coarse mesh that cuts it along the
pin boundaries, thermal upscatter and, in 3D, a tall assembly with vacuum ends.

Options: dimension (2 or 3), max_layer_cm (3D, default 2), polar and azimuthal (quadrature,
default 2 and 16), anderson_depth (default 5), anderson_start (default 10), sweeps_per_update
(default 0, the automatic choice of the solver), use_gpus (True to sweep on the GPU) and
fused_aao_sweep (True for the fused GPU sweep scheduler).
"""

import json
import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLCProductQuadrature2DXY, GLCProductQuadrature3DXYZ
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import DistributedMeshGenerator, ExtruderMeshGenerator
    from pyopensn.mesh import FromFileMeshGenerator, PETScGraphPartitioner
    from pyopensn.post import VolumePostprocessor
    from pyopensn.solver import CMFDAcceleration, CoarseSCDSAAcceleration
    from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
    from pyopensn.xs import MultiGroupXS


def get_option(name, default):
    return globals().get(name, default)


if __name__ == "__main__":
    dimension = int(get_option("dimension", 2))
    max_layer_cm = float(get_option("max_layer_cm", 2.0))
    polar = int(get_option("polar", 2))
    azimuthal = int(get_option("azimuthal", 16))
    anderson_depth = int(get_option("anderson_depth", 5))
    sweeps_per_update = int(get_option("sweeps_per_update", 0))
    anderson_start = int(get_option("anderson_start", 10))
    use_gpus = bool(get_option("use_gpus", False))
    fused_aao_sweep = bool(get_option("fused_aao_sweep", False))

    mesh_dir = "../../../../assets/mesh/beavrs_assembly"
    xs_dir = "../../../../assets/xs/beavrs_assembly_8g"
    with open(os.path.join(mesh_dir, "assembly_quarter.json")) as f:
        fixture = json.load(f)
    stacks = fixture["column_stacks"]
    pin_edges = fixture["pin_cell_edges_cm"]
    height = fixture["height_cm"]
    midplane = 225.0
    k_tolerance = 1.0e-10
    num_groups = 8
    groupsets = [(0, 3), (4, 7)]

    def material(column, z):
        """Material of column class `column` at height z."""
        return [m for bottom, m in stacks[column] if bottom <= z][-1]

    # Axial layers: every material interface, with intervals split into equal layers no thicker
    # than max_layer_cm.
    interfaces = sorted({bottom for runs in stacks for bottom, _ in runs} | {height})
    z_edges = [interfaces[0]]
    for z0, z1 in zip(interfaces[:-1], interfaces[1:]):
        n = max(1, int(-(-(z1 - z0) // max_layer_cm)))
        z_edges += [z0 + (z1 - z0) * (i + 1) / n for i in range(n)]

    if dimension == 2:
        materials = sorted({material(c, midplane) for c in range(len(stacks))})
    else:
        materials = sorted({m for runs in stacks for _, m in runs})
    cross_sections = []
    for m in materials:
        xs = MultiGroupXS()
        xs.LoadFromOpenSn(os.path.join(xs_dir, f"mat{m}.xs"))
        cross_sections.append({"block_ids": [m], "xs": xs})

    def make_problem(inner_method, max_its):
        inputs = [FromFileMeshGenerator(filename=os.path.join(mesh_dir, "assembly_quarter.vtu"))]
        if dimension == 3:
            inputs.append(ExtruderMeshGenerator(
                layers=[{"z": top, "n": 1} for top in z_edges[1:]]))
        grid = DistributedMeshGenerator(
            inputs=inputs, partitioner=PETScGraphPartitioner(type="parmetis")).Execute()
        grid.SetOrthogonalBoundaries()
        if dimension == 2:
            grid.SetBlockIDFromFunction(lambda centroid, column: material(column, midplane))
            quadrature = GLCProductQuadrature2DXY(
                n_polar=polar, n_azimuthal=azimuthal, scattering_order=1)
        else:
            grid.SetBlockIDFromFunction(lambda centroid, column: material(column, centroid.z))
            quadrature = GLCProductQuadrature3DXYZ(
                n_polar=polar, n_azimuthal=azimuthal, scattering_order=1)
        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=num_groups,
            groupsets=[
                {
                    "groups_from_to": groups,
                    "angular_quadrature": quadrature,
                    "inner_linear_method": inner_method,
                    "l_max_its": max_its,
                    "l_abs_tol": 1.0e-12,
                }
                for groups in groupsets
            ],
            xs_map=cross_sections,
            use_gpus=use_gpus,
            boundary_conditions=[
                {"name": name, "type": "reflecting"} for name in ["xmin", "xmax", "ymin", "ymax"]
            ],
            options={"verbose_inner_iterations": False, "verbose_outer_iterations": False,
                     "fused_aao_sweep": fused_aao_sweep},
        )

    coarse_mesh = {"type": "cartesian", "x_edges": pin_edges, "y_edges": pin_edges}
    if dimension == 3:
        coarse_mesh["z_edges"] = z_edges

    def pin_rates(problem):
        """Fission rates of the pin cells (and axial intervals in 3D), normalized to unit mean
        over the volumes that contain fuel. Collective."""
        axial = [(0.0, 0.0)] if dimension == 2 else [
            (height * i / 10, height * (i + 1) / 10) for i in range(10)]
        volumes = [
            RPPLogicalVolume(xmin=x0, xmax=x1, ymin=y0, ymax=y1, zmin=z0, zmax=z1,
                             infz=dimension == 2)
            for z0, z1 in axial
            for x0, x1 in zip(pin_edges[:-1], pin_edges[1:])
            for y0, y1 in zip(pin_edges[:-1], pin_edges[1:])
        ]
        pp = VolumePostprocessor(problem=problem, value_type="integral",
                                 logical_volumes=volumes, xs_multiplier="sigma_f")
        pp.Execute()
        rates = [float(sum(row)) for row in pp.GetValue()]
        fuel = [r for r in rates if r > 0.0]
        mean = sum(fuel) / len(fuel)
        return [r / mean for r in rates]

    def solve(acceleration_type, depth=0):
        """Returns the results of one solve. The problem is released on return, so only one
        problem is held at a time."""
        if acceleration_type is None:
            problem = make_problem("petsc_gmres", 50)
            solver = PowerIterationKEigenSolver(problem=problem, max_iters=2000, k_tol=k_tolerance)
        else:
            problem = make_problem("classic_richardson", 1)
            acceleration = acceleration_type(problem=problem, coarse_mesh=coarse_mesh)
            solver = PowerIterationKEigenSolver(
                problem=problem, acceleration=acceleration, max_iters=400, k_tol=k_tolerance,
                anderson_depth=depth, sweeps_per_update=sweeps_per_update,
                anderson_start=anderson_start)
        solver.Initialize()
        solver.Execute()
        return {
            "k": solver.GetEigenvalue(),
            "converged": solver.IsConverged(),
            "updates": solver.GetNumPowerIterations(),
            "sweeps": solver.GetNumSweeps(),
            "rates": pin_rates(problem),
        }

    results = {}
    if dimension == 2:
        results["PI"] = solve(None)
    results["CMFD"] = solve(CMFDAcceleration)
    if dimension == 2:
        results["coarse SCDSA"] = solve(CoarseSCDSAAcceleration)
    results["coarse SCDSA Anderson"] = solve(CoarseSCDSAAcceleration, anderson_depth)

    reference_name = "PI" if dimension == 2 else "CMFD"
    reference = results[reference_name]
    if rank == 0:
        print(f"Python {reference_name} k-eigenvalue: {reference['k']:.10f}")
        print(f"Python fuel pin volumes: {sum(r > 0.0 for r in reference['rates'])}")
        for name, result in results.items():
            k_difference = abs(result["k"] - reference["k"])
            rate_difference = max(abs(r - q) for r, q in zip(result["rates"], reference["rates"]))
            print(f"Python {name} converged: {int(result['converged'])}")
            print(f"Python {name} updates: {result['updates']}")
            print(f"Python {name} sweeps: {result['sweeps']}")
            if name != reference_name:
                print(f"Python {name} k-difference: {k_difference:.3e}")
                print(f"Python {name} pin rate difference: {rate_difference:.3e}")
