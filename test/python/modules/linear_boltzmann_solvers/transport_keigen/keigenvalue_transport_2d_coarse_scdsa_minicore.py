#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D 7-group quarter mini-core with coarse-mesh SCDSA.

A 4 x 4 lattice of C5G7 UO2 and MOX pins (pitch 1.26 cm, 4 x 4 fine cells per pin) is surrounded
by three pin pitches of water. The xmin and ymin faces are reflecting and the xmax and ymax faces
are vacuum, as in a quarter core. The coarse cells are a pin, 2 x 2 pins as Cartesian boxes or a
reactor lattice, or rank-local or global aggregates. A coarse cell of 2 x 2 pins is about 5
thermal mean free paths thick in the water, where a piecewise-constant correction is unstable, so
this case tests the continuous prolongation and its vacuum and reflecting boundary points.

The reference is the converged unaccelerated power iteration on the same discretization. Coarse
SCDSA changes only the iterative path, so the two eigenvalues must agree to within the tolerances
of the two solves.

Options: coarse_mesh ("pin", "pin2", "lattice2", "local_aggregation" or "global_aggregation"),
sweeps (sweeps per update), adjoint (True or False), groupsets (1, or 2 to split the groups 0-2 and
3-6), coarse_groups (7 or fewer, for energy collapse), metis (True to partition the mesh with
METIS), use_gpus (True to sweep on the GPU) and fused_aao_sweep (True for the fused GPU sweep
scheduler). "pin2" gives Cartesian boxes of 2 x 2 pins and of the last row and column. "lattice2" is
a reactor lattice of pitch 2.52 cm and shape 4 x 4, whose last row and column extend past the
domain. METIS partitions do not follow the sweep directions, so the sweep lags the angular fluxes of
the cycles between ranks, and the residual includes their change.
"""

import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLCProductQuadrature2DXY
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import DistributedMeshGenerator, OrthogonalMeshGenerator
    from pyopensn.mesh import PETScGraphPartitioner
    from pyopensn.solver import CoarseSCDSAAcceleration, DiscreteOrdinatesProblem
    from pyopensn.solver import PowerIterationKEigenSolver
    from pyopensn.xs import MultiGroupXS


def get_option(name, default):
    return globals().get(name, default)


if __name__ == "__main__":
    coarse_mesh = get_option("coarse_mesh", "pin")
    sweeps = int(get_option("sweeps", 1))
    adjoint = bool(get_option("adjoint", False))
    num_groupsets = int(get_option("groupsets", 1))
    coarse_groups = int(get_option("coarse_groups", 7))
    metis = bool(get_option("metis", False))
    use_gpus = bool(get_option("use_gpus", False))
    fused_aao_sweep = bool(get_option("fused_aao_sweep", False))

    pitch = 1.26
    num_pins = 7
    num_fuel_pins = 4
    cells_per_pin = 4
    k_tolerance = 1.0e-10

    xs_water = MultiGroupXS()
    xs_water.LoadFromOpenSn("../../../../assets/xs/c5g7/XS_water.xs")
    xs_uo2 = MultiGroupXS()
    xs_uo2.LoadFromOpenSn("../../../../assets/xs/c5g7/XS_UO2.xs")
    xs_mox = MultiGroupXS()
    xs_mox.LoadFromOpenSn("../../../../assets/xs/c5g7/XS_8_7pMOX.xs")

    def make_problem():
        dx = pitch / cells_per_pin
        nodes = [i * dx for i in range(num_pins * cells_per_pin + 1)]
        if metis:
            grid = DistributedMeshGenerator(
                inputs=[OrthogonalMeshGenerator(node_sets=[nodes, nodes])],
                partitioner=PETScGraphPartitioner(type="parmetis"),
            ).Execute()
            grid.SetOrthogonalBoundaries()
        else:
            grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
        grid.SetUniformBlockID(0)
        margin = 0.5 * dx
        for i in range(num_fuel_pins):
            for j in range(num_fuel_pins):
                grid.SetBlockIDFromLogicalVolume(
                    RPPLogicalVolume(
                        xmin=i * pitch + margin,
                        xmax=(i + 1) * pitch - margin,
                        ymin=j * pitch + margin,
                        ymax=(j + 1) * pitch - margin,
                        infz=True,
                    ),
                    2 if (i + j) % 3 == 2 else 1,
                    True,
                )
        group_ranges = [(0, 6)] if num_groupsets == 1 else [(0, 2), (3, 6)]
        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=7,
            groupsets=[
                {
                    "groups_from_to": groups,
                    "angular_quadrature": GLCProductQuadrature2DXY(
                        n_polar=2, n_azimuthal=8, scattering_order=0
                    ),
                    "inner_linear_method": "classic_richardson",
                    "l_max_its": 1,
                    "l_abs_tol": 1.0e-11,
                }
                for groups in group_ranges
            ],
            xs_map=[
                {"block_ids": [0], "xs": xs_water},
                {"block_ids": [1], "xs": xs_uo2},
                {"block_ids": [2], "xs": xs_mox},
            ],
            use_gpus=use_gpus,
            boundary_conditions=[
                {"name": "xmin", "type": "reflecting"},
                {"name": "ymin", "type": "reflecting"},
            ],
            options={
                "verbose_inner_iterations": False,
                "verbose_outer_iterations": False,
                "adjoint": adjoint,
                "fused_aao_sweep": fused_aao_sweep,
            },
        )

    def coarse_mesh_spec():
        if coarse_mesh in ("pin", "pin2"):
            step = 1 if coarse_mesh == "pin" else 2
            edges = [pitch * i for i in range(0, num_pins, step)] + [pitch * num_pins]
            return {"type": "cartesian", "x_edges": edges, "y_edges": edges}
        if coarse_mesh == "lattice2":
            return {"type": "reactor_lattice", "origin": [0.0, 0.0],
                    "pitch": [2.0 * pitch, 2.0 * pitch], "shape": [4, 4]}
        return {"type": coarse_mesh, "size": 16}

    reference = PowerIterationKEigenSolver(
        problem=make_problem(), max_iters=3000, k_tol=k_tolerance
    )
    reference.Initialize()
    reference.Execute()
    k_reference = reference.GetEigenvalue()

    problem = make_problem()
    acceleration = CoarseSCDSAAcceleration(
        problem=problem, coarse_mesh=coarse_mesh_spec(), coarse_groups=coarse_groups
    )
    solver = PowerIterationKEigenSolver(
        problem=problem,
        acceleration=acceleration,
        sweeps_per_update=sweeps,
        max_iters=500,
        k_tol=k_tolerance,
    )
    solver.Initialize()
    solver.Execute()
    k = solver.GetEigenvalue()

    if rank == 0:
        print(f"Python PI k-eigenvalue: {k_reference:.10f}")
        print(f"Python PI sweeps: {reference.GetNumSweeps()}")
        print(f"Python coarse SCDSA k-eigenvalue: {k:.10f}")
        print(f"Python coarse SCDSA sweeps: {solver.GetNumSweeps()}")
        print(f"Python coarse SCDSA-PI k-difference: {abs(k - k_reference):.3e}")
        print(f"Python coarse SCDSA converged: {int(solver.IsConverged())}")
        print(f"Python coarse SCDSA skipped corrections: {acceleration.GetNumSkippedCorrections()}")
        # Unaccelerated PI needs about 480 sweeps and coarse SCDSA 60 to 140. A correction that
        # does not accelerate fails this check even if it converges.
        accelerates = solver.GetNumSweeps() < 0.5 * reference.GetNumSweeps()
        print(f"Python coarse SCDSA accelerates: {int(accelerates)}")
        ratio = solver.GetNumSweeps() / reference.GetNumSweeps()
        print(f"Python coarse SCDSA sweep ratio: {ratio:.3f}")
