#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
3D 7-group pin cell with coarse-mesh SCDSA.

One C5G7 UO2 pin (pitch 1.26 cm, 4 x 4 cells, square fuel of 2 x 2 cells) is 20 cm tall with a
10 cm water reflector on top. The four side faces and the bottom are reflecting and the top is
vacuum. The opposing reflecting side faces make the sweep lag their incoming angular fluxes. The
coarse mesh is the pin-cell column cut into axial layers of 2 cm (reactor_lattice with
axial_edges), and the mesh is partitioned by METIS.

The reference is the converged unaccelerated power iteration on the same discretization. Coarse
SCDSA changes only the iterative path, so the two eigenvalues must agree to within the tolerances
of the two solves.

Options: coarse_groups (7 or fewer, for energy collapse) and sweeps (sweeps per update).
"""

import os
import sys

if "opensn_console" not in globals():
    from mpi4py import MPI
    size = MPI.COMM_WORLD.size
    rank = MPI.COMM_WORLD.rank
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLCProductQuadrature3DXYZ
    from pyopensn.mesh import DistributedMeshGenerator, ExtruderMeshGenerator
    from pyopensn.mesh import OrthogonalMeshGenerator, PETScGraphPartitioner
    from pyopensn.solver import CoarseSCDSAAcceleration, DiscreteOrdinatesProblem
    from pyopensn.solver import PowerIterationKEigenSolver
    from pyopensn.xs import MultiGroupXS


def get_option(name, default):
    return globals().get(name, default)


if __name__ == "__main__":
    coarse_groups = int(get_option("coarse_groups", 7))
    sweeps = int(get_option("sweeps", 1))

    pitch = 1.26
    cells = 4
    k_tolerance = 1.0e-10

    xs_water = MultiGroupXS()
    xs_water.LoadFromOpenSn("../../../../assets/xs/c5g7/XS_water.xs")
    xs_uo2 = MultiGroupXS()
    xs_uo2.LoadFromOpenSn("../../../../assets/xs/c5g7/XS_UO2.xs")

    def make_problem():
        xy = [pitch * i / cells for i in range(cells + 1)]
        grid = DistributedMeshGenerator(
            inputs=[
                OrthogonalMeshGenerator(node_sets=[xy, xy]),
                ExtruderMeshGenerator(layers=[dict(z=20.0, n=10), dict(z=30.0, n=5)]),
            ],
            partitioner=PETScGraphPartitioner(type="parmetis"),
        ).Execute()
        grid.SetOrthogonalBoundaries()
        low, high = pitch / cells, pitch - pitch / cells
        grid.SetBlockIDFromFunction(
            lambda point, old: 1
            if (low < point.x < high and low < point.y < high and point.z < 20.0)
            else 0
        )
        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=7,
            groupsets=[
                {
                    "groups_from_to": (0, 6),
                    "angular_quadrature": GLCProductQuadrature3DXYZ(
                        n_polar=2, n_azimuthal=4, scattering_order=0
                    ),
                    "inner_linear_method": "classic_richardson",
                    "l_max_its": 1,
                    "l_abs_tol": 1.0e-12,
                }
            ],
            xs_map=[{"block_ids": [0], "xs": xs_water}, {"block_ids": [1], "xs": xs_uo2}],
            boundary_conditions=[
                {"name": name, "type": "reflecting"}
                for name in ["xmin", "xmax", "ymin", "ymax", "zmin"]
            ],
            options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
        )

    reference = PowerIterationKEigenSolver(
        problem=make_problem(), max_iters=5000, k_tol=k_tolerance
    )
    reference.Initialize()
    reference.Execute()
    k_reference = reference.GetEigenvalue()

    problem = make_problem()
    acceleration = CoarseSCDSAAcceleration(
        problem=problem,
        coarse_mesh={
            "type": "reactor_lattice",
            "origin": [0.0, 0.0],
            "pitch": [pitch, pitch],
            "shape": [1, 1],
            "axial_edges": [2.0 * i for i in range(16)],
        },
        coarse_groups=coarse_groups,
    )
    solver = PowerIterationKEigenSolver(
        problem=problem,
        acceleration=acceleration,
        sweeps_per_update=sweeps,
        max_iters=1000,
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
        print(f"Python coarse SCDSA coarse cells: {acceleration.GetNumCoarseCells()}")
        # A correction that does not accelerate fails this check even if it converges.
        accelerates = solver.GetNumSweeps() < 0.5 * reference.GetNumSweeps()
        print(f"Python coarse SCDSA accelerates: {int(accelerates)}")
        ratio = solver.GetNumSweeps() / reference.GetNumSweeps()
        print(f"Python coarse SCDSA sweep ratio: {ratio:.3f}")
