#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""
3D 7-group column of C5G7 UO2 with coarse SCDSA, with and without Anderson mixing.

A column of UO2 1.26 cm square (2 x 2 fine cells) is 60 cm tall, in 30 axial layers of 2 cm. The
radial faces are reflecting and the top and bottom are vacuum. The column is 11 to 34 mean free
paths tall and loosely coupled axially, so the coarse SCDSA correction, on one coarse cell per
layer, leaves a slowly decaying axial mode, as in a tall reactor assembly. The groups form two
groupsets (0-3 and 4-6). The mesh is partitioned by METIS, whose partitions do not follow the
sweep directions, so on 4 ranks the sweep lags the angular fluxes of the cycles between ranks as
well as those of the opposing reflecting faces. All of them are part of the Anderson state.

The reference is the converged unaccelerated power iteration on the same discretization. Coarse
SCDSA and Anderson mixing change only the iterative path, so both eigenvalues must agree with the
reference to within the eigenvalue tolerances of the solves (1e-10 each). The acceptance
tolerance is 1e-8.

On 4 ranks coarse SCDSA alone takes 214 updates (428 sweeps), and with Anderson mixing of depth 5
and its defaults (4 sweeps per update, mixing after 3 plain updates) it takes 19 (152 sweeps). On
1 to 3 ranks, without the cycles between ranks, the counts are 141 and 18. Without the lagged
angular fluxes in the Anderson state, mixing takes 27 updates on 4 ranks. The bound of 23 updates
fails that defect.

Options: use_gpus (True to sweep on the GPU) and fused_aao_sweep (True for the fused GPU sweep
scheduler).
"""

import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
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
    use_gpus = bool(get_option("use_gpus", False))
    fused_aao_sweep = bool(get_option("fused_aao_sweep", False))

    pitch = 1.26
    cells = 2
    height = 60.0
    layer = 2.0
    num_layers = int(round(height / layer))
    k_tolerance = 1.0e-10

    xs_uo2 = MultiGroupXS()
    xs_uo2.LoadFromOpenSn("../../../../assets/xs/c5g7/XS_UO2.xs")

    def make_problem(method, max_its):
        xy = [pitch * i / cells for i in range(cells + 1)]
        grid = DistributedMeshGenerator(
            inputs=[
                OrthogonalMeshGenerator(node_sets=[xy, xy]),
                ExtruderMeshGenerator(layers=[dict(z=height, n=num_layers)]),
            ],
            partitioner=PETScGraphPartitioner(type="parmetis"),
        ).Execute()
        grid.SetOrthogonalBoundaries()
        grid.SetUniformBlockID(0)
        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=7,
            groupsets=[
                {
                    "groups_from_to": groups,
                    "angular_quadrature": GLCProductQuadrature3DXYZ(
                        n_polar=2, n_azimuthal=4, scattering_order=0
                    ),
                    "inner_linear_method": method,
                    "l_max_its": max_its,
                    "l_abs_tol": 1.0e-12,
                }
                for groups in [(0, 3), (4, 6)]
            ],
            xs_map=[{"block_ids": [0], "xs": xs_uo2}],
            use_gpus=use_gpus,
            boundary_conditions=[
                {"name": name, "type": "reflecting"} for name in ["xmin", "xmax", "ymin", "ymax"]
            ],
            options={"verbose_inner_iterations": False, "verbose_outer_iterations": False,
                     "fused_aao_sweep": fused_aao_sweep},
        )

    reference = PowerIterationKEigenSolver(
        problem=make_problem("petsc_gmres", 50), max_iters=5000, k_tol=k_tolerance
    )
    reference.Initialize()
    reference.Execute()
    k_reference = reference.GetEigenvalue()

    def solve(anderson_depth):
        problem = make_problem("classic_richardson", 1)
        acceleration = CoarseSCDSAAcceleration(
            problem=problem,
            coarse_mesh={
                "type": "reactor_lattice",
                "origin": [0.0, 0.0],
                "pitch": [pitch, pitch],
                "shape": [1, 1],
                "axial_edges": [layer * i for i in range(num_layers + 1)],
            },
        )
        solver = PowerIterationKEigenSolver(
            problem=problem,
            acceleration=acceleration,
            max_iters=400,
            k_tol=k_tolerance,
            anderson_depth=anderson_depth,
        )
        solver.Initialize()
        solver.Execute()
        return solver, acceleration

    plain, plain_acceleration = solve(0)
    mixed, mixed_acceleration = solve(5)

    if rank == 0:
        print(f"Python PI k-eigenvalue: {k_reference:.10f}")
        print(f"Python PI sweeps: {reference.GetNumSweeps()}")
        for name, solver, acceleration in [("plain", plain, plain_acceleration),
                                           ("Anderson", mixed, mixed_acceleration)]:
            k_difference = abs(solver.GetEigenvalue() - k_reference)
            print(f"Python {name} coarse SCDSA-PI k-difference: {k_difference:.3e}")
            print(f"Python {name} coarse SCDSA converged: {int(solver.IsConverged())}")
            print(f"Python {name} coarse SCDSA skipped corrections: "
                  f"{acceleration.GetNumSkippedCorrections()}")
            print(f"Python {name} coarse SCDSA updates: {solver.GetNumPowerIterations()}")
            print(f"Python {name} coarse SCDSA sweeps: {solver.GetNumSweeps()}")
        print(f"Python coarse cells: {mixed_acceleration.GetNumCoarseCells()}")
        fast = mixed.GetNumPowerIterations() <= 23 and mixed.GetNumSweeps() < plain.GetNumSweeps()
        print(f"Python Anderson accelerates: {int(fast)}")
