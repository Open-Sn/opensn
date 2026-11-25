#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D one-group thick medium where coarse-mesh SCDSA is unstable: no false convergence.

A square of 96 x 96 mean free paths (sigma_t 1, scattering ratio 0.99, nu sigma_f 0.012) has
reflecting xmin and ymin faces and vacuum xmax and ymax faces. The coarse cells are 16 mean free
paths thick, with a kernel radius of 0.6. On coarse cells this thick next to vacuum the coarse
diffusion correction is unstable, and with this radius the iteration converges to a spurious fixed
point near k = 0.41 where the correction is about 10 times the flux. The eigenvalue is about 1.179,
from one-group diffusion theory k_inf / (1 + L^2 B^2) with k_inf = 1.2, L^2 = 33.3 and
B^2 = 2 (pi / 192)^2. Without a test of the correction size, the power iteration reports convergence
to the spurious k. The accelerator must keep the solve from converging and warn.
"""

import os
import sys

if "opensn_console" not in globals():
    from mpi4py import MPI
    size = MPI.COMM_WORLD.size
    rank = MPI.COMM_WORLD.rank
    barrier = MPI.COMM_WORLD.Barrier
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLCProductQuadrature2DXY
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import CoarseSCDSAAcceleration, DiscreteOrdinatesProblem
    from pyopensn.solver import PowerIterationKEigenSolver
    from pyopensn.xs import MultiGroupXS
else:
    barrier = MPIBarrier


if __name__ == "__main__":
    xs_file = "coarse_scdsa_unstable.xs"
    if rank == 0:
        with open(xs_file, "w") as f:
            f.write("NUM_GROUPS 1\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n0 1.0\nSIGMA_T_END\n"
                    "NU_SIGMA_F_BEGIN\n0 0.012\nNU_SIGMA_F_END\nNU_BEGIN\n0 2.43\nNU_END\n"
                    "CHI_BEGIN\n0 1.0\nCHI_END\nTRANSFER_MOMENTS_BEGIN\n"
                    "M_GFROM_GTO_VAL 0 0 0 0.99\nTRANSFER_MOMENTS_END\n")
    barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(xs_file)
    barrier()
    if rank == 0:
        os.remove(xs_file)

    nodes = [8.0 * i for i in range(13)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLCProductQuadrature2DXY(
                    n_polar=2, n_azimuthal=16, scattering_order=0
                ),
                "inner_linear_method": "classic_richardson",
                "l_max_its": 1,
                "l_abs_tol": 1.0e-12,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
        ],
        options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
    )
    edges = [16.0 * i for i in range(7)]
    acceleration = CoarseSCDSAAcceleration(
        problem=problem,
        coarse_mesh={"type": "cartesian", "x_edges": edges, "y_edges": edges},
        prolongation_radius=0.6,
    )
    solver = PowerIterationKEigenSolver(
        problem=problem, acceleration=acceleration, max_iters=300, k_tol=1.0e-10
    )
    solver.Initialize()
    solver.Execute()

    if rank == 0:
        k = solver.GetEigenvalue()
        print(f"Python coarse SCDSA k-eigenvalue: {k:.10f}")
        print(f"Python coarse SCDSA sweeps: {solver.GetNumSweeps()}")
        # Either the solve does not converge, or it converges near the diffusion estimate. A
        # spurious convergence to k near 0.41 fails both.
        honest = (not solver.IsConverged()) or abs(k - 1.179) < 0.01
        print(f"Python coarse SCDSA no false convergence: {int(honest)}")
