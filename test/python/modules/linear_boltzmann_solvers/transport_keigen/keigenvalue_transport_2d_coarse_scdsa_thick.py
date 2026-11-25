#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D one-group thick and heterogeneous media with coarse-mesh SCDSA.

case = "homogeneous": a square of 96 x 96 mean free paths (sigma_t 1, scattering ratio 0.99,
nu sigma_f 0.012) with reflecting xmin and ymin faces and vacuum xmax and ymax faces, on 4-mfp
transport cells. The coarse mesh is 6 x 6 cells of 16 mfp. A coarse cell that thick cannot carry
the error modes between one mean free path and its size, which the sweep barely damps, and next to
vacuum the correction is unstable. The accelerator splits it into cells of at most
max_coarse_cell_mfp (3) mean free paths. Without the split the solve does not converge in 1000
power iterations.

case = "checkerboard": an 8 x 8 checkerboard of 1-mfp squares of fuel (scattering ratio 0.9),
scatterer (0.99), and pure absorber, with reflecting xmin and ymin faces and vacuum elsewhere, on
two ranks. Early corrections from the flat flux change sign, and without the positivity limit of
the correction the iteration converged to a higher mode, k = 0.068 instead of 0.224.

The reference is the converged unaccelerated power iteration with GMRES inner solves on the same
discretization. Coarse
SCDSA changes only the iterative path, so the two eigenvalues must agree to within the tolerances
of the two solves.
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


def get_option(name, default):
    return globals().get(name, default)


def one_group_xs(path, scattering_ratio, nu_sigma_f):
    """Writes and loads one-group cross sections with sigma_t = 1."""
    if rank == 0:
        lines = ["NUM_GROUPS 1", "NUM_MOMENTS 1", "SIGMA_T_BEGIN", "0 1.0", "SIGMA_T_END"]
        if nu_sigma_f > 0.0:
            lines += ["NU_SIGMA_F_BEGIN", f"0 {nu_sigma_f}", "NU_SIGMA_F_END", "NU_BEGIN",
                      "0 2.43", "NU_END", "CHI_BEGIN", "0 1.0", "CHI_END"]
        lines += ["TRANSFER_MOMENTS_BEGIN", f"M_GFROM_GTO_VAL 0 0 0 {scattering_ratio}",
                  "TRANSFER_MOMENTS_END"]
        with open(path, "w") as f:
            f.write("\n".join(lines) + "\n")
    barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(path)
    barrier()
    if rank == 0:
        os.remove(path)
    return xs


if __name__ == "__main__":
    case = get_option("case", "homogeneous")
    k_tolerance = 1.0e-10

    if case == "homogeneous":
        nodes = [4.0 * i for i in range(25)]
        coarse_edges = [16.0 * i for i in range(7)]
        xs_map = [{"block_ids": [0], "xs": one_group_xs("coarse_scdsa_thick.xs", 0.99, 0.012)}]

        def material(point, old):
            return 0
    else:
        nodes = [0.5 * i for i in range(17)]
        coarse_edges = [1.0 * i for i in range(9)]
        xs_map = [{"block_ids": [0], "xs": one_group_xs("coarse_scdsa_fuel.xs", 0.9, 0.12)},
                  {"block_ids": [1], "xs": one_group_xs("coarse_scdsa_scatterer.xs", 0.99, 0.0)},
                  {"block_ids": [2], "xs": one_group_xs("coarse_scdsa_absorber.xs", 0.0, 0.0)}]

        def material(point, old):
            return (int(point.x) + 2 * int(point.y)) % 3

    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetBlockIDFromFunction(material)

    def make_problem(inner):
        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[
                {
                    "groups_from_to": (0, 0),
                    "angular_quadrature": GLCProductQuadrature2DXY(
                        n_polar=2, n_azimuthal=16, scattering_order=0
                    ),
                    **inner,
                }
            ],
            xs_map=xs_map,
            boundary_conditions=[
                {"name": "xmin", "type": "reflecting"},
                {"name": "ymin", "type": "reflecting"},
            ],
            options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
        )

    # The reference converges the inner problem with GMRES. With one sweep per power iteration it
    # needs more than 20000 iterations on the homogeneous case.
    reference = PowerIterationKEigenSolver(
        problem=make_problem({"inner_linear_method": "petsc_gmres", "l_max_its": 200,
                              "l_abs_tol": 1.0e-11}),
        max_iters=2000,
        k_tol=k_tolerance,
    )
    reference.Initialize()
    reference.Execute()
    k_reference = reference.GetEigenvalue()

    problem = make_problem(
        {"inner_linear_method": "classic_richardson", "l_max_its": 1, "l_abs_tol": 1.0e-12}
    )
    acceleration = CoarseSCDSAAcceleration(
        problem=problem,
        coarse_mesh={"type": "cartesian", "x_edges": coarse_edges, "y_edges": coarse_edges},
    )
    solver = PowerIterationKEigenSolver(
        problem=problem, acceleration=acceleration, max_iters=1000, k_tol=k_tolerance
    )
    solver.Initialize()
    solver.Execute()
    k = solver.GetEigenvalue()

    if rank == 0:
        print(f"Python PI k-eigenvalue: {k_reference:.10f}")
        print(f"Python PI power iterations: {reference.GetNumPowerIterations()}")
        print(f"Python coarse SCDSA k-eigenvalue: {k:.10f}")
        print(f"Python coarse SCDSA sweeps: {solver.GetNumSweeps()}")
        print(f"Python coarse SCDSA-PI k-difference: {abs(k - k_reference):.3e}")
        print(f"Python coarse SCDSA converged: {int(solver.IsConverged())}")
        print(f"Python coarse SCDSA coarse cells: {acceleration.GetNumCoarseCells()}")
        # Coarse SCDSA needs about 40 to 90 power iterations of one sweep each, the reference 80 to
        # 290 power iterations of many sweeps each.
        accelerates = solver.GetNumSweeps() < 150
        print(f"Python coarse SCDSA accelerates: {int(accelerates)}")
