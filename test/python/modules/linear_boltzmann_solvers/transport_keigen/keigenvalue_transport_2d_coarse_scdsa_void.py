#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D two-group core with void gaps and coarse-mesh SCDSA.

A quarter core of Takeda model 1 fuel (10 cm) is surrounded by a 2 cm void annulus and a
reflector, and a 2 cm void channel crosses the reflector from the core to near the edge. The xmin
and ymin faces are reflecting and the others are vacuum. The coarse cells are 2 cm squares, so some
coarse cells are entirely void. Their diffusion coefficient has no physical value. The accelerator
caps it at a multiple of V / S of the coarse cell. Without the cap the coarse matrix couples two
void cells about 1e11 times more strongly than other cells, the coarse solve fails in almost every
power iteration, and the solve is no faster than unaccelerated power iteration.

The reference is the converged unaccelerated power iteration on the same discretization. Coarse
SCDSA changes only the iterative path, so the two eigenvalues must agree to within the tolerances
of the two solves.

Options: void_sigma_t (0 for a true void, or a small total cross section).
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


def write_xs(path, sigma_t, transfer, nu_sigma_f=None):
    """Writes and loads two-group OpenSn cross sections. transfer[gfrom][gto]."""
    if rank == 0:
        write_xs_file(path, sigma_t, transfer, nu_sigma_f)
    barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(path)
    barrier()
    if rank == 0:
        os.remove(path)
    return xs


def write_xs_file(path, sigma_t, transfer, nu_sigma_f):
    lines = ["NUM_GROUPS 2", "NUM_MOMENTS 1", "SIGMA_T_BEGIN"]
    lines += [f"{g} {sigma_t[g]:.10e}" for g in range(2)] + ["SIGMA_T_END"]
    if nu_sigma_f is not None:
        lines += ["NU_SIGMA_F_BEGIN"] + [f"{g} {nu_sigma_f[g]:.10e}" for g in range(2)]
        lines += ["NU_SIGMA_F_END", "NU_BEGIN", "0 2.43", "1 2.43", "NU_END"]
        lines += ["CHI_BEGIN", "0 1.0", "1 0.0", "CHI_END"]
    lines.append("TRANSFER_MOMENTS_BEGIN")
    for gf in range(2):
        for gt in range(2):
            if transfer[gf][gt] != 0.0:
                lines.append(f"M_GFROM_GTO_VAL 0 {gf} {gt} {transfer[gf][gt]:.10e}")
    lines.append("TRANSFER_MOMENTS_END")
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    void_sigma_t = float(get_option("void_sigma_t", 0.0))
    k_tolerance = 1.0e-10

    # Takeda model 1 core and reflector (Takeda and Ikeda, Prog. Nucl. Energy 26, 1991).
    xs_core = write_xs("coarse_scdsa_void_core.xs", [2.23775e-01, 1.03864e00],
                       [[1.92423e-01, 2.28253e-02], [0.0, 8.80439e-01]],
                       [9.09319e-03, 2.90183e-01])
    xs_refl = write_xs("coarse_scdsa_void_refl.xs", [2.50367e-01, 1.64482e00],
                       [[1.93446e-01, 5.65042e-02], [0.0, 1.62452e00]])
    s = 0.5 * void_sigma_t
    xs_gap = write_xs("coarse_scdsa_void_gap.xs", [void_sigma_t, void_sigma_t],
                      [[s, 0.0], [0.0, s]])

    nodes = [0.5 * i for i in range(61)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()

    def material(point, old):
        if 10.0 < point.x < 12.0 and point.y < 25.0:
            return 2
        r = max(point.x, point.y)
        return 0 if r < 10.0 else (2 if r < 12.0 else 1)

    grid.SetBlockIDFromFunction(material)

    def make_problem():
        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=2,
            groupsets=[
                {
                    "groups_from_to": (0, 1),
                    "angular_quadrature": GLCProductQuadrature2DXY(
                        n_polar=2, n_azimuthal=16, scattering_order=0
                    ),
                    "inner_linear_method": "classic_richardson",
                    "l_max_its": 1,
                    "l_abs_tol": 1.0e-12,
                }
            ],
            xs_map=[{"block_ids": [0], "xs": xs_core}, {"block_ids": [1], "xs": xs_refl},
                    {"block_ids": [2], "xs": xs_gap}],
            boundary_conditions=[
                {"name": "xmin", "type": "reflecting"},
                {"name": "ymin", "type": "reflecting"},
            ],
            options={"verbose_inner_iterations": False, "verbose_outer_iterations": False},
        )

    reference = PowerIterationKEigenSolver(
        problem=make_problem(), max_iters=3000, k_tol=k_tolerance
    )
    reference.Initialize()
    reference.Execute()
    k_reference = reference.GetEigenvalue()

    problem = make_problem()
    edges = [2.0 * i for i in range(16)]
    acceleration = CoarseSCDSAAcceleration(
        problem=problem, coarse_mesh={"type": "cartesian", "x_edges": edges, "y_edges": edges}
    )
    solver = PowerIterationKEigenSolver(
        problem=problem, acceleration=acceleration, max_iters=500, k_tol=k_tolerance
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
        # Unaccelerated PI needs about 780 sweeps and coarse SCDSA about 65. Without the cap of the
        # void diffusion coefficient almost every correction is skipped (about 590 sweeps).
        accelerates = solver.GetNumSweeps() < 0.25 * reference.GetNumSweeps()
        print(f"Python coarse SCDSA accelerates: {int(accelerates)}")
