#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""CMFD with fission in a single coarse cell.

A one-group slab has a fissile region in [0, 2] cm and a reflector in [2, 6] cm. It is reflecting
at z = 0 and has vacuum at z = 6 cm. The CMFD coarse mesh has one cell per region, so one coarse
power iteration gives the exact coarse eigenvector and its k equals the upper bound that the
eigensolve would use as its shift. A shift at that k would make the coarse operator singular and
the corrections would be skipped.

The reference k is the largest eigenvalue of the same discrete problem, from a dense matrix with
linear discontinuous elements and 4-point Gauss-Legendre quadrature that was built and solved
outside OpenSn. No correction may be skipped.
"""

from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import CMFDAcceleration, DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.xs import MultiGroupXS

K_REFERENCE = 1.08045198552

comm = MPI.COMM_WORLD


def material(name, scattering, production):
    if comm.rank == 0:
        with open(f"{name}.xs", "w") as f:
            f.write("NUM_GROUPS 1\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n0 1.0\nSIGMA_T_END\n")
            if production:
                f.write(f"SIGMA_F_BEGIN\n0 {production / 2.5}\nSIGMA_F_END\n")
                f.write("PRODUCTION_MATRIX_BEGIN\n")
                f.write(f"GPRIME_G_VAL 0 0 {production}\nPRODUCTION_MATRIX_END\n")
            f.write("TRANSFER_MOMENTS_BEGIN\n")
            f.write(f"M_GFROM_GTO_VAL 0 0 0 {scattering}\nTRANSFER_MOMENTS_END\n")
    comm.barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(f"{name}.xs")
    return xs


grid = OrthogonalMeshGenerator(node_sets=[[0.5 * i for i in range(13)]]).Execute()
grid.SetBlockIDFromFunction(lambda point, _: int(point.z > 2.0))
problem = DiscreteOrdinatesProblem(
    mesh=grid, num_groups=1,
    groupsets=[dict(groups_from_to=(0, 0),
                    angular_quadrature=GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
                    inner_linear_method="classic_richardson", l_abs_tol=1.e-10, l_max_its=50)],
    xs_map=[dict(block_ids=[0], xs=material("single_fissile_fuel", 0.6, 0.5)),
            dict(block_ids=[1], xs=material("single_fissile_reflector", 0.9, 0.0))],
    boundary_conditions=[dict(name="zmin", type="reflecting")],
    options=dict(verbose_inner_iterations=False, verbose_outer_iterations=False))
cmfd = CMFDAcceleration(problem=problem,
                        coarse_mesh=dict(type="cartesian", z_edges=[0.0, 2.0, 6.0]))
solver = PowerIterationKEigenSolver(problem=problem, acceleration=cmfd, k_tol=1.e-10, max_iters=200)
solver.Initialize()
solver.Execute()

Log(f"CONVERGED {int(solver.IsConverged())}")
Log(f"K_ERROR {abs(solver.GetEigenvalue() - K_REFERENCE)}")
Log(f"SKIPPED_CORRECTIONS {cmfd.GetNumSkippedCorrections()}")
