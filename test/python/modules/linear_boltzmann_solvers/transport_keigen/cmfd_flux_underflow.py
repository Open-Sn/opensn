#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""CMFD that does not converge until the flux is too small to test a coarse solve.

A three-group adjoint slab of ten 2 cm cells has fuel and a second material that scatters down
into the group that fissions. It has vacuum at z = 0 and is reflecting at z = 20 cm. With two
coarse groups and two coarse cells, the power iteration with CMFD does not converge. k alternates
between two values that are both more than three times too large, and the flux shrinks with every
iteration. Once the squares of the flux underflow, the norms of a coarse solve are zero and its
backward error is undefined. Such a solve is not accepted, so the corrections are skipped and the
power iteration converges without them. Accepting it kept the corrections going, and the solve
did not converge.

The reference k is the largest eigenvalue of the same discrete problem, from a dense matrix with
linear discontinuous elements and 8-point Gauss-Legendre quadrature that was built and solved
outside OpenSn.
"""

from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import LinearGraphPartitioner, OrthogonalMeshGenerator
from pyopensn.solver import CMFDAcceleration, DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.xs import MultiGroupXS

K_REFERENCE = 0.008273917356307

comm = MPI.COMM_WORLD


def material(name, sigma_t, transfer, production=()):
    """transfer: (from, to, value). production: (group born in, group causing fission, value)."""
    if comm.rank == 0:
        with open(f"{name}.xs", "w") as f:
            f.write("NUM_GROUPS 3\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n")
            f.writelines(f"{g} {value}\n" for g, value in enumerate(sigma_t))
            f.write("SIGMA_T_END\n")
            if production:
                f.write("SIGMA_F_BEGIN\n0 0.0\n1 0.0\n2 0.12\nSIGMA_F_END\n")
                f.write("PRODUCTION_MATRIX_BEGIN\n")
                f.writelines(f"GPRIME_G_VAL {g} {gp} {value}\n" for g, gp, value in production)
                f.write("PRODUCTION_MATRIX_END\n")
            f.write("TRANSFER_MOMENTS_BEGIN\n")
            f.writelines(f"M_GFROM_GTO_VAL 0 {gp} {g} {value}\n" for gp, g, value in transfer)
            f.write("TRANSFER_MOMENTS_END\n")
    comm.barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(f"{name}.xs")
    return xs


fuel = material("flux_underflow_fuel", (0.173, 0.366, 0.867),
                [(0, 0, 0.059), (0, 1, 0.035), (1, 1, 0.037), (2, 2, 0.079)],
                [(0, 2, 0.26), (1, 2, 0.031)])
other = material("flux_underflow_other", (0.191, 1.68, 0.268),
                 [(0, 0, 0.036), (0, 1, 0.092), (1, 1, 0.119), (1, 2, 0.177), (2, 2, 0.128)])
# The coarse cells are built within each rank first, so the partition decides them. The linear
# partitioner gives each of two ranks one half of the slab, which is also the coarse mesh of one
# rank.
grid = OrthogonalMeshGenerator(node_sets=[[2.0 * i for i in range(11)]],
                               partitioner=LinearGraphPartitioner()).Execute()
layout = (0, 0, 1, 0, 1, 1, 0, 1, 0, 0)
grid.SetBlockIDFromFunction(lambda point, _: layout[min(int(point.z / 2.0), 9)])
problem = DiscreteOrdinatesProblem(
    mesh=grid, num_groups=3,
    groupsets=[dict(groups_from_to=(0, 2),
                    angular_quadrature=GLProductQuadrature1DSlab(n_polar=8, scattering_order=0),
                    inner_linear_method="classic_richardson", l_max_its=1)],
    xs_map=[dict(block_ids=[0], xs=fuel), dict(block_ids=[1], xs=other)],
    boundary_conditions=[dict(name="zmax", type="reflecting")],
    options=dict(adjoint=True, verbose_inner_iterations=False, verbose_outer_iterations=False))
cmfd = CMFDAcceleration(problem=problem, coarse_groups=2,
                        coarse_mesh=dict(type="global_aggregation", size=5))
solver = PowerIterationKEigenSolver(problem=problem, acceleration=cmfd, k_tol=1.e-10,
                                    max_iters=1500)
solver.Initialize()
solver.Execute()

Log(f"CONVERGED {int(solver.IsConverged())}")
Log(f"K_RELATIVE_ERROR {abs(solver.GetEigenvalue() / K_REFERENCE - 1.0)}")
