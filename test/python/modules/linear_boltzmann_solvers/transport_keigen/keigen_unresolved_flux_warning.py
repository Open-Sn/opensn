#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""The check of the largest eigenvalue warns without changing the status of a solve.

A slab of 13 cells of 0.5 cm with vacuum boundaries holds two materials with three energy groups,
solved with linear discontinuous elements and S4. The groups exchange almost no neutrons: the cross
sections that couple them are 1e-5 to 1e-13 of the total one. Each group therefore has nearly its
own eigenvalue, and the largest one belongs to group 0.

The reference eigenvalues come from a dense matrix of the same discretization, assembled here with
NumPy, independently of OpenSn. The sweep of every direction is inverted for unit nodal sources,
which gives the flux response T, and k (I - T S) x = T F x is solved for all eigenvalues. The two
largest are 0.945407488 and 0.627013675.

A first solve with other cross sections leaves a flux of about 6e-4 of that of group 0 in groups 1
and 2. The cross sections then change, and a power iteration continues from that flux
(reset_phi0=False). It converges to the largest eigenvalue, and the flux of groups 1 and 2 decays
below the cutoff of the check of the largest eigenvalue. In an infinite medium, group 1 of the
second material could sustain 1.507, more than k, so the check fails. With the leakage of this slab
it sustains less, and k is the largest eigenvalue. The check must therefore warn and leave the
status of the solve as it is: the continued solve and a solve from the flat flux must both converge
to the reference.
"""

import numpy as np
from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
cells = (7, 6)
groups = 3
width = 0.5


def material(name, scatter, production):
    """Write and read a material with a total cross section of 1 / cm.

    Rows of the matrices are the groups that receive neutrons, columns those that emit them.
    """
    rates = production.sum(axis=0) / 2.5
    if comm.rank == 0:
        with open(f"{name}.xs", "w") as f:
            f.write("NUM_GROUPS 3\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n0 1\n1 1\n2 1\nSIGMA_T_END\n")
            f.write("SIGMA_F_BEGIN\n")
            f.writelines(f"{g} {rate:.17g}\n" for g, rate in enumerate(rates))
            f.write("SIGMA_F_END\nPRODUCTION_MATRIX_BEGIN\n")
            f.writelines(f"GPRIME_G_VAL {g} {gp} {production[g, gp]:.17g}\n"
                         for g, gp in zip(*np.nonzero(production)))
            f.write("PRODUCTION_MATRIX_END\nTRANSFER_MOMENTS_BEGIN\n")
            f.writelines(f"M_GFROM_GTO_VAL 0 {gp} {g} {scatter[g, gp]:.17g}\n"
                         for g, gp in zip(*np.nonzero(scatter)))
            f.write("TRANSFER_MOMENTS_END\n")
    comm.barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(f"{name}.xs")
    return xs


def node_blocks(matrices):
    """Return the block-diagonal matrix that applies the group matrix of its material at a node."""
    per_node = np.repeat(matrices, 2 * np.array(cells), axis=0)
    out = np.zeros((groups * len(per_node), groups * len(per_node)))
    for i, block in enumerate(per_node):
        out[groups * i:groups * (i + 1), groups * i:groups * (i + 1)] = block
    return out


def eigenvalues(scatter, production):
    """Return the two largest eigenvalues of the linear discontinuous S4 discretization."""
    n = sum(cells)
    mass = width * np.array([[2., 1.], [1., 2.]]) / 6
    response = np.zeros((2 * n, 2 * n))
    for mu, weight in zip(*np.polynomial.legendre.leggauss(4)):
        edge = np.eye(2)[int(mu < 0)]
        diagonal = mass + mu * np.array([[-.5, .5], [-.5, .5]]) + abs(mu) * np.outer(edge, edge)
        upwind = np.eye(n, k=-int(np.sign(mu)))
        incoming = np.kron(upwind, abs(mu) * np.outer(edge, edge[::-1]))
        operator = np.kron(np.eye(n), diagonal) - incoming
        response += weight * .5 * np.linalg.solve(operator, np.kron(np.eye(n), mass))
    response = np.kron(response, np.eye(groups))
    loss = np.eye(len(response)) - response @ node_blocks(scatter)
    births = response @ node_blocks(production)
    values, modes = np.linalg.eig(np.linalg.solve(loss, births))
    j = values.real.argmax()
    residual = np.linalg.norm(values[j] * (loss @ modes[:, j]) - births @ modes[:, j])
    if abs(values[j].imag) > 1.e-10 or residual > 1.e-12:
        raise RuntimeError("The reference eigenvalue problem was not solved")
    return sorted(values.real, reverse=True)[:2]


# Cross sections in 1 / cm, one matrix for each material.
scatter = np.array([
    [
        [0.4046962475863697, 1.5697257765626536e-06, 1.5886389860234934e-06],
        [1.1918995740790373e-08, 0.5801418626697125, 4.815946908676368e-07],
        [7.306418119818088e-06, 3.5007113562443596e-06, 0.8195419291937679],
    ],
    [
        [0.8492164324150399, 2.3258870540549324e-11, 1.0801895720060575e-10],
        [5.780362324505368e-11, 0.9303646606940665, 6.222244058462143e-11],
        [4.729394825281572e-13, 1.1263189925084542e-12, 0.5640925572270783],
    ],
])
production = np.array([
    [
        [0.2631835549270319, 1.5528147712139312e-07, 1.0554832157502502e-06],
        [2.0477227613880188e-07, 0.20868515731465467, 1.0129471781674448e-07],
        [2.936809017979449e-06, 7.923811887822481e-07, 0.09533624781952951],
    ],
    [
        [0.28064556322798384, 1.8139443378916145e-11, 1.7061039887854387e-13],
        [1.1296514930433524e-11, 0.10494673603652283, 1.0598352386207323e-10],
        [9.102524898477016e-11, 2.4029476094513765e-11, 0.33922695089293153],
    ],
])
first_scatter = np.eye(groups) * .5
first_scatter[1:, 0] = 0.000292242241188781
first_xs = material("unresolved_first", first_scatter, np.diag([.25, 0., 0.]))
xss = [material(f"unresolved_{m}", scatter[m], production[m]) for m in range(2)]
largest, second = eigenvalues(scatter, production)
Log(f"REFERENCE_K {largest:.10f}")
Log(f"REFERENCE_SECOND_K {second:.10f}")

grid = OrthogonalMeshGenerator(node_sets=[[width * i for i in range(1 + sum(cells))]]).Execute()
grid.SetBlockIDFromFunction(lambda p, old: int(p.z > cells[0] * width))
quad = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)
problem = DiscreteOrdinatesProblem(
    mesh=grid, num_groups=groups, xs_map=[dict(block_ids=[0, 1], xs=first_xs)],
    groupsets=[dict(groups_from_to=(0, groups - 1), angular_quadrature=quad,
                    inner_linear_method="petsc_gmres", l_abs_tol=1.e-11, l_max_its=200)],
    options=dict(use_precursors=False, verbose_inner_iterations=False,
                 verbose_outer_iterations=False))
first = PowerIterationKEigenSolver(problem=problem, k_tol=1.e-9, max_iters=600)
first.Initialize()
first.Execute()
if not first.IsConverged():
    raise RuntimeError("The first solve did not converge")
problem.SetXSMap(xs_map=[dict(block_ids=[m], xs=xs) for m, xs in enumerate(xss)])
for name, reset in (("Continued", False), ("Flat", True)):
    solver = PowerIterationKEigenSolver(name=name, problem=problem, reset_phi0=reset,
                                        max_iters=300, k_tol=1.e-8)
    solver.Initialize()
    solver.Execute()
    Log(f"{name.upper()}_K_ERROR {abs(solver.GetEigenvalue() / largest - 1.):.3e}")
    Log(f"{name.upper()}_CONVERGED {int(solver.IsConverged())}")
