#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""CMFD with energy groups that no fission chain can supply (issue #1375).

One-way transfer: Only group 0 fissions and emits fission neutrons. In forward mode it scatters
into group 1. The adjoint transfer goes the other way, so the group 1 adjoint flux is zero. Both
modes have the same group 0 eigenproblem. Compare with tightly converged unaccelerated forward
transport.

With identical total cross sections, the two groups have the same source-to-flux operator R.
On the fundamental spatial mode 1/R = 0.8 + 0.125/k, hence phi_1/phi_0 = 0.1/(1/R - 0.5)
in forward mode. Check this ratio and the adjoint zero relative to the peak group 0 flux.
The 1e-7 bounds allow for the 1e-10 iteration tolerances and the slab's high dominance ratio.

Unfed fissile groups: Group 0 multiplies in the first 10 cm. In the rest of the slab group 1
fissions and emits into group 0, but nothing feeds group 1. In the second case group 2 also
fissions and emits into group 1, and nothing feeds group 2. The flux of groups 1 and 2 is therefore
zero in the fundamental mode, and k is that of group 0 alone, solved here as a one-group problem
without acceleration. Group 1 scatters with a ratio of 0.95. If its starting flux were kept, its
fission neutrons would hold k near its starting value for thousands of accelerated iterations. The
second case starts from two unaccelerated iterations between reflecting boundaries, so its lagged
angular fluxes are nonzero at the start. The corrections must set the flux of the unfed groups to
exactly zero.

Scattering group: In a homogeneous slab with reflecting boundaries, group 0 only feeds itself, with
k = 0.25 / (1 - 0.5) = 0.5. Nothing feeds group 1, which scatters with a ratio of 0.9995 and does
not fission. It cannot sustain a chain reaction, so the solve must be reported as converged.
"""

import numpy as np
from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import CMFDAcceleration, DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.xs import MultiGroupXS

grid = OrthogonalMeshGenerator(node_sets=[[0.5 * i for i in range(81)]]).Execute()
grid.SetUniformBlockID(0)
xs = MultiGroupXS()
xs.LoadFromOpenSn("../../../../assets/xs/cmfd_one_way_2g.xs")
quad = GLProductQuadrature1DSlab(n_polar=8, scattering_order=0)


def solve(method, adjoint, accelerate):
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=2,
        groupsets=[dict(groups_from_to=(0, 1), angular_quadrature=quad,
                        inner_linear_method=method, l_abs_tol=1.e-12, l_max_its=200)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        options=dict(adjoint=adjoint, use_precursors=False, verbose_inner_iterations=False,
                     verbose_outer_iterations=False))
    options = {}
    if accelerate:
        cmfd = CMFDAcceleration(problem=problem, coarse_mesh="identity", coarse_groups=2)
        options["acceleration"] = cmfd
    solver = PowerIterationKEigenSolver(
        problem=problem, k_tol=1.e-10 if accelerate else 1.e-12, flux_tol=1.e-10,
        fission_source_tol=1.e-10, max_iters=500, compute_balance=True, **options)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError(f"Power iteration failed for {method}, {adjoint=}, {accelerate=}")
    if accelerate and (cmfd.GetNumAppliedCorrections() == 0 or cmfd.GetNumSkippedCorrections()):
        raise RuntimeError(f"Expected every CMFD correction to be applied for {method}, {adjoint=}")
    balance = solver.ComputeBalanceTable()
    phi = np.asarray(problem.GetPhiNewLocal()).reshape(-1, 2)
    k = solver.GetEigenvalue()
    ratio = 0. if adjoint else .1 / (.3 + .125 / k)
    error = MPI.COMM_WORLD.allreduce(np.max(abs(phi[:, 1] - ratio * phi[:, 0])), op=MPI.MAX)
    peak = MPI.COMM_WORLD.allreduce(np.max(abs(phi[:, 0])), op=MPI.MAX)
    imbalance = abs(balance["balance"] / balance["production_rate"])
    return k, solver.GetNumPowerIterations(), error / peak, imbalance


# Allow ample variation in iteration counts. Without the fix all adjoint corrections skip.
reference, iterations, _, _ = solve("petsc_gmres", False, False)
results = [solve(method, adjoint, True)
           for method in ("petsc_gmres", "classic_richardson") for adjoint in (False, True)]
Log(f"CMFD_ONE_WAY_K_ERROR {max(abs(r[0] - reference) for r in results)}")
Log(f"CMFD_ONE_WAY_SPECTRUM_ERROR {max(r[2] for r in results)}")
Log(f"CMFD_ONE_WAY_BALANCE {max(r[3] for r in results)}")
Log(f"CMFD_ONE_WAY_ACCELERATED {int(2 * max(r[1] for r in results) < iterations)}")


def material(name, sigma_f, production, scattering):
    """Write and read a material. Production entries are (to, from, value)."""
    groups = len(sigma_f)
    if MPI.COMM_WORLD.rank == 0:
        with open(f"{name}.xs", "w") as f:
            f.write(f"NUM_GROUPS {groups}\nNUM_MOMENTS 1\n")
            for key, values in (("SIGMA_T", [1.] * groups), ("SIGMA_F", sigma_f)):
                f.write(f"{key}_BEGIN\n")
                f.writelines(f"{g} {value}\n" for g, value in enumerate(values))
                f.write(f"{key}_END\n")
            if production:
                f.write("PRODUCTION_MATRIX_BEGIN\n")
                f.writelines(f"GPRIME_G_VAL {to} {gp} {value}\n" for to, gp, value in production)
                f.write("PRODUCTION_MATRIX_END\n")
            f.write("TRANSFER_MOMENTS_BEGIN\n")
            f.writelines(f"M_GFROM_GTO_VAL 0 {g} {g} {value}\n"
                         for g, value in enumerate(scattering))
            f.write("TRANSFER_MOMENTS_END\n")
    MPI.COMM_WORLD.barrier()
    result = MultiGroupXS()
    result.LoadFromOpenSn(f"{name}.xs")
    return result


unfed_grid = OrthogonalMeshGenerator(node_sets=[[float(i) for i in range(51)]]).Execute()
unfed_grid.SetBlockIDFromFunction(lambda point, _: int(point.z > 10.))


def solve_unfed(groups, reflecting, accelerate):
    fuel = material(f"unfed_fuel_{groups}", [.04] + [0.] * (groups - 1), [(0, 0, .1)],
                    [.8, .1, .1][:groups])
    blanket = material(f"unfed_blanket_{groups}", [0., .048, .048][:groups],
                       [(0, 1, .12), (1, 2, .12)][:groups - 1], [.1, .95, .95][:groups])
    boundaries = [dict(name=name, type="reflecting") for name in ("zmin", "zmax")]
    problem = DiscreteOrdinatesProblem(
        mesh=unfed_grid, num_groups=groups,
        groupsets=[dict(groups_from_to=(0, groups - 1), angular_quadrature=quad,
                        inner_linear_method="classic_richardson" if accelerate else "petsc_gmres",
                        l_abs_tol=1.e-12, l_max_its=200)],
        xs_map=[dict(block_ids=[0], xs=fuel), dict(block_ids=[1], xs=blanket)],
        boundary_conditions=boundaries if reflecting else [],
        options=dict(use_precursors=False, verbose_inner_iterations=False,
                     verbose_outer_iterations=False))
    options = {}
    if accelerate:
        if reflecting:
            start = PowerIterationKEigenSolver(problem=problem, max_iters=2)
            start.Initialize()
            start.Execute()
            options["reset_phi0"] = False
        cmfd = CMFDAcceleration(problem=problem, coarse_mesh="identity")
        options["acceleration"] = cmfd
    solver = PowerIterationKEigenSolver(problem=problem, k_tol=1.e-10, fission_source_tol=1.e-10,
                                        max_iters=100, **options)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError(f"Power iteration failed for {groups=}, {reflecting=}, {accelerate=}")
    if accelerate and cmfd.GetNumSkippedCorrections():
        raise RuntimeError(f"Expected every CMFD correction to be applied for {groups=}")
    phi = np.asarray(problem.GetPhiNewLocal()).reshape(-1, groups)
    unfed = MPI.COMM_WORLD.allreduce(np.max(abs(phi[:, 1:]), initial=0.), op=MPI.MAX)
    return solver.GetEigenvalue(), unfed


cases = [(solve_unfed(1, reflecting, False)[0], *solve_unfed(groups, reflecting, True))
         for groups, reflecting in ((2, False), (3, True))]
Log(f"CMFD_UNFED_K_ERROR {max(abs(k - k_ref) for k_ref, k, _ in cases)}")
Log(f"CMFD_UNFED_MAX_FLUX {max(flux for _, _, flux in cases)}")

problem = DiscreteOrdinatesProblem(
    mesh=grid, num_groups=2,
    groupsets=[dict(groups_from_to=(0, 1), angular_quadrature=quad,
                    inner_linear_method="petsc_gmres", l_abs_tol=1.e-12, l_max_its=200)],
    xs_map=[dict(block_ids=[0],
                 xs=material("scattering_group", [.1, 0.], [(0, 0, .25)], [.5, .9995]))],
    boundary_conditions=[dict(name=name, type="reflecting") for name in ("zmin", "zmax")],
    options=dict(verbose_inner_iterations=False, verbose_outer_iterations=False))
solver = PowerIterationKEigenSolver(
    problem=problem, k_tol=1.e-10, max_iters=100,
    acceleration=CMFDAcceleration(problem=problem, coarse_mesh="identity"))
solver.Initialize()
solver.Execute()
Log(f"CMFD_SCATTERING_GROUP_CONVERGED {int(solver.IsConverged())}")
Log(f"CMFD_SCATTERING_GROUP_K_ERROR {abs(solver.GetEigenvalue() - .5)}")
