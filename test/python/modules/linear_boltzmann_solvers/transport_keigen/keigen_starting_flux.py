#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Starting flux of k-eigenvalue solves.

With reset_phi0=True, the default, every Execute() starts from a flat flux, except the first one
after a restart file was read. With reset_phi0=False it continues from the flux in the problem.

The slab is homogeneous with reflecting boundaries, so its flux is flat and the eigenvalue of a
group g that only feeds itself is k_g = production_g / (sigma_t - sigma_s_g). The largest k_g is the
fundamental eigenvalue. Group 0 always has k_0 = 0.25 / 0.5 = 0.5.

Changed cross sections: Group 1 has k_1 = 0 or 0.1 / 0.5 = 0.2 at first, so its flux in the first
solution is zero or decays. Then it has k_1 = 0.45 / 0.5 = 0.9. A second solve that continued from
the first solution would converge to 0.5, because no other group restores the flux of group 1. The
same happens when the groups are coupled by a scattering cross section of 1e-12, which changes k by
less than 1e-20.

Continued flux: With reset_phi0=False, the second solve continues from a flux that is zero in group
1. It finds k = 0.5, which is an eigenvalue but not the largest one. Power iteration must warn that
k may not be the largest eigenvalue, with or without CMFD. The warning does not change the status of
the solve, which met its tolerances.

Moved fission: Only group 0 fissions at first, and only group 1 afterwards.

Changed boundaries: The slab first has vacuum boundaries, then reflecting ones and then vacuum
again. Reflecting boundaries add lagged angular fluxes to the unknowns of the nonlinear solver, so
the size of its system changes. The reflected slab has k = 0.9, and the two vacuum solves have the
same k.

Repeated solve: Two coupled groups. A second Execute() repeats the first one, so it needs the same
number of iterations. With reset_phi0=False it needs only a few.

Restart: The first Execute() resumes the converged solution of the coupled groups and needs only a
few iterations. Later ones start from a flat flux, also after a change of the cross sections.
"""

from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (
    CMFDAcceleration,
    DiscreteOrdinatesProblem,
    NonLinearKEigenSolver,
    PowerIterationKEigenSolver,
)
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
grid = OrthogonalMeshGenerator(node_sets=[[0.5 * i for i in range(9)]]).Execute()
grid.SetUniformBlockID(0)
quad = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)


def material(name, production, transfer=((0, 0, .5), (1, 1, .5))):
    """Write and read a material. Production is by group, transfer entries are (from, to, value)."""
    if comm.rank == 0:
        with open(f"{name}.xs", "w") as f:
            f.write("NUM_GROUPS 2\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n0 1.0\n1 1.0\nSIGMA_T_END\n")
            f.write("SIGMA_F_BEGIN\n")
            f.writelines(f"{g} {value / 2.5}\n" for g, value in enumerate(production))
            f.write("SIGMA_F_END\nPRODUCTION_MATRIX_BEGIN\n")
            f.writelines(f"GPRIME_G_VAL {g} {g} {value}\n"
                         for g, value in enumerate(production) if value)
            f.write("PRODUCTION_MATRIX_END\nTRANSFER_MOMENTS_BEGIN\n")
            f.writelines(f"M_GFROM_GTO_VAL 0 {gp} {g} {value}\n" for gp, g, value in transfer)
            f.write("TRANSFER_MOMENTS_END\n")
    comm.barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(f"{name}.xs")
    return xs


def boundaries(reflecting):
    return [dict(name=name, type="reflecting") for name in ("zmin", "zmax")] if reflecting else []


def make_problem(xs, reflecting=True, **restart):
    return DiscreteOrdinatesProblem(
        mesh=grid, num_groups=2,
        groupsets=[dict(groups_from_to=(0, 1), angular_quadrature=quad,
                        inner_linear_method="petsc_gmres", l_abs_tol=1.e-12, l_max_its=200)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        boundary_conditions=boundaries(reflecting),
        options=dict(verbose_inner_iterations=False, verbose_outer_iterations=False, **restart))


def execute(solver):
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("A k-eigenvalue solve did not converge")
    return solver.GetEigenvalue()


def make_solver(problem, method, **options):
    if method == "nonlinear":
        solver = NonLinearKEigenSolver(problem=problem, nl_abs_tol=1.e-11, **options)
    else:
        if method == "cmfd":
            options["acceleration"] = CMFDAcceleration(problem=problem, coarse_mesh="identity")
        solver = PowerIterationKEigenSolver(problem=problem, k_tol=1.e-10, max_iters=500, **options)
    solver.Initialize()
    return solver


def solve_twice(first_xs, first_method, second_xs, second_method=None):
    """Return the second eigenvalue. Without a second method, the first solver runs again."""
    problem = make_problem(first_xs)
    solver = make_solver(problem, first_method)
    solver.Execute()
    problem.SetXSMap(xs_map=[dict(block_ids=[0], xs=second_xs)])
    if second_method:
        solver = make_solver(problem, second_method)
    return execute(solver)


def self_scattering(coupling=0.):
    pairs = [(0, 0, .5), (1, 1, .5)]
    return pairs + ([(0, 1, coupling), (1, 0, coupling)] if coupling else [])


group_0 = material("start_group_0", (.25, 0.))
subdominant = material("start_subdominant", (.25, .1))
dominant = material("start_dominant", (.25, .45))
group_1 = material("start_group_1", (0., .45))
weak_group_0 = material("start_weak_group_0", (.25, 0.), self_scattering(1.e-12))
weak_dominant = material("start_weak_dominant", (.25, .45), self_scattering(1.e-12))
coupled = material("start_coupled", (.25, .1), self_scattering(.02))

sequences = [("cmfd",), ("power",), ("cmfd", "power"), ("power", "cmfd")]
errors = [abs(solve_twice(first, methods[0], second, *methods[1:]) - .9)
          for first, second in ((group_0, dominant), (subdominant, dominant),
                                (weak_group_0, weak_dominant))
          for methods in sequences]
Log(f"CHANGED_XS_K_ERROR {max(errors)}")

stays = True
for method in ("power", "cmfd"):
    problem = make_problem(group_0)
    execute(make_solver(problem, "power"))
    problem.SetXSMap(xs_map=[dict(block_ids=[0], xs=dominant)])
    solver = make_solver(problem, method, reset_phi0=False, name=f"continued_{method}")
    solver.Execute()
    stays = stays and abs(solver.GetEigenvalue() - .5) < 1.e-6 and solver.IsConverged()
Log(f"CONTINUED_FLUX_STAYS_AT_SMALLER_K {int(stays)}")

errors = [abs(solve_twice(group_0, methods[0], group_1, *methods[1:]) - .9)
          for methods in sequences + [("nonlinear",), ("cmfd", "nonlinear")]]
Log(f"MOVED_FISSION_K_ERROR {max(errors)}")

errors = []
for method in ("nonlinear", "power", "cmfd"):
    problem = make_problem(dominant, reflecting=False)
    solver = make_solver(problem, method)
    k_values = [execute(solver)]
    for reflecting in (True, False):
        problem.SetBoundaryOptions(boundary_conditions=boundaries(reflecting),
                                   clear_boundary_conditions=True)
        k_values.append(execute(solver))
    errors += [abs(k_values[1] - .9), abs(k_values[2] - k_values[0])]
Log(f"CHANGED_BOUNDARIES_K_ERROR {max(errors)}")

repeats = True
continues = True
for method in ("power", "cmfd"):
    solver = make_solver(make_problem(coupled), method)
    execute(solver)
    iterations = solver.GetNumPowerIterations()
    execute(solver)
    # Allow for round-off in the convergence tests.
    repeats = repeats and abs(solver.GetNumPowerIterations() - iterations) <= 2
    solver = make_solver(make_problem(coupled), method, reset_phi0=False)
    k_first = execute(solver)
    first_iterations = solver.GetNumPowerIterations()
    k_change = abs(execute(solver) - k_first)
    continues = (continues and abs(first_iterations - iterations) <= 2 and k_change < 1.e-9
                 and 2 * solver.GetNumPowerIterations() < iterations)
Log(f"REPEATED_SOLVE_REPEATS {int(repeats)}")
Log(f"RESET_PHI0_FALSE_CONTINUES {int(continues)}")

writer = make_problem(coupled, restart_writes_enabled=True, write_restart_path="starting_flux")
solver = make_solver(writer, "power")
k_coupled = execute(solver)
iterations = solver.GetNumPowerIterations()
problem = make_problem(coupled, read_restart_path="starting_flux")
solver = make_solver(problem, "power")
errors = [abs(execute(solver) - k_coupled)]
resumes = 2 * solver.GetNumPowerIterations() < iterations
errors.append(abs(execute(solver) - k_coupled))
starts_flat = abs(solver.GetNumPowerIterations() - iterations) <= 2
problem.SetXSMap(xs_map=[dict(block_ids=[0], xs=group_0)])
errors.append(abs(execute(solver) - .5))
problem.SetXSMap(xs_map=[dict(block_ids=[0], xs=dominant)])
errors.append(abs(execute(solver) - .9))
Log(f"RESTART_K_ERROR {max(errors)}")
Log(f"RESTART_ONLY_FIRST_SOLVE {int(resumes and starts_flat)}")

# A resolved but very small group can escape the existing unresolved-flux check. The first
# solution has phi_1 / phi_0 = 1e-6 / 0.5 = 2e-6. With the transfer removed, the exact
# reflecting-slab eigenvalues are 0.25 / 0.5 and 5.0125e-5 / 1e-4. A continued PI can meet
# its tolerances near the smaller one. Require advice even on convergence. The 1e-8 margin
# for the nearest mode exceeds the k tolerance but is small compared with the 0.00125 gap.
seed = material("seed", (.25, 0.), [(0, 0, .5), (1, 1, .5), (0, 1, 1.e-6)])
target = material("target", (.25, 5.0125e-5), [(0, 0, .5), (1, 1, .9999)])
problem = make_problem(seed, deterministic_sweeps=True)
execute(make_solver(problem, "power"))
problem.SetXSMap(xs_map=[dict(block_ids=[0], xs=target)])
k = execute(make_solver(problem, "power", name="ResolvedGroup", reset_phi0=False))
Log(f"RESOLVED_GROUP_MODE_ERROR {min(abs(k - .5), abs(k - .50125))}")
