#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Continue Newton after replacing water with MOX, using unchanged C5G7 cross sections.

The vacuum slab has 20 cm UO2, a water gap and 28 cm MOX. A separate sparse LD-S4 assembly
eliminates the angular unknowns with the streaming, total and scattering matrix and diagonalizes
the resulting nodal fission operator. Its first two modes are (0.8795895542, 0.4405864164)
at 4 cm and (0.6735886618, 0.4848184338) at 100 cm. The 1e-7 margin allows the default Newton
residual tolerances and is much smaller than either spectral gap. Both fuels emit the same
spectrum. The short gap is a converged fundamental solution. At the long
gap Newton accepts the second mode. Both Newton solves receive the same guidance.
Plain power iterations from a flat flux receive none.
"""

from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (
    DiscreteOrdinatesProblem,
    NonLinearKEigenSolver,
    PowerIterationKEigenSolver,
)
from pyopensn.xs import MultiGroupXS


def load(name):
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(f"../../../../assets/xs/c5g7/XS_{name}.xs")
    return xs


fuel, water, mox = map(load, ("UO2", "water", "8_7pMOX"))
quad = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)


def materials(right):
    return [dict(block_ids=[i], xs=xs) for i, xs in enumerate((fuel, water, right))]


def solve(gap):
    mesh = OrthogonalMeshGenerator(node_sets=[[float(i) for i in range(49 + gap)]]).Execute()
    mesh.SetBlockIDFromFunction(lambda p, old: 0 if p.z < 20 else (1 if p.z < 20 + gap else 2))
    problem = DiscreteOrdinatesProblem(
        mesh=mesh, num_groups=7, xs_map=materials(water),
        groupsets=[dict(groups_from_to=(0, 6), angular_quadrature=quad,
                        inner_linear_method="petsc_gmres", l_abs_tol=1.e-11, l_max_its=500)],
        options=dict(verbose_inner_iterations=False, verbose_outer_iterations=False,
                     use_precursors=False))
    pi = PowerIterationKEigenSolver(problem=problem, k_tol=1.e-9, max_iters=750)
    pi.Initialize()
    pi.Execute()
    if not pi.IsConverged():
        raise RuntimeError("Initial PI did not converge")
    problem.SetXSMap(xs_map=materials(mox))
    solver = NonLinearKEigenSolver(name=f"Gap{gap}", problem=problem, reset_phi0=False)
    solver.Initialize()
    solver.Execute()
    Log(f"GAP_{gap}_K {solver.GetEigenvalue():.12g}")
    Log(f"GAP_{gap}_CONVERGED {int(solver.IsConverged())}")


solve(4)
solve(100)


# With only a k tolerance, a sustained increase in a weakly populated region can disappear
# from a domain integral. Equal 5.5 cm fuel slabs straddle 9 cm of absorber. For the two
# discrete modes below, form T as the quadrature-weighted sum of the four upwind LD solution
# matrices applied to the mass matrix. Diagonalize (I - T S)^(-1) T F on the 80 nodal values.
# The 5e-6 absolute margin covers a 1e-5 relative stopping error near either eigenvalue.
def one_group(name, scatter, production):
    if MPI.COMM_WORLD.rank == 0:
        with open(name + ".xs", "w") as stream:
            stream.write("NUM_GROUPS 1\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n0 1\nSIGMA_T_END\n")
            stream.write(f"TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 {scatter}\n"
                         "TRANSFER_MOMENTS_END\n")
            if production:
                stream.write(f"SIGMA_F_BEGIN\n0 {production / 2.5}\nSIGMA_F_END\n")
                stream.write(f"PRODUCTION_MATRIX_BEGIN\nGPRIME_G_VAL 0 0 {production}\n"
                             "PRODUCTION_MATRIX_END\n")
    MPI.COMM_WORLD.barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(name + ".xs")
    return xs


left = one_group("left", .77, .13)
gap = one_group("gap", .17, 0.)
right = one_group("right", .77, .145)
mesh = OrthogonalMeshGenerator(node_sets=[[.5 * i for i in range(41)]]).Execute()
mesh.SetBlockIDFromFunction(lambda p, old: 0 if p.z < 5.5 else (1 if p.z < 14.5 else 2))


def mapping(last):
    return [dict(block_ids=[i], xs=xs) for i, xs in enumerate((left, gap, last))]


problem = DiscreteOrdinatesProblem(
    mesh=mesh, num_groups=1, xs_map=mapping(gap),
    groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quad,
                    inner_linear_method="petsc_gmres", l_abs_tol=1.e-11, l_max_its=200)],
    options=dict(verbose_inner_iterations=False, verbose_outer_iterations=False,
                 use_precursors=False, deterministic_sweeps=True))
pi = PowerIterationKEigenSolver(problem=problem, k_tol=1.e-9, max_iters=600)
pi.Initialize()
pi.Execute()
if not pi.IsConverged():
    raise RuntimeError("One-group starting solve failed")
problem.SetXSMap(xs_map=mapping(right))
pi = PowerIterationKEigenSolver(problem=problem, name="GrowingFuel", reset_phi0=False,
                                max_iters=140, flux_tol=0., fission_source_tol=0., k_tol=1.e-5)
pi.Initialize()
pi.Execute()
k = pi.GetEigenvalue()
Log(f"GROWING_FUEL_MODE_ERROR {min(abs(k - .4379859781272768), abs(k - .4885228218070179))}")
Log(f"GROWING_FUEL_CONVERGED {int(pi.IsConverged())}")


# An unaccelerated power iteration from a flat flux is the comparison recommended
# for the solves above. It can still stop at a smaller eigenvalue if its iterations do not
# converge the scattering source. In a reflecting slab, group 0 sustains k = 0.5 / (1 - 0.5) = 1.
# Groups 1 and 2 fission with the yield 1.5 r and scatter into each other with the probability
# 1 - r. The pair loses r per collision and sustains k = 1.5 r / r = 1.5. Groups 3 and 4 only
# scatter into each other. With one pass through five separate groupsets, the flux of the
# fissile pair grows slowly while the fast decay of groups 3 and 4 sets the estimated rate.
# The solve meets its default tolerances at k = 1. Solving all groups together in GMRES
# converges the scattering source within each power iteration and recovers k = 1.5.
r = 1.e-7
production = (.5, 1.5 * r, 1.5 * r, 0., 0.)
if MPI.COMM_WORLD.rank == 0:
    with open("lagged.xs", "w") as stream:
        stream.write("NUM_GROUPS 5\nNUM_MOMENTS 1\nSIGMA_T_BEGIN\n")
        stream.writelines(f"{g} 1\n" for g in range(5))
        stream.write("SIGMA_T_END\nSIGMA_F_BEGIN\n")
        stream.writelines(f"{g} {value / 2.5!r}\n" for g, value in enumerate(production))
        stream.write("SIGMA_F_END\nPRODUCTION_MATRIX_BEGIN\n")
        stream.writelines(f"GPRIME_G_VAL {g} {g} {value!r}\n"
                          for g, value in enumerate(production) if value)
        stream.write("PRODUCTION_MATRIX_END\nTRANSFER_MOMENTS_BEGIN\n")
        stream.writelines(f"M_GFROM_GTO_VAL 0 {gfrom} {gto} {value!r}\n" for gfrom, gto, value in
                          ((0, 0, .5), (1, 2, 1. - r), (2, 1, 1. - r), (3, 4, .6), (4, 3, .6)))
        stream.write("TRANSFER_MOMENTS_END\n")
MPI.COMM_WORLD.barrier()
lagged = MultiGroupXS()
lagged.LoadFromOpenSn("lagged.xs")
mesh = OrthogonalMeshGenerator(node_sets=[[.5 * i for i in range(9)]]).Execute()
mesh.SetUniformBlockID(0)


def solve_scattering(name, group_ranges, **options):
    problem = DiscreteOrdinatesProblem(
        mesh=mesh, num_groups=5, xs_map=[dict(block_ids=[0], xs=lagged)],
        groupsets=[dict(groups_from_to=groups, angular_quadrature=quad,
                        inner_linear_method="petsc_gmres", l_abs_tol=1.e-12, l_max_its=200)
                   for groups in group_ranges],
        boundary_conditions=[dict(name=side, type="reflecting") for side in ("zmin", "zmax")],
        options=dict(verbose_inner_iterations=False, verbose_outer_iterations=False,
                     use_precursors=False))
    solver = PowerIterationKEigenSolver(problem=problem, name=name, **options)
    solver.Initialize()
    solver.Execute()
    return solver


pi = solve_scattering("LaggedScattering", [(g, g) for g in range(5)])
Log(f"LAGGED_SCATTERING_K_ERROR {abs(pi.GetEigenvalue() - 1.):.3e}")
Log(f"LAGGED_SCATTERING_CONVERGED {int(pi.IsConverged())}")

# The pair's removal fraction r amplifies round-off by 1/r. Use a relative k tolerance
# above that noise floor and allow twice 1.5 * k_tol in the absolute error check.
pi = solve_scattering("CoupledScattering", [(0, 4)], k_tol=1.e-7)
Log(f"COUPLED_SCATTERING_K_ERROR {abs(pi.GetEigenvalue() - 1.5):.3e}")
Log(f"COUPLED_SCATTERING_CONVERGED {int(pi.IsConverged())}")
