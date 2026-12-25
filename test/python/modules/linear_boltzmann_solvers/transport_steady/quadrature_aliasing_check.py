#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""A problem rejects a quadrature that aliases a large part of its scattering source.

The quadrature GLC(2, 4) has the polar cosines +-1/sqrt(3) and the azimuthal angles
pi/4 + k pi/2. The harmonics (2, 0) and (2, 2), proportional to P_2(mu) and cos(2 phi), vanish at
all of its directions, so those moments of a source are lost: the largest |D^T M - I| of degree 2
is 1. GLC(4, 8) is exact for polynomials through degree 7, which include all products of two
harmonics of degree 3 or less, so it does not alias.

One group with sigma_t = 1 and P2 scattering, sigma_s,l = 0.6, 0.4, 0.3, can misplace
1 * 0.3 / 1 = 0.3 scattered particles per collision with GLC(2, 4), which is above the limit of
0.1. With sigma_s,2 = 0.05 it is 0.05, below the limit.

Two groups without isotropic scattering show which transfers count. Group g' builds its source with
the quadrature of its own groupset, and the adjoint source uses the transposed transfers. The only
P2 transfer is 0.3 from group 1 to group 0:
  adjoint    sigma_t = 1, 10 and GLC(2, 4). The forward ratio is 0.3 / 10 = 0.03 and is accepted.
             The adjoint ratio is 0.3 / 1 = 0.3 and is rejected.
  groupsets  sigma_t = 1, 1 and one groupset per group. The ratio is 0.3 if group 0 uses GLC(2, 4),
             and 0 if only group 1 does.
  extra      a problem with group 0 only, sigma_t = 1, 1, and the transfer from group 0 to group 1
             instead. The transfer leaves the problem, so the ratio is 0.
  zero total the adjoint case with sigma_t = 0, 10. Group 0 has no collisions, so the adjoint ratio
             is infinite and is rejected.

Reference for the solutions: a cube with reflecting faces and a uniform isotropic source Q = 2 is an
infinite medium, phi = Q / (sigma_t - sigma_s,0) = 5. The flux is isotropic, and GLC(2, 4)
integrates the harmonics of degree 1 and 2 to zero, so the solution holds for every case that
runs.

Checks:
  ALIASING_REJECTED       the P2 case with GLC(2, 4) raises ValueError
  ALIASING_RATIO          the ratio in its message, 0.3
  ALIASING_XS_REJECTED    SetXSMap to the P2 data is rejected for a problem built with weak data
  ALIASING_ACCEPTED       number of accepted cases: weak P2 scattering, isotropic scattering, the
                          option allow_quadrature_aliasing, a finer quadrature, and Galerkin
                          operators
  ALIASING_MAX_REL_ERROR  largest relative error of phi over the accepted cases
  ALIASING_FORWARD_RATIO, ALIASING_ADJOINT_RATIO, ALIASING_SET_ADJOINT_RATIO
                          the adjoint case in forward mode, in adjoint mode, and in forward mode
                          followed by SetAdjoint(True)
  ALIASING_COARSE_TARGET_RATIO, ALIASING_COARSE_SOURCE_RATIO
                          the groupsets case with GLC(2, 4) for group 0 and for group 1
  ALIASING_EXTRA_GROUP_RATIO
                          the extra case
  ALIASING_ZERO_TOTAL_REJECTED
                          the zero total case has an infinite ratio
                          These ratios are read from the error, and are 0 without an error.
"""

import os
import re
import sys

from mpi4py import MPI

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

rank = MPI.COMM_WORLD.rank
SOURCE = 2.0
SIGMA_T = 1.0
STRONG = [0.6, 0.4, 0.3]
WEAK = [0.6, 0.4, 0.05]


def load_xs(moments):
    path = f"quadrature_aliasing_check_r{rank}.xs"
    with open(path, "w") as f:
        f.write(f"NUM_GROUPS 1\nNUM_MOMENTS {len(moments)}\n"
                f"SIGMA_T_BEGIN\n0 {SIGMA_T}\nSIGMA_T_END\nTRANSFER_MOMENTS_BEGIN\n")
        for ell, value in enumerate(moments):
            f.write(f"M_GFROM_GTO_VAL {ell} 0 0 {value}\n")
        f.write("TRANSFER_MOMENTS_END\n")
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(path)
    os.remove(path)
    return xs


def make_problem(grid, moments, n_polar=2, method="standard", **options):
    quadrature = GLCProductQuadrature3DXYZ(n_polar=n_polar, n_azimuthal=2 * n_polar,
                                           scattering_order=2, operator_method=method)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0], "angular_quadrature": quadrature,
                    "inner_linear_method": "petsc_gmres", "l_abs_tol": 1.0e-10,
                    "l_max_its": 200}],
        xs_map=[{"block_ids": [0], "xs": load_xs(moments)}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[SOURCE])],
        boundary_conditions=[{"name": name, "type": "reflecting"}
                             for name in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")],
        options={"verbose_inner_iterations": False, **options},
    )


def rejected_ratio(function):
    """Misplaced source per collision in the aliasing error of function, or 0 without an error."""
    try:
        function()
    except ValueError as error:
        match = re.search(r"up to ([0-9.eE+-]+|inf) per collision", str(error))
        return float(match.group(1)) if match else -1.0
    return 0.0


def make_transfer_problem(grid, sigma_t, transfer, n_polar, adjoint=False):
    """Problem with one P2 transfer (from, to), and a groupset with GLC(n, 2 n) for each group."""
    path = f"quadrature_aliasing_transfer_r{rank}.xs"
    with open(path, "w") as f:
        f.write(f"NUM_GROUPS {len(sigma_t)}\nNUM_MOMENTS 3\nSIGMA_T_BEGIN\n")
        for g, value in enumerate(sigma_t):
            f.write(f"{g} {value}\n")
        f.write("SIGMA_T_END\nTRANSFER_MOMENTS_BEGIN\n"
                f"M_GFROM_GTO_VAL 2 {transfer[0]} {transfer[1]} 0.3\nTRANSFER_MOMENTS_END\n")
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(path)
    os.remove(path)
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=len(n_polar),
        groupsets=[{"groups_from_to": [g, g],
                    "angular_quadrature": GLCProductQuadrature3DXYZ(
                        n_polar=n, n_azimuthal=2 * n, scattering_order=2)}
                   for g, n in enumerate(n_polar)],
        xs_map=[{"block_ids": [0], "xs": xs}],
        options={"adjoint": adjoint},
    )


def flux_error(problem):
    """Largest relative error of phi over the domain."""
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    exact = SOURCE / (SIGMA_T - STRONG[0])
    error = 0.0
    for operation in ("min", "max"):
        value = FieldFunctionInterpolationVolume()
        value.SetOperationType(operation)
        value.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, infz=True))
        value.AddFieldFunction(problem.GetScalarFluxFieldFunction()[0])
        value.Execute()
        error = max(error, abs(value.GetValue() - exact) / exact)
    return error


if __name__ == "__main__":
    grid = OrthogonalMeshGenerator(node_sets=[[0.0, 1.0, 2.0]] * 3).Execute()
    grid.SetUniformBlockID(0)

    ratio = rejected_ratio(lambda: make_problem(grid, STRONG))
    rejected = int(ratio > 0.0)

    cases = [
        dict(moments=WEAK),
        dict(moments=STRONG[:1]),
        dict(moments=STRONG, allow_quadrature_aliasing=True),
        dict(moments=STRONG, n_polar=4),
        dict(moments=STRONG, method="galerkin_one"),
    ]
    errors = [flux_error(make_problem(grid, **case)) for case in cases]

    problem = make_problem(grid, WEAK)
    xs_rejected = 0
    try:
        problem.SetXSMap(xs_map=[{"block_ids": [0], "xs": load_xs(STRONG)}])
    except ValueError as error:
        xs_rejected = int("allow_quadrature_aliasing" in str(error))

    down, up = (0, 1), (1, 0)
    ratios = {
        "FORWARD": rejected_ratio(lambda: make_transfer_problem(grid, [1.0, 10.0], up, [2, 2])),
        "ADJOINT": rejected_ratio(
            lambda: make_transfer_problem(grid, [1.0, 10.0], up, [2, 2], adjoint=True)),
        "SET_ADJOINT": rejected_ratio(
            lambda: make_transfer_problem(grid, [1.0, 10.0], up, [2, 2]).SetAdjoint(True)),
        "COARSE_TARGET": rejected_ratio(
            lambda: make_transfer_problem(grid, [1.0, 1.0], up, [2, 4])),
        "COARSE_SOURCE": rejected_ratio(
            lambda: make_transfer_problem(grid, [1.0, 1.0], up, [4, 2])),
        "EXTRA_GROUP": rejected_ratio(
            lambda: make_transfer_problem(grid, [1.0, 1.0], down, [2])),
    }

    zero_total = rejected_ratio(
        lambda: make_transfer_problem(grid, [0.0, 10.0], up, [2, 2], adjoint=True))

    if rank == 0:
        print(f"ALIASING_ZERO_TOTAL_REJECTED={int(zero_total == float('inf'))}")
        for name, value in ratios.items():
            print(f"ALIASING_{name}_RATIO={value:.6f}")
        print(f"ALIASING_REJECTED={rejected}")
        print(f"ALIASING_RATIO={ratio:.6f}")
        print(f"ALIASING_XS_REJECTED={xs_rejected}")
        print(f"ALIASING_ACCEPTED={len(errors)}")
        print(f"ALIASING_MAX_REL_ERROR={max(errors):.6e}")
