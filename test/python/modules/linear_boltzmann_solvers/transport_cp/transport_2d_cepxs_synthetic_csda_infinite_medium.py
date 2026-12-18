#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
2D synthetic CSDA infinite-medium regression.

This problem is designed to be predictable in serial and MPI:
- homogeneous 2D orthogonal mesh
- reflecting boundaries on all sides
- uniform volumetric source in group 0
- checked-in synthetic 3-group electron-only CEPXS CSDA library

With no leakage, the solution is spatially uniform. The reference is the exact
groupwise infinite-medium algebraic system for the same discrete CSDA model.

With `apply_wgdsa=True` (console argument), the groupset also applies the CSDA
WGDSA operator, which corrects the scalar flux and the lagged reflected angular
fluxes. The correction vanishes at convergence, so the solution must still equal
the same exact reference.

With `max_its` (console argument), the groupset iteration stops after that many
iterations. MAX_GROUP_AVG_REL_ERR is then the largest relative error of the
group averages against the exact reference. After three iterations with
`apply_wgdsa=True` it tests the CSDA WGDSA correction itself. On the reflecting
boundaries that lag their incoming flux, the correction includes the inward
partial current of the change of the lagged flux. Without that boundary source
the error after three iterations is about four times larger.

With use_gpus=True the sweeps run on the GPU. Set fused=True as well to
exercise the single-direction fused sweep. With three groups and two groups
per tile, the last group receives slowing-down inflow across a tile boundary.
The packed_test case uses P3 and GMRES to exercise higher moments and the
WGDSA preconditioner on lagged reflecting boundaries. The uniform isotropic
solution is independent of the order of the additional moments.
"""

import math
import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.xs import MultiGroupXS
from pyopensn.source import VolumetricSource
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.fieldfunc import FieldFunctionInterpolation, FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume


G = 3
E_BOUNDS = [3.0, 2.0, 1.0, 0.0]
SIGMA_T = [1.0, 1.2, 1.5]
SIGMA_EDEP = [0.5, 0.35, 0.2]
SIGMA_CDEP = [0.05, 0.03, 0.01]
STOPPING = [0.4, 0.3, 0.2]
Q = [1.0, 0.0, 0.0]

# Transfer matrix in OpenSn convention: arrival g, departing gp.
S0 = [
    [0.20, 0.00, 0.00],
    [0.10, 0.15, 0.00],
    [0.03, 0.12, 0.10],
]


def solve_dense(A, b):
    n = len(b)
    M = [row[:] + [rhs] for row, rhs in zip(A, b)]
    for k in range(n):
        pivot = max(range(k, n), key=lambda r: abs(M[r][k]))
        if abs(M[pivot][k]) < 1.0e-14:
            raise RuntimeError(f"Singular system at pivot {k}")
        if pivot != k:
            M[k], M[pivot] = M[pivot], M[k]
        inv = 1.0 / M[k][k]
        for j in range(k, n + 1):
            M[k][j] *= inv
        for i in range(k + 1, n):
            factor = M[i][k]
            if factor == 0.0:
                continue
            for j in range(k, n + 1):
                M[i][j] -= factor * M[k][j]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))
    return x


def compute_reference():
    delta_e = [E_BOUNDS[g] - E_BOUNDS[g + 1] for g in range(G)]
    A = [[0.0 for _ in range(2 * G)] for _ in range(2 * G)]
    b = [0.0 for _ in range(2 * G)]

    for g in range(G):
        A[g][g] += SIGMA_T[g] + STOPPING[g] / delta_e[g]
        A[g][G + g] += -STOPPING[g]
        for gp in range(G):
            if S0[g][gp] != 0.0:
                A[g][gp] -= S0[g][gp]
        if g > 0:
            A[g][g - 1] -= STOPPING[g - 1] / delta_e[g - 1]
            A[g][G + g - 1] += STOPPING[g - 1]
        b[g] = Q[g]

        A[G + g][g] += 3.0 * STOPPING[g] / (delta_e[g] * delta_e[g])
        A[G + g][G + g] += SIGMA_T[g] + 3.0 * STOPPING[g] / delta_e[g]
        if g > 0:
            coeff = (3.0 / delta_e[g]) * STOPPING[g - 1]
            A[G + g][g - 1] -= coeff / delta_e[g - 1]
            A[G + g][G + g - 1] += coeff

    sol = solve_dense(A, b)
    phi = sol[:G]
    phi_e = sol[G:]
    raw_edep = sum(SIGMA_EDEP[g] * phi[g] for g in range(G))
    raw_cdep = sum(SIGMA_CDEP[g] * phi[g] for g in range(G))
    csda_correction = 0.0
    for g in range(G):
        group_center = 0.5 * (E_BOUNDS[g] + E_BOUNDS[g + 1])
        next_group_center = 0.0 if g + 1 == G else 0.5 * (E_BOUNDS[g + 1] + E_BOUNDS[g + 2])
        terminal_current = STOPPING[g] * (phi[g] / delta_e[g] - phi_e[g])
        csda_correction += terminal_current * (group_center - next_group_center)
    collision_edep = sum(
        (0.5 * (E_BOUNDS[g] + E_BOUNDS[g + 1]) * SIGMA_T[g]
         - sum(0.5 * (E_BOUNDS[g_to] + E_BOUNDS[g_to + 1]) * S0[g_to][g]
               for g_to in range(G))) * phi[g]
        for g in range(G)
    )
    conservative_edep = collision_edep + csda_correction
    cepxs_edep = raw_edep + csda_correction
    g_last = G - 1
    csda_cdep = raw_cdep + STOPPING[g_last] * (phi[g_last] / delta_e[g_last] - phi_e[g_last])
    return phi, conservative_edep, cepxs_edep, raw_cdep, csda_cdep


def volume_value(ff, op_type, logical_volume):
    ffi = FieldFunctionInterpolationVolume()
    ffi.SetOperationType(op_type)
    ffi.SetLogicalVolume(logical_volume)
    ffi.AddFieldFunction(ff)
    ffi.Execute()
    return ffi.GetValue()


if __name__ == "__main__":
    packed_test = bool(globals().get("packed_test", False))
    apply_wgdsa = bool(globals().get("apply_wgdsa", False))
    max_its = int(globals().get("max_its", 2000))
    nx = 12
    ny = 12
    x_nodes = [i / nx for i in range(nx + 1)]
    y_nodes = [i / ny for i in range(ny + 1)]

    meshgen = OrthogonalMeshGenerator(node_sets=[x_nodes, y_nodes])
    grid = meshgen.Execute()
    grid.SetUniformBlockID(0)

    xs_path = os.path.abspath(
        os.path.join(
            os.path.dirname(__file__),
            "../../../../assets/xs/cepxs_synthetic_csda_3g.bxslib",
        )
    )

    xs = MultiGroupXS()
    xs.LoadFromCEPXS(xs_path, material_id=0, csda_format=True)

    src = VolumetricSource(block_ids=[0], group_strength=Q)
    pquad = GLCProductQuadrature2DXY(
        n_polar=8, n_azimuthal=16, scattering_order=3 if packed_test else 0)

    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=G,
        groupsets=[
            {
                "groups_from_to": (0, G - 1),
                "angular_quadrature": pquad,
                "inner_linear_method": "petsc_gmres" if packed_test else "classic_richardson",
                "l_abs_tol": 1.0e-12 if packed_test else 1.0e-10,
                "l_max_its": max_its,
                "apply_wgdsa": apply_wgdsa,
                "wgdsa_l_abs_tol": 1.0e-12,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[src],
        boundary_conditions=[
            {"name": "xmin", "type": "reflecting"},
            {"name": "xmax", "type": "reflecting"},
            {"name": "ymin", "type": "reflecting"},
            {"name": "ymax", "type": "reflecting"},
        ],
        **({"use_gpus": True} if globals().get("use_gpus", False) else {}),
        options={
            "csda_enabled": True,
            "fused_aao_sweep": bool(globals().get("fused", False)),
            "field_function_prefix": "synth2d_csda",
        },
    )

    solver = SteadyStateSourceSolver(problem=problem, compute_balance=True)
    solver.Initialize()
    solver.Execute()
    solver.ComputeBalanceTable()

    phi_ref, edep_ref, cepxs_edep_ref, cdep_ref, csda_cdep_ref = compute_reference()

    vol = RPPLogicalVolume(infx=True, infy=True, infz=True)
    ff_list = problem.GetScalarFluxFieldFunction(only_scalar_flux=False)

    max_rel_err = 0.0
    for g in range(G):
        ff = ff_list[g][0]
        phi_avg = volume_value(ff, "avg", vol)
        rel_err = abs(phi_avg / phi_ref[g] - 1.0)
        # A non-finite average must fail the check, and max() would skip a NaN.
        max_rel_err = max(max_rel_err, rel_err) if math.isfinite(rel_err) else math.inf
        if rank == 0:
            print(f"GROUP_{g}_AVG={phi_avg:.12e}")
            print(f"GROUP_{g}_REF={phi_ref[g]:.12e}")
    if rank == 0:
        print(f"MAX_GROUP_AVG_REL_ERR {max_rel_err:.6e}")

    ff_name = "energy_deposition"
    edep_ff = problem.CreateFieldFunction(ff_name, "energy_deposition")
    edep_avg = volume_value(edep_ff, "avg", vol)
    edep_min = volume_value(edep_ff, "min", vol)
    edep_max = volume_value(edep_ff, "max", vol)

    cdep_ff = problem.CreateFieldFunction("charge_deposition", "charge_deposition")
    cdep_avg = volume_value(cdep_ff, "avg", vol)

    csda_edep_ff = problem.CreateFieldFunction("csda_energy_deposition", "csda_energy_deposition")
    csda_edep_avg = volume_value(csda_edep_ff, "avg", vol)

    cepxs_edep_ff = problem.CreateFieldFunction(
        "cepxs_energy_deposition", "cepxs_energy_deposition")
    cepxs_edep_avg = volume_value(cepxs_edep_ff, "avg", vol)

    csda_cdep_ff = problem.CreateFieldFunction("csda_charge_deposition", "csda_charge_deposition")
    csda_cdep_avg = volume_value(csda_cdep_ff, "avg", vol)

    if rank == 0:
        print(f"EDEP_AVG={edep_avg:.12e}")
        print(f"EDEP_MIN={edep_min:.12e}")
        print(f"EDEP_MAX={edep_max:.12e}")
        print(f"EDEP_REF={edep_ref:.12e}")
        print(f"CDEP_AVG={cdep_avg:.12e}")
        print(f"CDEP_REF={cdep_ref:.12e}")
        print(f"CSDA_EDEP_AVG={csda_edep_avg:.12e}")
        print(f"CSDA_EDEP_REF={edep_ref:.12e}")
        print(f"CEPXS_EDEP_AVG={cepxs_edep_avg:.12e}")
        print(f"CEPXS_EDEP_REF={cepxs_edep_ref:.12e}")
        print(f"CSDA_CDEP_AVG={csda_cdep_avg:.12e}")
        print(f"CSDA_CDEP_REF={csda_cdep_ref:.12e}")
