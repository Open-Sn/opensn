#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SCDSA and SMM attached to a problem that was already solved without acceleration.

The diffusion operators of SCDSA and SMM read gradient integrals of the cells that the problem
computes when an operator first asks for them, and frees when no operator holds them. This test
builds and solves each problem without acceleration first, so the integrals are computed after the
problem is set up and solved, and then attaches each of SCDSA (pwld, pwlc) and SMM (pwld, pwlc) to
the same problem with a new power-iteration solver, which restarts from a flat flux. The mesh is
graded, so integrals of the wrong cells change the diffusion operators.

A. Infinite medium: a one-group material (sigma_t = 1, sigma_s = 0.9, nu sigma_f = 0.12) with
   reflecting boundaries has k = nu sigma_f / (sigma_t - sigma_s) = 1.2 exactly. Every solve,
   unaccelerated and accelerated, must give it.
B. Quarter core: the same material with reflecting xmin/ymin and vacuum xmax/ymax.
   - SCDSA converges to the transport eigenvalue, so its k must equal the unaccelerated k of the
     same problem.
   - SMM returns the eigenvalue of its low-order problem, which differs from the transport
     eigenvalue by the error of the low-order discretization (about 5e-4 here). Each late SMM k
     must equal the k of SMM attached to a newly built problem. The SMM k values are also checked
     against gold values. These are baselines, from the code before the gradient integrals were
     computed on demand (commit 4208cb6bb, which gives the same k). They detect an incorrect
     diffusion operator, which SCDSA's k cannot: with the face-gradient integrals set to zero, the
     SMM k changes by 2e-2 (pwld) and 3e-4 (pwlc).
   - Each late solve must take as many power iterations as the same accelerator on a new problem,
     within max(2, 2%), and far fewer than the unaccelerated solve.

All solves use k_tol = 1e-10, so a k agrees with its reference to ~1e-9.

Checks:
  LATE_INF_MAX_REL_DK: max |k / 1.2 - 1| over the solves of A.
  LATE_CORE_SCDSA_MAX_REL_DK: max |k_late / k_unaccelerated - 1| over the SCDSA solves of B.
  LATE_CORE_MAX_REL_DK_NEW: max |k_late / k_new_problem - 1| over the accelerators of B.
  LATE_CORE_SMM_PWLD_K, LATE_CORE_SMM_PWLC_K: k of the late SMM solves of B.
  LATE_CORE_MAX_ITS_DIFF_OK: 1 if every late solve's power iterations are within max(2, 2%) of
    those of the same accelerator on a new problem.
  LATE_CORE_MAX_ITS_RATIO: max over the accelerators of B of the power iterations of the late solve
    divided by those of the unaccelerated solve.
"""

import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (
    DiscreteOrdinatesProblem,
    PowerIterationKEigenSolver,
    SCDSAAcceleration,
    SMMAcceleration,
)
from pyopensn.xs import MultiGroupXS

SIGMA_T, SIGMA_S, SIGMA_F, NU = 1.0, 0.9, 0.05, 2.4
K_INF = NU * SIGMA_F / (SIGMA_T - SIGMA_S)
XS_FILE = "keigen_late_activation.xs"

ACCELERATORS = {
    "scdsa_pwld": lambda problem: SCDSAAcceleration(problem=problem, sdm="pwld"),
    "scdsa_pwlc": lambda problem: SCDSAAcceleration(problem=problem, sdm="pwlc"),
    "smm_pwld": lambda problem: SMMAcceleration(problem=problem, sdm="pwld"),
    "smm_pwlc": lambda problem: SMMAcceleration(problem=problem, sdm="pwlc"),
}


def load_xs():
    if rank == 0:
        with open(XS_FILE, "w") as f:
            f.write("NUM_GROUPS 1\nNUM_MOMENTS 1\n\n"
                    f"SIGMA_T_BEGIN\n0 {SIGMA_T}\nSIGMA_T_END\n\n"
                    f"SIGMA_F_BEGIN\n0 {SIGMA_F}\nSIGMA_F_END\n\n"
                    f"NU_PROMPT_BEGIN\n0 {NU}\nNU_PROMPT_END\n\n"
                    "CHI_PROMPT_BEGIN\n0 1.0\nCHI_PROMPT_END\n\n"
                    f"TRANSFER_MOMENTS_BEGIN\nM_GFROM_GTO_VAL 0 0 0 {SIGMA_S}\n"
                    "TRANSFER_MOMENTS_END\n")
    MPI.COMM_WORLD.Barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(XS_FILE)
    return xs


def make_problem(grid, xs, infinite):
    faces = ["xmin", "xmax", "ymin", "ymax"] if infinite else ["xmin", "ymin"]
    return DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLCProductQuadrature2DXY(
                    n_polar=2, n_azimuthal=4, scattering_order=0
                ),
                "inner_linear_method": "petsc_richardson",
                "l_max_its": 2,
                "l_abs_tol": 1.0e-10,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[{"name": f, "type": "reflecting"} for f in faces],
        options={"save_angular_flux": True, "verbose_inner_iterations": False,
                 "verbose_outer_iterations": False},
    )


def solve(problem, acceleration=None):
    kwargs = {"problem": problem, "k_tol": 1.0e-10, "max_iters": 5000}
    if acceleration is not None:
        kwargs["acceleration"] = acceleration
    solver = PowerIterationKEigenSolver(**kwargs)
    solver.Initialize()
    solver.Execute()
    return solver.GetEigenvalue(), solver.GetNumPowerIterations()


if __name__ == "__main__":
    nodes = [10.0 * (i / 8) ** 1.3 for i in range(9)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    xs = load_xs()

    # A. Infinite medium
    problem = make_problem(grid, xs, infinite=True)
    k, _ = solve(problem)
    inf_dk = abs(k / K_INF - 1.0)
    for make_acceleration in ACCELERATORS.values():
        k, _ = solve(problem, make_acceleration(problem))
        inf_dk = max(inf_dk, abs(k / K_INF - 1.0))

    # B. Quarter core
    problem = make_problem(grid, xs, infinite=False)
    k_ref, its_ref = solve(problem)
    scdsa_dk = 0.0
    new_dk = 0.0
    smm_k = {}
    its_ok = True
    its_ratio = 0.0
    for name, make_acceleration in ACCELERATORS.items():
        k_late, its_late = solve(problem, make_acceleration(problem))
        new_problem = make_problem(grid, xs, infinite=False)
        k_new, its_new = solve(new_problem, make_acceleration(new_problem))
        if name.startswith("scdsa"):
            scdsa_dk = max(scdsa_dk, abs(k_late / k_ref - 1.0))
        else:
            smm_k[name] = k_late
        new_dk = max(new_dk, abs(k_late / k_new - 1.0))
        its_ok = its_ok and abs(its_late - its_new) <= max(2, 0.02 * its_new)
        its_ratio = max(its_ratio, its_late / its_ref)
        if rank == 0:
            print(f"{name}: k = {k_late:.10f}, new problem k = {k_new:.10f}, power iterations "
                  f"late = {its_late}, new problem = {its_new}, unaccelerated = {its_ref}")

    MPI.COMM_WORLD.Barrier()
    if rank == 0:
        os.remove(XS_FILE)
        print(f"LATE_INF_MAX_REL_DK {inf_dk:.6e}")
        print(f"LATE_CORE_SCDSA_MAX_REL_DK {scdsa_dk:.6e}")
        print(f"LATE_CORE_MAX_REL_DK_NEW {new_dk:.6e}")
        print(f"LATE_CORE_SMM_PWLD_K {smm_k['smm_pwld']:.12f}")
        print(f"LATE_CORE_SMM_PWLC_K {smm_k['smm_pwlc']:.12f}")
        print(f"LATE_CORE_MAX_ITS_DIFF_OK {int(its_ok)}")
        print(f"LATE_CORE_MAX_ITS_RATIO {its_ratio:.6f}")
