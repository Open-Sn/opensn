#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""SLEPc k-eigenvalue solver on heterogeneous slabs against independent DG-S4 eigenpairs.

The references come from test/assets/xs/cmfd_dg_slab_reference.py, which assembles the
linear DG-S4 system of each slab without OpenSn. OpenSn's PWLD discretization of the same
slab is that system, so every eigenpair that the solver finds must be the reference
eigenpair. Each method runs on a new problem, from a flat flux:
  krylovschur, arnoldi, subspace, power: the EPS types, without a warm start;
  warm_start: Krylov-Schur with ncv=3, after a CMFD-accelerated power iteration;
  adjoint: Krylov-Schur in adjoint mode, whose eigenvalue is the same k.

scenario="signed": four fuel cells next to two strong absorber cells, reflection at z=0 and
vacuum at z=3. The exact cell-average flux of the last cell is negative in both groups, so
the solver must not make the eigenvector positive cell by cell.
scenario="reflected": alternating materials in eight cells, reflection at both ends. The
reflected angular flux of each end depends on the other, so every transport solve iterates
the lagged reflected flux.
scenario="status": the signed slab with one Richardson iteration per groupset solve, which
IsConverged() must report as not converged, and warm-start options without acceleration,
which validation must reject.
scenario="higher_mode": a 20 cm slab of one fuel with vacuum at both ends. The power EPS starts
from the flux of a fixed source that is positive in one half and negative in the other, with a
relative imbalance of 1e-6 that makes its fission production positive. That flux is close to the
second mode and meets the loose EPS tolerance long before the fundamental mode has grown, so the
solver must recognize the higher mode and report the solve as failed, not converged. From a
flat start with the same tolerance it must converge.

In the comparisons with a reference, the groupset solves are converged to 1e-14 and the EPS to
a relative residual of 1e-12, so the k error is below 1e-9, the production-normalized cell
means below 1e-7, and the normalized leakage below 1e-8, each with a wide margin, as in the
CMFD slab test.
"""
import os
import sys

import numpy as np

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import (CMFDAcceleration, DiscreteOrdinatesProblem, SLEPcKEigenSolver,
                             SteadyStateSourceSolver)
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

ASSETS = "../../../../assets/xs/"
WIDTH = 0.5
SLABS = {
    "signed": dict(
        reference="cmfd_signed_slab_dg_reference.txt",
        xs_files=["cmfd_signed_fuel_2g.xs", "cmfd_signed_absorber_2g.xs"],
        cell_materials=[0, 0, 0, 0, 1, 1],
        right="vacuum"),
    "reflected": dict(
        reference="slepc_reflected_slab_dg_reference.txt",
        xs_files=["cmfd_material_a_2g.xs", "cmfd_material_b_2g.xs"],
        cell_materials=[0, 1, 0, 1, 0, 1, 0, 1],
        right="reflecting"),
    "higher_mode": dict(
        xs_files=["cmfd_material_a_2g.xs"],
        cell_materials=[0] * 40,
        left="vacuum",
        right="vacuum",
        l_abs_tol=1e-10),
}


def make_problem(slab, adjoint=False, l_max_its=5000):
    materials = slab["cell_materials"]
    grid = OrthogonalMeshGenerator(
        node_sets=[[WIDTH * i for i in range(len(materials) + 1)]]).Execute()
    grid.SetBlockIDFromFunction(lambda point, old: materials[int(point.z / WIDTH)])
    xs_map = []
    for block, xs_file in enumerate(slab["xs_files"]):
        xs = MultiGroupXS()
        xs.LoadFromOpenSn(ASSETS + xs_file)
        xs_map.append(dict(block_ids=[block], xs=xs))
    return DiscreteOrdinatesProblem(
        mesh=grid, num_groups=2,
        groupsets=[dict(
            groups_from_to=(0, 1),
            angular_quadrature=GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
            inner_linear_method="classic_richardson", l_max_its=l_max_its,
            l_abs_tol=slab.get("l_abs_tol", 1e-14))],
        xs_map=xs_map,
        boundary_conditions=[dict(name="zmin", type=slab.get("left", "reflecting")),
                             dict(name="zmax", type=slab["right"])],
        options=dict(adjoint=adjoint, verbose_inner_iterations=False,
                     verbose_outer_iterations=False))


def cell_means(problem, num_cells, production):
    """Return the production-normalized cell-average scalar flux, indexed [cell, group]."""
    field_functions = problem.GetScalarFluxFieldFunction()
    means = np.zeros((num_cells, 2))
    for c in range(num_cells):
        volume = RPPLogicalVolume(infx=True, infy=True, zmin=c * WIDTH, zmax=(c + 1) * WIDTH)
        for g in range(2):
            interpolation = FieldFunctionInterpolationVolume()
            interpolation.SetOperationType("avg")
            interpolation.SetLogicalVolume(volume)
            interpolation.AddFieldFunction(field_functions[g])
            interpolation.Execute()
            means[c, g] = interpolation.GetValue() / production
    return means


def run(slab, method):
    adjoint = method == "adjoint"
    problem = make_problem(slab, adjoint=adjoint)
    settings = dict(eigen_tol=1e-12, max_iters=500)
    if method in ("krylovschur", "arnoldi", "subspace", "power"):
        settings["eps_type"] = method
        if method == "power":
            settings["max_iters"] = 5000
    elif method == "warm_start":
        settings["acceleration"] = CMFDAcceleration(problem=problem, coarse_mesh="identity")
        settings["ncv"] = 3
    solver = SLEPcKEigenSolver(problem=problem, **settings)
    solver.Initialize()
    solver.Execute()
    return problem, solver


def check_slab(name):
    slab = SLABS[name]
    num_cells = len(slab["cell_materials"])
    reference = np.loadtxt(ASSETS + slab["reference"])
    expected_k = reference[0]
    expected_leakage = reference[1:3]
    expected_means = reference[3:].reshape(num_cells, 2, 2).mean(axis=1)
    key = "SLEPC_SLAB_" + name.upper()

    k_error = mean_error = leakage_error = 0.0
    converged = negative_last_cell = 1
    for method in ("krylovschur", "arnoldi", "subspace", "power", "warm_start", "adjoint"):
        problem, solver = run(slab, method)
        converged &= int(solver.IsConverged())
        method_k_error = abs(solver.GetEigenvalue() - expected_k)
        # np.maximum keeps a NaN, so an invalid value fails the checks.
        k_error = np.maximum(k_error, method_k_error)
        line = f"{key} {method} k={solver.GetEigenvalue():.15f} k_error={method_k_error:.3e}"
        # The adjoint flux is not the forward eigenvector, so only its eigenvalue is compared.
        if method != "adjoint":
            production = problem.ComputeFissionProduction("new")
            means = cell_means(problem, num_cells, production)
            method_mean_error = float(np.max(np.abs(means - expected_means)))
            mean_error = np.maximum(mean_error, method_mean_error)
            line += f" mean_error={method_mean_error:.3e}"
            if slab["right"] == "vacuum":
                leakage = np.asarray(problem.ComputeLeakage(["zmax"])["zmax"]) / production
                leakage_error = np.maximum(leakage_error,
                                           np.max(np.abs(leakage - expected_leakage)))
                negative_last_cell &= int(bool((means[-1] < 0.0).all()))
        line += f" sweeps={solver.GetNumSweeps()}"
        if rank == 0:
            print(line)

    if rank == 0:
        print(f"{key}_CONVERGED {converged}")
        print(f"{key}_K_ERROR {k_error:.12e}")
        print(f"{key}_CELL_MEAN_ERROR {mean_error:.12e}")
        if slab["right"] == "vacuum":
            print(f"{key}_LEAKAGE_ERROR {leakage_error:.12e}")
            print(f"{key}_NEGATIVE_LAST_CELL {negative_last_cell}")


def check_status():
    # One Richardson iteration applies no convergence test, so the EPS solves an approximation
    # of the operator and the solver is not converged, whatever the EPS reports.
    problem = make_problem(SLABS["signed"], l_max_its=1)
    solver = SLEPcKEigenSolver(problem=problem, eigen_tol=1e-8, max_iters=50)
    solver.Initialize()
    solver.Execute()
    not_converged = int(not solver.IsConverged())

    try:
        solver = SLEPcKEigenSolver(problem=make_problem(SLABS["signed"]), warm_start_tol=1e-6)
        solver.Initialize()
        rejected = 0
    except Exception as error:
        rejected = int("apply only with acceleration" in str(error))

    if rank == 0:
        print(f"SLEPC_SLAB_STATUS_INNER_LIMIT_NOT_CONVERGED {not_converged}")
        print(f"SLEPC_SLAB_STATUS_WARM_START_OPTIONS_REJECTED {rejected}")


def write_odd_flux(slab, length, file_base):
    left = RPPLogicalVolume(infx=True, infy=True, zmin=0.0, zmax=0.5 * length)
    right = RPPLogicalVolume(infx=True, infy=True, zmin=0.5 * length, zmax=length)
    problem = make_problem(slab)
    problem.SetVolumetricSources(volumetric_sources=[
        VolumetricSource(logical_volume=left, group_strength=[1e-2 * (1.0 + 1e-6), 0.0]),
        VolumetricSource(logical_volume=right, group_strength=[-1e-2, 0.0])])
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    problem.WriteFluxMoments(file_base)


def check_higher_mode():
    slab = SLABS["higher_mode"]
    length = WIDTH * len(slab["cell_materials"])
    converged = {}
    for start in ("flat", "odd"):
        problem = make_problem(slab)
        if start == "odd":
            write_odd_flux(slab, length, "slepc_slab_odd_flux")
            problem.ReadFluxMoments("slepc_slab_odd_flux", False)
        solver = SLEPcKEigenSolver(problem=problem, eps_type="power", eigen_tol=1e-3,
                                   max_iters=500, reset_phi0=False)
        solver.Initialize()
        solver.Execute()
        converged[start] = int(solver.IsConverged())
        if rank == 0:
            print(f"SLEPC_SLAB_HIGHER_MODE {start} k={solver.GetEigenvalue():.9f} "
                  f"sweeps={solver.GetNumSweeps()}")
    if rank == 0:
        print(f"SLEPC_SLAB_HIGHER_MODE_FLAT_START_CONVERGED {converged['flat']}")
        print(f"SLEPC_SLAB_HIGHER_MODE_ODD_START_CONVERGED {converged['odd']}")


if __name__ == "__main__":
    scenario = globals().get("scenario", "signed")
    if scenario == "status":
        check_status()
    elif scenario == "higher_mode":
        check_higher_mode()
    else:
        check_slab(scenario)
