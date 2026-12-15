#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
1D 1G k-eigenvalue smoke test using power iteration with CMFD acceleration.

Test: Final k-eigenvalue: 0.9945456

Both power iteration and CMFD are checked against an eigenvalue computed independently in this
script, without OpenSn, from the same linear discontinuous S32 discretization.
"""

# The independent discrete eigenvalue agrees with the 0.9945456 gold within 5e-6.

import os
import sys

import numpy as np
from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.xs import MultiGroupXS
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.solver import DiscreteOrdinatesProblem, PowerIterationKEigenSolver
from pyopensn.solver import CMFDAcceleration


def reference_k(sigma_t, sigma_s, nu_sigma_f, width, n_angles):
    """Return k of a 1D one-group slab with vacuum boundaries, solved without OpenSn.

    Each cell has linear discontinuous elements with the exact mass matrix, weak streaming and
    upwind traces. The Gauss-Legendre directions use the normalized measure dmu/2, and scattering
    is isotropic. With K the scalar-flux response to an isotropic source,
    phi = K (S phi + F phi / k) gives k as the largest eigenvalue of (I - K S)^-1 K F.
    """
    mu, weights = np.polynomial.legendre.leggauss(n_angles)
    weights = weights / 2.0
    n_cells = len(sigma_t)
    size = 2 * n_cells
    mass = width * np.array([[2.0, 1.0], [1.0, 2.0]]) / 6.0
    response = np.zeros((size, size))
    for direction, weight in zip(mu, weights):
        incoming = 0 if direction > 0 else 1
        loss = np.zeros((size, size))
        for c in range(n_cells):
            block = direction * np.array([[-0.5, 0.5], [-0.5, 0.5]]) + sigma_t[c] * mass
            block[incoming, incoming] += abs(direction)
            loss[2 * c:2 * c + 2, 2 * c:2 * c + 2] = block
            upwind = c - 1 if direction > 0 else c + 1
            if 0 <= upwind < n_cells:
                loss[2 * c + incoming, 2 * upwind + 1 - incoming] = -abs(direction)
        response += weight * np.linalg.solve(loss, np.kron(np.eye(n_cells), mass))
    scattering = np.diag(np.repeat(sigma_s, 2))
    fission = np.diag(np.repeat(nu_sigma_f, 2))
    operator = np.linalg.solve(np.eye(size) - response @ scattering, response @ fission)
    return float(np.max(np.linalg.eigvals(operator).real))


def get_option(name, default):
    if name in globals():
        value = globals()[name]
        if isinstance(default, bool):
            if isinstance(value, str):
                return value.lower() in ("1", "true", "yes", "on")
            return bool(value)
        if isinstance(default, int) and not isinstance(default, bool):
            return int(value)
        if isinstance(default, float):
            return float(value)
        return value
    return default


if __name__ == "__main__":

    # Load cross-section data for a 1-group fissile material
    num_groups = 1
    xs_simple_fissile = MultiGroupXS()
    xs_simple_fissile.LoadFromOpenSn("../../../../assets/xs/simple_fissile.xs")
    xs_scaled_fissile = MultiGroupXS()
    xs_scaled_fissile.LoadFromOpenSn("../../../../assets/xs/simple_fissile.xs")
    xs_scaled_fissile.Scale(1.5)
    heterogeneous = get_option("heterogeneous", False)

    # Angle information
    n_angles = 32
    scat_order = 0
    pi_solver_max_iters = get_option("pi_solver_max_iters", 10000)
    cmfd_solver_max_iters = get_option("cmfd_solver_max_iters", 500)
    k_tolerance = 1.0e-10
    k_agreement_tolerance = 1.0e-7

    def make_problem():
        L = 100.0
        n_cells = 50
        dx = L / n_cells
        nodes = [i * dx for i in range(n_cells + 1)]
        meshgen = OrthogonalMeshGenerator(node_sets=[nodes])
        grid = meshgen.Execute()
        grid.SetUniformBlockID(0)
        if heterogeneous:
            grid.SetBlockIDFromLogicalVolume(
                RPPLogicalVolume(zmin=50.0, zmax=100.0, infx=True, infy=True),
                1,
                True,
            )

        xs_map = [{"block_ids": [0], "xs": xs_simple_fissile}]
        if heterogeneous:
            xs_map.append({"block_ids": [1], "xs": xs_scaled_fissile})

        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=num_groups,
            groupsets=[
                {
                    "groups_from_to": (0, num_groups - 1),
                    "angular_quadrature": GLProductQuadrature1DSlab(
                        n_polar=n_angles,
                        scattering_order=scat_order
                    ),
                    "inner_linear_method": "petsc_richardson",
                    "l_max_its": 50,
                    "l_abs_tol": 1.0e-10,
                }
            ],
            xs_map=xs_map,
            options={
                "use_precursors": False,
                "verbose_inner_iterations": False,
                "verbose_outer_iterations": False,
            },
            sweep_type=get_option("sweep_type", "AAH"),
        )

    def run_power_iteration():
        phys = make_problem()
        solver = PowerIterationKEigenSolver(
            problem=phys,
            max_iters=pi_solver_max_iters,
            k_tol=k_tolerance,
        )
        solver.Initialize()
        solver.Execute()
        return solver.GetEigenvalue(), solver.GetNumPowerIterations(), solver.GetNumSweeps()

    def run_cmfd():
        phys = make_problem()
        coarse_mesh_type = get_option("cmfd_coarse_mesh", "local_aggregation")
        # In the heterogeneous case, the coarse cell [40, 56] deliberately straddles the material
        # interface at z=50, and on four ranks also a rank boundary. This exercises spatial
        # homogenization rather than merely grouping material-pure fine cells. Every edge is a
        # mesh node, so no fine-cell centroid lies on two logical volumes, whose bounds are closed.
        if heterogeneous:
            overlay_edges = [0.0, 10.0, 20.0, 30.0, 40.0, 56.0, 60.0, 70.0, 80.0, 90.0, 100.0]
        else:
            overlay_edges = [10.0 * i for i in range(11)]
        if coarse_mesh_type == "logical_volumes":
            coarse_mesh = {
                "type": "logical_volumes",
                "volumes": [
                    RPPLogicalVolume(
                        zmin=overlay_edges[i],
                        zmax=overlay_edges[i + 1],
                        infx=True,
                        infy=True,
                    )
                    for i in range(len(overlay_edges) - 1)
                ],
            }
        elif coarse_mesh_type == "cartesian":
            coarse_mesh = {"type": "cartesian", "z_edges": overlay_edges}
        elif coarse_mesh_type == "reactor_lattice":
            coarse_mesh = {"type": "reactor_lattice", "origin": [-1.0, -1.0], "pitch": [2.0, 2.0],
                           "shape": [1, 1], "axial_edges": overlay_edges}
        elif coarse_mesh_type == "identity":
            coarse_mesh = "identity"
        else:
            coarse_mesh = {"type": coarse_mesh_type,
                           "size": get_option("cmfd_aggregation_size", 2)}
        cmfd_kwargs = dict(
            problem=phys,
            coarse_mesh=coarse_mesh,
            verbose=get_option("cmfd_verbose", False),
            petsc_options="-CMFDAccelerationksp_type gmres -CMFDAccelerationpc_type jacobi",
        )
        cmfd = CMFDAcceleration(**cmfd_kwargs)
        solver = PowerIterationKEigenSolver(
            problem=phys,
            acceleration=cmfd,
            max_iters=cmfd_solver_max_iters,
            k_tol=k_tolerance,
        )
        solver.Initialize()
        solver.Execute()
        cmfd_status["converged"] = solver.IsConverged()
        cmfd_status["skipped"] = cmfd.GetNumSkippedCorrections()
        cmfd_status["coarse_cells"] = cmfd.GetNumCoarseCells()
        return solver.GetEigenvalue(), solver.GetNumPowerIterations(), solver.GetNumSweeps()

    cmfd_status = {}
    pi_k, pi_iterations, pi_sweeps = run_power_iteration()
    cmfd_k, cmfd_iterations, cmfd_sweeps = run_cmfd()
    k_difference = abs(cmfd_k - pi_k)
    cmfd_speedup = pi_sweeps / cmfd_sweeps

    if rank == 0:
        print(f"Python PI k-eigenvalue: {pi_k}")
        print(f"Python PI iterations: {pi_iterations}")
        print(f"Python PI sweeps: {pi_sweeps}")
        print(f"Python CMFD k-eigenvalue: {cmfd_k}")
        print(f"Python CMFD iterations: {cmfd_iterations}")
        print(f"Python CMFD sweeps: {cmfd_sweeps}")
        print(f"Python CMFD-PI k-difference: {k_difference}")
        print(f"Python CMFD sweep speedup: {cmfd_speedup}")
        print(f"Python CMFD converged: {int(cmfd_status['converged'])}")
        print(f"Python CMFD skipped corrections: {cmfd_status['skipped']}")
        print(f"Python CMFD coarse cells: {cmfd_status['coarse_cells']}")

    # The data of simple_fissile.xs: sigma_t = 1, sigma_s = 0.3 and sigma_f = 0.35. The problem
    # omits delayed neutrons (use_precursors=False), so nu is the prompt nu, 1.99. The right half
    # of the heterogeneous slab scales every cross section by 1.5. The material interface at
    # z = 50 is a mesh node, so every transport cell has one material.
    centers = (np.arange(50) + 0.5) * 2.0
    scale = np.where(centers > 50.0, 1.5, 1.0) if heterogeneous else np.ones_like(centers)
    independent_k = reference_k(1.0 * scale, 0.3 * scale, 1.99 * 0.35 * scale, 2.0, n_angles)
    if rank == 0:
        print(f"Python reference k-eigenvalue: {independent_k}")

    if not get_option("cmfd_limiter_stress", False):
        # The reference is 0.9945456343 for the uniform slab and 0.9947074828 for the
        # heterogeneous one. Both solves must reproduce it within the iteration error, which is
        # about 1e-10 with k_tol=1e-10. The tolerance leaves a margin of 100 and is far below the
        # 1.6e-4 between the two slabs.
        expected_k = independent_k
        reference_tolerance = 1.0e-8
        if abs(pi_k - expected_k) > reference_tolerance:
            raise RuntimeError(f"Expected PI k={expected_k}, got {pi_k}")
        if abs(cmfd_k - expected_k) > reference_tolerance:
            raise RuntimeError(f"Expected CMFD k={expected_k}, got {cmfd_k}")
        if k_difference > k_agreement_tolerance:
            raise RuntimeError(f"Expected PI and CMFD k to agree, difference is {k_difference}")
        if not heterogeneous and cmfd_sweeps >= 0.25 * pi_sweeps:
            raise RuntimeError(
                f"Expected CMFD to reduce sweeps by at least 4x; "
                f"PI sweeps={pi_sweeps}, CMFD sweeps={cmfd_sweeps}"
            )
