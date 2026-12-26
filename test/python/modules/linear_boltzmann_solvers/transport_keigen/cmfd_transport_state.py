#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""One-cell P0 vacuum slabs with an independent linear DG reference.

With equal end-node scalar flux the response R maps a constant isotropic
source to either nodal value. In the chain, fission feeds group 0 and the
downscatter rates give phi[g] = phi[g-1] at equilibrium. Group 5 is unreachable from fission.
Limiting the coarse solver to zero iterations forces skipped corrections. From a flat start
a disturbance in group 0 needs five sweeps to reach the only fissile group, group 4. Until then
k and the fission source do not change, so with flux_tol=0, which disables the flux
test, and the fission-source test off, the solve stops at the flat start with
k = 1 and reports convergence. The default flux test must find the eigenvalue.

In the doublet the two groups have identical losses. Their sum determines k
while their ratio tends to chi[1]/chi[0], invisible to the collapsed solve. Only
the flux test sees the ratio, so the solves set flux_tol as tight as the source
tolerance.
With only group 0 active, fission and scattering into group 1 are lost. A
problem whose omitted group scatters or produces particles into group 0 is
rejected, so the subset material has neither.
"""
from pathlib import Path

import numpy as np

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import CMFDAcceleration, DiscreteOrdinatesProblem
from pyopensn.solver import PowerIterationKEigenSolver
from pyopensn.xs import MultiGroupXS

GPU = globals().get("use_gpus", False)
SWEEP = globals().get("sweep_type", "AAH")


def response(total):
    """Common nodal scalar flux for a unit isotropic source, linear DG with upwind traces."""
    mu, w = np.polynomial.legendre.leggauss(8)
    mass = np.array([[2., 1.], [1., 2.]]) / 6.
    phi = np.zeros(2)
    for m, weight in zip(mu, w):
        streaming = m * np.array([[-.5, .5], [-.5, .5]])
        incoming = int(m < 0)
        streaming[incoming, incoming] += abs(m)
        phi += .5 * weight * np.linalg.solve(total * mass + streaming, mass @ np.ones(2))
    assert abs(phi[0] - phi[1]) < 1e-13
    return phi[0]


totals = [9., 7., 5., 3., 1., 1.]
R = np.array([response(s) for s in totals])
# (1/R[0] - 0.1) phi_0 = 0.5 phi_4 / k, and phi_4 = phi_0.
reference = .5 / (1 / R[0] - .1)


def material(name, data, transfers):
    lines = [f"NUM_GROUPS {len(data['SIGMA_T'])}", "NUM_MOMENTS 1"]
    for label, arr in data.items():
        lines.append(label + "_BEGIN")
        lines.extend(f"{g} {value}" for g, value in enumerate(arr))
        lines.append(label + "_END")
    lines.append("TRANSFER_MOMENTS_BEGIN")
    lines.extend(f"M_GFROM_GTO_VAL 0 {g} {h} {v:.17g}" for g, h, v in transfers)
    lines.append("TRANSFER_MOMENTS_END")
    path = Path(name + ".xs")
    path.write_text("\n".join(lines) + "\n")
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(str(path))
    return xs


def solve(xs, groups, coarse_groups, cells=1, iterations=200, source_tol=1.e-11, flux_tol=1.e-11,
          petsc_options=""):
    grid = OrthogonalMeshGenerator(node_sets=[list(np.arange(cells + 1, dtype=float))]).Execute()
    grid.SetUniformBlockID(0)
    quad = GLProductQuadrature1DSlab(n_polar=8, scattering_order=0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=groups, sweep_type=SWEEP, use_gpus=GPU,
        groupsets=[dict(groups_from_to=(0, groups - 1), angular_quadrature=quad,
                        inner_linear_method="classic_richardson", l_max_its=1)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        options=dict(save_angular_flux=True, verbose_inner_iterations=False,
                     verbose_outer_iterations=False))
    cmfd = CMFDAcceleration(problem=problem, coarse_mesh="identity", coarse_groups=coarse_groups,
                            petsc_options=petsc_options)
    solver = PowerIterationKEigenSolver(problem=problem, acceleration=cmfd, max_iters=iterations,
                                        k_tol=1.e-12, fission_source_tol=source_tol,
                                        flux_tol=flux_tol)
    solver.Initialize()
    solver.Execute()
    if iterations > 1 and not solver.IsConverged():
        raise RuntimeError("CMFD did not converge")
    return solver.GetEigenvalue(), cmfd, problem, quad


chain = material("chain", dict(SIGMA_T=totals, SIGMA_F=[0, 0, 0, 0, .25, 0],
                               NU=[0, 0, 0, 0, 2, 0], CHI=[1, 0, 0, 0, 0, 0]),
                 [(g, g, .1) for g in range(5)]
                 + [(g, g + 1, 1 / R[g + 1] - .1) for g in range(4)])
# All four transfers are needed to reach the fissile group. The sixth group is unforced.
k, accel, _, _ = solve(chain, 6, 6, source_tol=0.)
Log(f"CMFD_CHAIN_ACTIVE_K_ERROR {abs(k - reference)}")
Log(f"CMFD_CHAIN_APPLIED {int(accel.GetNumAppliedCorrections() > 0)}")

# Exercise the fallback convergence tests separately with a failed coarse solve.
fail = "-ksp_type gmres -ksp_max_it 0 -pc_type jacobi"
k, accel, _, _ = solve(chain, 6, 6, source_tol=0., petsc_options=fail)
Log(f"CMFD_CHAIN_K_ERROR {abs(k - reference)}")
Log(f"CMFD_CHAIN_SKIPPED {int(accel.GetNumSkippedCorrections() > 0)}")
k, _, _, _ = solve(chain, 6, 6, source_tol=0., flux_tol=0., petsc_options=fail)
stopped_at_start = abs(k - 1.) < 1.e-12 and abs(k - reference) > .5
Log(f"CMFD_CHAIN_FLUX_TEST_OFF_STOPS_AT_START {int(stopped_at_start)}")

data = dict(SIGMA_T=[1., 1.], NU_SIGMA_F=[.2, .2], NU=[2., 2.], CHI=[1 / 101, 100 / 101])
doublet = material("doublet", data, [(0, 0, .8), (1, 1, .8)])
k, accel, problem, _ = solve(doublet, 2, 1)
phi = np.asarray(problem.GetPhiNewLocal()).reshape(-1, 2)
# A global shape error of 1e-11 can be amplified by 101 in the weak group.
Log(f"CMFD_DOUBLET_RATIO_ERROR {np.max(abs(phi[:, 1] / (100 * phi[:, 0]) - 1))}")
Log(f"CMFD_DOUBLET_K_ERROR {abs(k - .2 / (1 / response(1.) - .8))}")
Log(f"CMFD_DOUBLET_APPLIED {int(accel.GetNumAppliedCorrections() > 0)}")

# Stop after an applied correction. Check the zeroth moment and the vacuum
# partial current directly from the saved directions, to summation roundoff.
_, accel, problem, quad = solve(doublet, 2, 2, cells=10, iterations=1)
phi = np.asarray(problem.GetPhiNewLocal()).reshape(-1, 2)
psi = problem.GetPsi()[0].reshape(-1, len(quad.weights), 2)
integrated = np.einsum("ndg,d->ng", psi, quad.weights)
outgoing = np.array([max(0., om.z) for om in quad.omegas]) * quad.weights
leakage = np.asarray(problem.ComputeLeakage(["zmax"])["zmax"])
Log(f"CMFD_STATE_APPLIED {accel.GetNumAppliedCorrections()}")
Log(f"CMFD_MOMENT_ERROR {np.max(abs(integrated / phi - 1))}")
Log(f"CMFD_OUTFLOW_ERROR {np.max(abs((outgoing @ psi[-1]) / leakage - 1))}")

subset = material("subset", dict(data, NU_SIGMA_F=[.2, 0.]), [(0, 0, .8), (1, 1, .8), (0, 1, .05)])
k, accel, _, _ = solve(subset, 1, 1)
Log(f"CMFD_SUBSET_K_ERROR {abs(k - (.2 / 101) / (1 / response(1.) - .8))}")
scatter = np.asarray(accel.GetHomogenizedScatteringXS(0))
Log(f"CMFD_SUBSET_SCATTER_ERROR {np.max(abs(scatter - .8))}")
