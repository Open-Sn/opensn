#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Point detectors with an uncollided (last-collided) and collided split of the adjoint flux, on the
two-dimensional test cases of Turcksin, Ragusa, and Bangerth, "Goal-oriented h-adaptivity for the
multigroup SPN equations," Nucl. Sci. Eng. 165 (2010) 305-319 (their Fig. 1).

Problem: a 20 cm square with vacuum boundaries and sigma_t = 1 everywhere. A unit source fills
[0, 2] x [9, 11] (sigma_s = 0.99), an absorber fills [7, 9] x [9, 18] (sigma_s = 0.1), and the bulk
has sigma_s = 0.9. The quantity of interest is the scalar flux at a point, R = phi(r_i), with
r_1 = (19.1, 19.1), behind the absorber, or r_2 = (7.1, 10.1), just inside it (option ``point`` =
1 or 2). The adjoint source is a unit point source at r_i.

The adjoint flux is split as psi_adj = psi_adj_u + psi_adj_c. The uncollided part solves the
adjoint problem without scattering, L0^T psi_adj_u = delta(r - r_i): it is the importance of a
particle that reaches the detector without another collision, the last-collided part. The collided
part is driven by the scattering source of the uncollided part, L^T psi_adj_c = S^T psi_adj_u,
through source moments. The forward flux is split in the same way. Every part is a discrete
ordinates solution here, so the relations below are identities of the discrete operators and hold
to the solver tolerance. The response at r_1 is six decades below the adjoint flux at the detector,
so the residual tolerance is 1e-18 and GMRES restarts every 20 iterations, which recomputes the
residual; the identities then hold to 1e-11 or better relative to the response:

  PT_DUALITY_REL_DIFF: R = phi(r_i) from the forward solution (the PWLD value at the point)
    against R_adj = int_A q phi_adj dV.
  PT_SPLIT_ADJ_ERR: max nodal error of psi_adj_u + psi_adj_c against psi_adj (angular fluxes and
    scalar fluxes), relative to the maximum of psi_adj.
  PT_UNCOLLIDED_DUALITY_REL_DIFF: R_u = phi_u(r_i) from the forward uncollided solution against
    int_A q phi_adj_u dV.
  PT_LAST_COLLISION_REL_DIFF: the collided response written with the last collision,
    R - R_u = <psi, S^T psi_adj_u> = sum over materials of sigma_s int phi phi_adj_u dV.
  PT_FIRST_COLLISION_REL_DIFF: the same response written with the first collision,
    R - R_u = <psi_adj, S psi_u> = sum over materials of sigma_s int phi_u phi_adj dV.
  The two integrals are evaluated by CrossSectionSensitivityPostprocessor (isotropic scattering,
  moment 0) with the consistent mass matrix. PT_COLLISION_FORMS_SIGNIFICANT is 1 if R - R_u is at
  least 10% of R, so the two checks are not vacuous.

Not checked, for information: PT_RESPONSE, PT_UNCOLLIDED_FRACTION = R_u / R, and
PT_UNCOLLIDED_SN_OVER_ANALYTIC. Since sigma_t is uniform, the exact uncollided adjoint flux of the
point detector (a line detector in two dimensions) is Ki_1(sigma_t rho) / (2 pi rho), with rho the
distance to the detector and Ki_1 the Bickley function, and R_u,exact is its integral over the
source. The ratio of the discrete-ordinates R_u to it measures the angular error of the uncollided
flux of a point detector (the ray effect in azimuth, and the polar quadrature of the attenuation
along oblique paths): it is not an identity. With 64 directions (2 polar x 32 azimuthal angles)
it is 1.17 at r_1 and 1.12 at r_2. An uncollided flux that is ray traced or analytic does not
have that error; the uncollided generator of OpenSn provides one on three-dimensional meshes only.
"""

import math
import os
import sys

import numpy as np
from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.fieldfunc import FieldFunctionInterpolationPoint, FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.math import Vector3
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.post import CrossSectionSensitivityPostprocessor
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import PointSource, VolumetricSource
from pyopensn.xs import MultiGroupXS

POINT = int(globals().get("point", 1))
PREFIX = f"adjoint_point_detector_split_{POINT}_"
POINTS = {1: (19.1, 19.1), 2: (7.1, 10.1)}
LENGTH = 20.0
SOURCE_BOX = (0.0, 2.0, 9.0, 11.0)
ABSORBER_BOX = (7.0, 9.0, 9.0, 18.0)
SIGMA_T = 1.0
# sigma_s by block: 0 bulk, 1 source, 2 absorber
SIGMA_S = {0: 0.9, 1: 0.99, 2: 0.1}


def global_max(value):
    return comm.allreduce(float(value), op=MPI.MAX)


def bickley_ki1(x):
    """Ki_1(x) = int_0^{pi/2} exp(-x / cos(theta)) d theta, by Gauss-Legendre quadrature."""
    nodes, weights = np.polynomial.legendre.leggauss(64)
    theta = 0.25 * math.pi * (nodes + 1.0)
    return 0.25 * math.pi * (weights * np.exp(-np.asarray(x)[..., None] / np.cos(theta))).sum(-1)


def analytic_uncollided_response(point):
    """Integral over the source of Ki_1(sigma_t rho) / (2 pi rho) for a unit source density."""
    nodes, weights = np.polynomial.legendre.leggauss(32)
    xmin, xmax, ymin, ymax = SOURCE_BOX
    x = 0.5 * (xmax - xmin) * (nodes + 1.0) + xmin
    y = 0.5 * (ymax - ymin) * (nodes + 1.0) + ymin
    rho = np.hypot(x[:, None] - point[0], y[None, :] - point[1])
    kernel = bickley_ki1(SIGMA_T * rho) / (2.0 * math.pi * rho)
    area_factor = 0.25 * (xmax - xmin) * (ymax - ymin)
    return area_factor * (weights[:, None] * weights[None, :] * kernel).sum()


if __name__ == "__main__":
    point = POINTS[POINT]
    h = 0.5
    nodes = [i * h for i in range(round(LENGTH / h) + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    source_volume = RPPLogicalVolume(
        xmin=SOURCE_BOX[0], xmax=SOURCE_BOX[1], ymin=SOURCE_BOX[2], ymax=SOURCE_BOX[3], infz=True
    )
    absorber_volume = RPPLogicalVolume(
        xmin=ABSORBER_BOX[0], xmax=ABSORBER_BOX[1], ymin=ABSORBER_BOX[2], ymax=ABSORBER_BOX[3],
        infz=True,
    )
    grid.SetBlockIDFromLogicalVolume(source_volume, 1, True)
    grid.SetBlockIDFromLogicalVolume(absorber_volume, 2, True)

    def make_xs_map(scattering):
        xs_map = []
        for block, sigma_s in SIGMA_S.items():
            xs = MultiGroupXS()
            xs.CreateSimpleOneGroup(SIGMA_T, sigma_s / SIGMA_T if scattering else 0.0)
            xs_map.append({"block_ids": [block], "xs": xs})
        return xs_map

    xs_maps = {True: make_xs_map(True), False: make_xs_map(False)}
    quadrature = GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=32, scattering_order=0)
    num_directions = quadrature.GetNumAngles()

    def solve(adjoint, scattering=True, source_moments=None):
        """Forward: volumetric source. Adjoint: point detector. With source_moments, no external
        source: the scattering source of the flux moments in that file."""
        options = {
            "adjoint": adjoint,
            "save_angular_flux": True,
            "use_source_moments": source_moments is not None,
            "verbose_inner_iterations": False,
        }
        sources = {}
        if source_moments is None and adjoint:
            sources["point_sources"] = [
                PointSource(location=[point[0], point[1], 0.0], strength=[1.0])
            ]
        elif source_moments is None:
            sources["volumetric_sources"] = [
                VolumetricSource(logical_volume=source_volume, group_strength=[1.0])
            ]
        problem = DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[
                {
                    "groups_from_to": (0, 0),
                    "angular_quadrature": quadrature,
                    "inner_linear_method": "petsc_gmres",
                    "l_abs_tol": 1.0e-18,
                    "l_max_its": 500,
                    "gmres_restart_interval": 20,
                }
            ],
            xs_map=xs_maps[scattering],
            options=options,
            **sources,
        )
        if source_moments is not None:
            problem.ReadFluxMomentsAndMakeSourceMoments(source_moments, False)
        solver = SteadyStateSourceSolver(problem=problem)
        solver.Initialize()
        solver.Execute()
        return problem

    def point_value(problem):
        ffi = FieldFunctionInterpolationPoint()
        ffi.SetPointOfInterest(Vector3(point[0], point[1], 0.0))
        ffi.AddFieldFunction(problem.GetScalarFluxFieldFunction()[0])
        ffi.Execute()
        return ffi.GetPointValue()

    def source_integral(problem):
        ffi = FieldFunctionInterpolationVolume()
        ffi.SetOperationType("sum")
        ffi.SetLogicalVolume(source_volume)
        ffi.AddFieldFunction(problem.GetScalarFluxFieldFunction()[0])
        ffi.Execute()
        return ffi.GetValue()

    def collision_integral(adjoint_problem, forward_moments):
        """sum over materials of sigma_s int phi_forward phi_adjoint dV."""
        total = 0.0
        for block, sigma_s in SIGMA_S.items():
            postprocessor = CrossSectionSensitivityPostprocessor(
                problem=adjoint_problem,
                sensitivity_type="scatter",
                block_ids=[block],
                moment=0,
                from_group=0,
                to_group=0,
                forward_flux_moments=forward_moments,
            )
            postprocessor.Execute()
            total += sigma_s * float(postprocessor.GetValue()[0][0])
        return total

    forward = solve(False)
    forward.WriteFluxMoments(PREFIX + "F_phi_")
    forward_u = solve(False, scattering=False)
    forward_u.WriteFluxMoments(PREFIX + "Fu_phi_")
    adjoint = solve(True)
    adjoint_u = solve(True, scattering=False)
    adjoint_u.WriteFluxMoments(PREFIX + "Au_phi_")
    adjoint_c = solve(True, source_moments=PREFIX + "Au_phi_")

    response = point_value(forward)
    response_adjoint = source_integral(adjoint)
    response_u = point_value(forward_u)
    response_u_adjoint = source_integral(adjoint_u)
    collided = response - response_u
    last_collision = collision_integral(adjoint_u, PREFIX + "F_phi_")
    first_collision = collision_integral(adjoint, PREFIX + "Fu_phi_")

    def nodal(problem):
        psi = np.array(problem.GetPsi()[0])
        return psi, np.array(problem.GetPhiNewLocal())

    split_error = 0.0
    for total, part_u, part_c in zip(nodal(adjoint), nodal(adjoint_u), nodal(adjoint_c)):
        error = global_max(np.abs(total - part_u - part_c).max())
        split_error = max(split_error, error / global_max(np.abs(total).max()))

    analytic_u = analytic_uncollided_response(point)

    if rank == 0:
        print(f"PT_RESPONSE={response:.10e}")
        print(f"PT_DUALITY_REL_DIFF={abs(response_adjoint / response - 1.0):.6e}")
        print(f"PT_SPLIT_ADJ_ERR={split_error:.6e}")
        print(f"PT_UNCOLLIDED_DUALITY_REL_DIFF={abs(response_u_adjoint / response_u - 1.0):.6e}")
        print(f"PT_LAST_COLLISION_REL_DIFF={abs(last_collision / collided - 1.0):.6e}")
        print(f"PT_FIRST_COLLISION_REL_DIFF={abs(first_collision / collided - 1.0):.6e}")
        print(f"PT_COLLISION_FORMS_SIGNIFICANT={int(collided >= 0.1 * response)}")
        print(f"PT_UNCOLLIDED_FRACTION={response_u / response:.6e}")
        print(f"PT_UNCOLLIDED_SN_OVER_ANALYTIC={response_u_adjoint / analytic_u:.6e}")

    comm.Barrier()
    if rank == 0:
        for name in os.listdir("."):
            if name.startswith(PREFIX) and name.endswith(".h5"):
                os.remove(name)
