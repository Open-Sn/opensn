#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Point detector in 3D with a ray-traced adjoint uncollided (last-collided) flux, on the
three-dimensional test case of Turcksin, Ragusa, and Bangerth, "Goal-oriented h-adaptivity for the
multigroup SPN equations," Nucl. Sci. Eng. 165 (2010) 305-319 (Sec. IV.B), with the scalar flux at
the point of interest as the response.

Problem: a 20 cm cube with vacuum boundaries, one group, sigma_t = 1 everywhere. A unit source
fills [0, 2] x [9, 11] x [9, 11] (sigma_s = 0.99), an absorber fills [7, 9] x [9, 18] x [7, 9]
(sigma_s = 0.1), and the bulk has sigma_s = 0.9. The response is R = phi(r_1) at
r_1 = (19.1, 19.1, 19.1), 22 mean free paths from the source. The adjoint source is a unit point
source at r_1 (a point detector).

The adjoint flux is split as psi_adj = psi_adj_u + psi_adj_c. The uncollided part is the
importance of a particle that reaches the detector without another collision (the last-collided
part). UncollidedProblem ray traces it in adjoint mode and writes it to a file, and the adjoint
discrete-ordinates problem that reads the file solves for the collided part, driven by the
scattering source of the uncollided part. Mesh: cubes of side ``h`` (option, default 1 cm).

Checks:
  PT3D_UNCOLLIDED_VS_ANALYTIC: sigma_t is uniform, so the exact uncollided adjoint flux is the point
    kernel exp(-rho) / (4 pi rho^2), with rho the distance to r_1, and the exact uncollided response
    R_u is its integral over the source, evaluated here by Gauss-Legendre quadrature. The
    ray-traced value is int_A q phi_adj_u dV, read from an adjoint problem with the uncollided file
    and no scattering, whose collided part is zero. Measured |ratio - 1|: 3.9e-5 with h = 1 and
    1.1e-5 with h = 0.5 (the projection of the kernel on the PWLD space); the check allows 5e-4.
    The detector lies 0.1 cm from three faces of its cell, so the generator uses
    exact_near_source_leakage; without it the error is 2.5%.
  PT3D_LAST_COLLISION_REL_DIFF: the collided response written with the last collision,
    R_c = int_A q phi_adj_c dV = <psi, S^T psi_adj_u> = sum over materials of
    sigma_s int phi phi_adj_u dV, with phi the forward discrete-ordinates flux and the integral
    evaluated by CrossSectionSensitivityPostprocessor. It is an identity of the discrete operators
    when the collided adjoint problem is driven by exactly the scattering source of the stored
    uncollided moments, so it holds to the solver tolerance.
  PT3D_SN_DUALITY_REL_DIFF: without an uncollided file, the forward point value phi(r_1) against
    int_A q phi_adj dV of the adjoint solution of a point source at r_1 (an identity).
  PT3D_SPLIT_VS_SN_REL_DIFF: |R_split / R_sn - 1|, with R_split = int_A q phi_adj dV from the
    ray-traced uncollided part plus the collided part and R_sn the discrete-ordinates response.
    This is not an identity: the two differ by the discretization of the flux near the detector,
    where the uncollided flux is singular, and they converge to the same value under mesh
    refinement. Measured: 0.126 with h = 1, 0.043 with h = 0.5, and 3.3e-4 with h = 0.25 (run
    once on 16 ranks, not registered), where both responses are 1.668e-7. The check allows 0.15
    with h = 1 and 0.06 with h = 0.5.

For information, not checked: PT3D_RESPONSE_SN, PT3D_RESPONSE_SPLIT, PT3D_UNCOLLIDED_FRACTION
= R_u / R, and PT3D_UNCOLLIDED_SN_OVER_ANALYTIC, the ratio to the exact R_u of the uncollided
response of a discrete-ordinates adjoint solve without scattering. That ratio is 0.92 with
h = 1 and negative with h = 0.5: the discrete-ordinates uncollided flux of a point detector has
ray effects, which the ray-traced uncollided flux does not have.

The ray tracing uses method="ray_trace" with ray_tracer="material_hull", which runs on any number
of ranks.
"""

import math
import os
import sys

import numpy as np
from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.fieldfunc import FieldFunctionInterpolationPoint, FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.math import Vector3
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.post import CrossSectionSensitivityPostprocessor
from pyopensn.solver import (
    DiscreteOrdinatesProblem,
    SteadyStateSourceSolver,
    UncollidedProblem,
    UncollidedSolver,
)
from pyopensn.source import PointSource, VolumetricSource
from pyopensn.xs import MultiGroupXS

H = float(globals().get("h", 1.0))
PREFIX = f"uncollided_adjoint_point_detector_3d_{round(1000 * H)}_"
LENGTH = 20.0
POINT = (19.1, 19.1, 19.1)
SOURCE_BOX = (0.0, 2.0, 9.0, 11.0, 9.0, 11.0)  # xmin, xmax, ymin, ymax, zmin, zmax
ABSORBER_BOX = (7.0, 9.0, 9.0, 18.0, 7.0, 9.0)
SIGMA_T = 1.0
# sigma_s by block: 0 bulk, 1 source, 2 absorber
SIGMA_S = {0: 0.9, 1: 0.99, 2: 0.1}


def box(limits):
    return RPPLogicalVolume(
        xmin=limits[0], xmax=limits[1], ymin=limits[2], ymax=limits[3], zmin=limits[4],
        zmax=limits[5],
    )


def analytic_uncollided_response():
    """Integral over the source of exp(-sigma_t rho) / (4 pi rho^2) for a unit source density."""
    nodes, weights = np.polynomial.legendre.leggauss(24)
    axes = [
        0.5 * (SOURCE_BOX[2 * d + 1] - SOURCE_BOX[2 * d]) * (nodes + 1.0) + SOURCE_BOX[2 * d]
        for d in range(3)
    ]
    x, y, z = np.meshgrid(*axes, indexing="ij")
    weight = weights[:, None, None] * weights[None, :, None] * weights[None, None, :]
    rho = np.sqrt((x - POINT[0]) ** 2 + (y - POINT[1]) ** 2 + (z - POINT[2]) ** 2)
    kernel = np.exp(-SIGMA_T * rho) / (4.0 * math.pi * rho**2)
    volume = np.prod([SOURCE_BOX[2 * d + 1] - SOURCE_BOX[2 * d] for d in range(3)])
    return volume / 8.0 * (weight * kernel).sum()


if __name__ == "__main__":
    nodes = [i * H for i in range(round(LENGTH / H) + 1)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    source_volume = box(SOURCE_BOX)
    grid.SetBlockIDFromLogicalVolume(source_volume, 1, True)
    grid.SetBlockIDFromLogicalVolume(box(ABSORBER_BOX), 2, True)

    def make_xs_map(scattering):
        xs_map = []
        for block, sigma_s in SIGMA_S.items():
            xs = MultiGroupXS()
            xs.CreateSimpleOneGroup(SIGMA_T, sigma_s / SIGMA_T if scattering else 0.0)
            xs_map.append({"block_ids": [block], "xs": xs})
        return xs_map

    xs_maps = {True: make_xs_map(True), False: make_xs_map(False)}
    quadrature = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=8, scattering_order=0)
    detector = PointSource(location=list(POINT), strength=[1.0])

    def solve(adjoint, scattering=True, uncollided_file=None):
        """Forward: volumetric source. Adjoint: point detector, as a point source of the
        discrete-ordinates problem or through the uncollided file."""
        sources = {}
        if uncollided_file is not None:
            sources["uncollided_flux"] = uncollided_file
        elif adjoint:
            sources["point_sources"] = [detector]
        else:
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
            options={"adjoint": adjoint, "verbose_inner_iterations": False},
            **sources,
        )
        solver = SteadyStateSourceSolver(problem=problem)
        solver.Initialize()
        solver.Execute()
        return problem

    def point_value(problem):
        ffi = FieldFunctionInterpolationPoint()
        ffi.SetPointOfInterest(Vector3(*POINT))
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

    # Discrete ordinates only.
    forward = solve(False)
    forward.WriteFluxMoments(PREFIX + "F_phi_")
    response_sn = point_value(forward)
    response_sn_adjoint = source_integral(solve(True))
    response_u_sn = source_integral(solve(True, scattering=False))

    # Ray-traced adjoint uncollided flux of the point detector.
    uncollided_file = PREFIX + "adjoint.h5"
    if rank == 0 and os.path.exists(uncollided_file):
        os.remove(uncollided_file)
    comm.Barrier()
    generator = UncollidedProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{"groups_from_to": [0, 0]}],
        xs_map=xs_maps[True],
        point_sources=[detector],
        scattering_order=0,
        options={"adjoint": True},
        method="ray_trace",
        ray_tracer="material_hull",
        exact_near_source_leakage=True,
    )
    generation = UncollidedSolver(problem=generator, file_name=uncollided_file)
    generation.Initialize()
    generation.Execute()

    # Uncollided part alone (no scattering, so the collided part is zero), then both parts.
    adjoint_u = solve(True, scattering=False, uncollided_file=uncollided_file)
    response_u = source_integral(adjoint_u)
    response_split = source_integral(solve(True, uncollided_file=uncollided_file))

    last_collision = 0.0
    for block, sigma_s in SIGMA_S.items():
        postprocessor = CrossSectionSensitivityPostprocessor(
            problem=adjoint_u,
            sensitivity_type="scatter",
            block_ids=[block],
            moment=0,
            from_group=0,
            to_group=0,
            forward_flux_moments=PREFIX + "F_phi_",
        )
        postprocessor.Execute()
        last_collision += sigma_s * float(postprocessor.GetValue()[0][0])

    response_u_exact = analytic_uncollided_response()
    collided = response_split - response_u

    if rank == 0:
        print(f"PT3D_RESPONSE_SN={response_sn:.10e}")
        print(f"PT3D_RESPONSE_SPLIT={response_split:.10e}")
        print(f"PT3D_UNCOLLIDED_FRACTION={response_u_exact / response_split:.6e}")
        print(f"PT3D_UNCOLLIDED_VS_ANALYTIC={abs(response_u / response_u_exact - 1.0):.6e}")
        print(f"PT3D_UNCOLLIDED_SN_OVER_ANALYTIC={response_u_sn / response_u_exact:.6e}")
        print(f"PT3D_LAST_COLLISION_REL_DIFF={abs(last_collision / collided - 1.0):.6e}")
        print(f"PT3D_SN_DUALITY_REL_DIFF={abs(response_sn_adjoint / response_sn - 1.0):.6e}")
        print(f"PT3D_SPLIT_VS_SN_REL_DIFF={abs(response_split / response_sn - 1.0):.6e}")

    comm.Barrier()
    if rank == 0:
        for name in os.listdir("."):
            if name.startswith(PREFIX) and name.endswith(".h5"):
                os.remove(name)
