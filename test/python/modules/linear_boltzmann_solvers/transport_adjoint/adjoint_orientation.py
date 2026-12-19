#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Orientation of the stored adjoint solution in 1D, 2D, and 3D (option ``dim`` = 1, 2, or 3).

After an adjoint solve the stored angular flux at index n is psi_adj(Omega_n), and the stored flux
moments are those of that angular flux, so a moment of degree ell carries the factor (-1)^ell
relative to the moments of the sweep. This test checks that orientation against relations that do
not use the adjoint machinery.

Problem: one group, an orthogonal grid with vacuum boundaries, a unit source in a box A, and the QoI
R = int_B phi dV over a separate box B. The background has sigma_t = 1 and a denser block lies
between A and B. Both materials scatter with Legendre moments up to P3, and the flux moments are
kept to ell = 3, so even and odd degrees are present in the operator and in the solution.

Solves, all to 1e-13:
  F      forward, source 1 in A.
  T      forward, source 1 in B (psi_tilde, the forward solution of the adjoint source).
  A      adjoint, source 1 in B.
  Fu, Au uncollided parts: the same sources without scattering (L0 psi_u = q).
  Fc, Ac collided parts: no external source, driven by the scattering source of the uncollided flux
         through source moments (L psi_c = S psi_u). For the adjoint, psi_adj_u is the importance of
         particles that reach the detector without another collision (the "last-collided"
         importance), and the process is the same.

Checks:
a. Duality, ORIENT_DUALITY_REL_DIFF = |R_adj / R_fwd - 1| with R_adj = int_A q phi_adj dV. The
   source and the QoI are isotropic, so only ell = 0 enters: this check is BLIND to the (-1)^ell
   and to the pairing of directions. It does not verify the orientation.
b. Reciprocity. In one group the transposed cross sections are the forward ones, so
   psi_adj(r, Omega) = psi_tilde(r, -Omega). The stored data must satisfy
   phi_adj_lm = (-1)^ell phi_tilde_lm for every stored (ell, m), and psi_adj_n = psi_tilde at the
   opposite direction, which is -Omega in 3D, (-Ox, -Oy, Oz) in 2D (only ell + m even is kept, so
   the factor is still (-1)^ell), and (Ox, Oy, -Oz) in 1D (m = 0 only).
     ORIENT_RECIP_EVEN_ERR, ORIENT_RECIP_ODD_ERR: max nodal error of the even and odd moments,
       relative to the largest moment of that parity.
     ORIENT_RECIP_PSI_ERR: max nodal error of the angular flux, relative to its maximum. The
       opposite direction is found here from the direction cosines, not taken from OpenSn.
     ORIENT_SIGN_ANCHOR: a sign that does not depend on the code. In the gap between A and B, the
       net current of the forward solution T points away from its source B, toward A (negative
       along the axis from A to B; it equals the removal and leakage rate on the A side). Particles
       there that move toward B are more important, so the ell = 1 adjoint moment along that axis is
       positive. 1 if int_gap phi_adj_1 > 0 and int_gap phi_tilde_1 < 0, each at least 1% of the
       scalar integral.
c. Internal consistency, ORIENT_D2M_EVEN_ERR, ORIENT_D2M_ODD_ERR: the moments recomputed from the
   stored adjoint angular flux with the quadrature's discrete-to-moment operator,
   phi_lm = sum_n w_n Y_lm(Omega_n) psi_n, against the stored moments.
e. Contributon flow. The contributon current J_c = W sum_n w_n Omega_n psi_n psi_adj_n is
   divergence free between A and B, so its flow through any plane between them equals R. For the
   upwind DFEM discretization this holds exactly with upwind traces (EvaluateSurfaceResponse).
     ORIENT_PLANE_MAX_ERR: max over three planes between A and B of |R_plane / R_fwd - 1|.
     ORIENT_OUTSIDE_PLANE_FRACTION: |R_plane / R_fwd| for a plane with A and B on the same side (0).
g. Collided-uncollided split.
     ORIENT_SPLIT_FWD_ERR, ORIENT_SPLIT_ADJ_ERR: max nodal error of psi_u + psi_c against psi and
       of the moments, forward and adjoint. The adjoint value depends on the mapping of the
       physical adjoint moments back to the sweep orientation in the source moments.
     ORIENT_UNCOLLIDED_DUALITY_REL_DIFF: |R_u,adj / R_u,fwd - 1| for the uncollided response.
     ORIENT_UNCOLLIDED_PLANE_MAX_ERR: psi_u psi_adj_u is also conserved (the collision terms
       cancel), so its flow through the three planes equals R_u.
     ORIENT_LAST_COLLISION_REL_DIFF: the collided response written with the last collision,
       R - R_u = <psi, S^T psi_adj_u> = sum over materials and degrees of
       sigma_s,ell (2 ell + 1) sum_m int phi_lm phi_adj_u,lm dV,
       evaluated by CrossSectionSensitivityPostprocessor from the forward moments and the moments
       of the uncollided adjoint. The odd degrees contribute, so this is another check of the
       sign of the odd adjoint moments against a reference made of scalar fluxes only.
     ORIENT_FIRST_COLLISION_REL_DIFF: the same response written with the first collision,
       R - R_u = <psi_adj, S psi_u>, from the moments of the uncollided forward flux and of the
       adjoint.
     ORIENT_COLLIDED_FRACTION: (R - R_u) / R, which shows that both parts matter (not checked).
ORIENT_ODD_MOMENTS_SIGNIFICANT is 1 if the largest odd adjoint moment is at least 5% of the largest
adjoint moment, so the odd checks are not vacuous.

Sensitivity to defects: without the odd-ell sign change of the moments, ORIENT_RECIP_ODD_ERR and
ORIENT_D2M_ODD_ERR are 2, the sign anchor fails, and the two collision forms are wrong. Without the
exchange of opposite angular fluxes, ORIENT_RECIP_PSI_ERR, ORIENT_D2M_ODD_ERR, and the plane flows
are of order 1.
"""

import os
import sys

import numpy as np
from mpi4py import MPI

comm = MPI.COMM_WORLD
rank = comm.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import (
    GLCProductQuadrature2DXY,
    GLCProductQuadrature3DXYZ,
    GLProductQuadrature1DSlab,
)
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.post import CrossSectionSensitivityPostprocessor
from pyopensn.response import ResponseEvaluator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

DIM = int(globals().get("dim", 1))
PREFIX = f"adjoint_orientation_{DIM}d_"
SCATTERING_ORDER = 3
# sigma_t and the Legendre moments sigma_s,ell of the background (also A and B) and of the block.
BACKGROUND = (1.0, (0.6, 0.15, 0.06, 0.02))
BLOCK = (2.0, (0.8, 0.2, 0.05, 0.01))


def global_max(value):
    return comm.allreduce(float(value), op=MPI.MAX)


def load_xs(tag, sigma_t, moments):
    name = f"{PREFIX}{tag}.xs"
    if rank == 0:
        lines = ["NUM_GROUPS 1", f"NUM_MOMENTS {len(moments)}", "SIGMA_T_BEGIN", f"0 {sigma_t}"]
        lines += ["SIGMA_T_END", "TRANSFER_MOMENTS_BEGIN"]
        lines += [f"M_GFROM_GTO_VAL {ell} 0 0 {value}" for ell, value in enumerate(moments)]
        lines += ["TRANSFER_MOMENTS_END"]
        with open(name, "w") as f:
            f.write("\n".join(lines) + "\n")
    comm.Barrier()
    xs = MultiGroupXS()
    xs.LoadFromOpenSn(name)
    comm.Barrier()
    if rank == 0:
        os.remove(name)
    return xs


def box(lo, hi):
    """Logical volume lo < x < hi along the active axes (z in 1D)."""
    if DIM == 1:
        return RPPLogicalVolume(infx=True, infy=True, zmin=lo[0], zmax=hi[0])
    if DIM == 2:
        return RPPLogicalVolume(xmin=lo[0], xmax=hi[0], ymin=lo[1], ymax=hi[1], infz=True)
    return RPPLogicalVolume(
        xmin=lo[0], xmax=hi[0], ymin=lo[1], ymax=hi[1], zmin=lo[2], zmax=hi[2]
    )


def integral(field_function, volume):
    ffi = FieldFunctionInterpolationVolume()
    ffi.SetOperationType("sum")
    ffi.SetLogicalVolume(volume)
    ffi.AddFieldFunction(field_function)
    ffi.Execute()
    return ffi.GetValue()


if __name__ == "__main__":
    # Geometry: A and B are separated along the first axis; the block lies between them.
    h = 0.1 if DIM == 1 else 0.2
    if DIM == 1:
        lengths = [4.0]
        a_box, b_box = ([0.4], [1.2]), ([2.8], [3.6])
        block_box = ([1.8], [2.2])
        planes, outside_plane = [1.4, 2.0, 2.6], 0.2
        quadrature = GLProductQuadrature1DSlab(n_polar=8, scattering_order=SCATTERING_ORDER)
    elif DIM == 2:
        lengths = [4.0, 2.0]
        a_box, b_box = ([0.4, 0.4], [1.2, 1.2]), ([2.8, 0.8], [3.6, 1.6])
        block_box = ([1.8, 0.0], [2.2, 1.2])
        planes, outside_plane = [1.4, 2.0, 2.6], 0.2
        quadrature = GLCProductQuadrature2DXY(
            n_polar=4, n_azimuthal=8, scattering_order=SCATTERING_ORDER
        )
    else:
        lengths = [2.8, 1.6, 1.6]
        a_box, b_box = ([0.4, 0.2, 0.2], [1.0, 0.8, 0.8]), ([2.0, 0.8, 0.6], [2.6, 1.4, 1.2])
        block_box = ([1.4, 0.0, 0.0], [1.6, 1.0, 1.6])
        planes, outside_plane = [1.2, 1.6, 1.8], 0.2
        quadrature = GLCProductQuadrature3DXYZ(
            n_polar=4, n_azimuthal=8, scattering_order=SCATTERING_ORDER
        )
    axis = "z" if DIM == 1 else "x"
    node_sets = [[i * h for i in range(round(length / h) + 1)] for length in lengths]
    grid = OrthogonalMeshGenerator(node_sets=node_sets).Execute()
    grid.SetUniformBlockID(0)
    volume_a, volume_b = box(*a_box), box(*b_box)
    grid.SetBlockIDFromLogicalVolume(volume_a, 1, True)
    grid.SetBlockIDFromLogicalVolume(volume_b, 2, True)
    grid.SetBlockIDFromLogicalVolume(box(*block_box), 3, True)
    # The gap spans the whole cross section between A and B.
    gap_lo = [a_box[1][0]] + [0.0] * (DIM - 1)
    gap_hi = [b_box[0][0]] + lengths[1:]
    volume_gap = box(gap_lo, gap_hi)

    no_scattering = (0.0,)
    xs_map = [
        {"block_ids": [0, 1, 2], "xs": load_xs("background", *BACKGROUND)},
        {"block_ids": [3], "xs": load_xs("block", *BLOCK)},
    ]
    xs_map_absorber = [
        {"block_ids": [0, 1, 2], "xs": load_xs("background_abs", BACKGROUND[0], no_scattering)},
        {"block_ids": [3], "xs": load_xs("block_abs", BLOCK[0], no_scattering)},
    ]

    def solve(adjoint, source_volume=None, scattering=True, source_moments=None):
        """Solve and return the problem. Without a source volume the problem is driven by the
        source moments made from the flux-moment file ``source_moments``."""
        sources = []
        if source_volume is not None:
            sources = [VolumetricSource(logical_volume=source_volume, group_strength=[1.0])]
        problem = DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[
                {
                    "groups_from_to": (0, 0),
                    "angular_quadrature": quadrature,
                    "inner_linear_method": "petsc_gmres",
                    "l_abs_tol": 1.0e-13,
                    "l_max_its": 500,
                }
            ],
            xs_map=xs_map if scattering else xs_map_absorber,
            volumetric_sources=sources,
            options={
                "adjoint": adjoint,
                "save_angular_flux": True,
                "use_source_moments": source_moments is not None,
                "verbose_inner_iterations": False,
            },
        )
        if source_moments is not None:
            problem.ReadFluxMomentsAndMakeSourceMoments(source_moments, False)
        solver = SteadyStateSourceSolver(problem=problem)
        solver.Initialize()
        solver.Execute()
        return problem

    num_moments = quadrature.GetNumMoments()
    num_directions = quadrature.GetNumAngles()

    def moments(problem):
        return np.array(problem.GetPhiNewLocal()).reshape(-1, num_moments)

    def angular(problem):
        return np.array(problem.GetPsi()[0]).reshape(-1, num_directions)

    def scalar_flux(problem):
        return problem.GetScalarFluxFieldFunction()[0]

    interior = {f"p{k}": (axis, value) for k, value in enumerate(planes)}
    interior["outside"] = (axis, outside_plane)
    surfaces = list(interior)

    forward = solve(False, volume_a)
    forward.WriteFluxMoments(PREFIX + "F_phi_")
    forward.WriteSurfaceAngularFluxes(PREFIX + "F_", interior_surfaces=interior)
    tilde = solve(False, volume_b)
    adjoint = solve(True, volume_b)
    adjoint.WriteSurfaceAngularFluxes(PREFIX + "A_", interior_surfaces=interior)

    # Uncollided and collided parts.
    forward_u = solve(False, volume_a, scattering=False)
    forward_u.WriteFluxMoments(PREFIX + "Fu_phi_")
    forward_u.WriteSurfaceAngularFluxes(PREFIX + "Fu_", interior_surfaces=interior)
    forward_c = solve(False, source_moments=PREFIX + "Fu_phi_")
    adjoint_u = solve(True, volume_b, scattering=False)
    adjoint_u.WriteFluxMoments(PREFIX + "Au_phi_")
    adjoint_u.WriteSurfaceAngularFluxes(PREFIX + "Au_", interior_surfaces=interior)
    adjoint_c = solve(True, source_moments=PREFIX + "Au_phi_")

    # a. Duality.
    r_fwd = integral(scalar_flux(forward), volume_b)
    r_adj = integral(scalar_flux(adjoint), volume_a)

    # b. Reciprocity.
    harmonics = quadrature.GetMomentToHarmonicsIndexMap()
    ell = np.array([harmonic.ell for harmonic in harmonics])
    odd = ell % 2 == 1
    phi_adj, phi_tilde = moments(adjoint), moments(tilde)
    psi_adj, psi_tilde = angular(adjoint), angular(tilde)
    scale = {
        "even": global_max(np.abs(phi_adj[:, ~odd]).max()),
        "odd": global_max(np.abs(phi_adj[:, odd]).max()),
        "psi": global_max(np.abs(psi_adj).max()),
    }

    def parity_errors(difference):
        return (
            global_max(np.abs(difference[:, ~odd]).max()) / scale["even"],
            global_max(np.abs(difference[:, odd]).max()) / scale["odd"],
        )

    recip_even, recip_odd = parity_errors(phi_adj - (-1.0) ** ell * phi_tilde)

    omegas = np.array([[omega.x, omega.y, omega.z] for omega in quadrature.omegas])
    flip = {1: (1.0, 1.0, -1.0), 2: (-1.0, -1.0, 1.0), 3: (-1.0, -1.0, -1.0)}[DIM]
    distance = np.abs((omegas * flip)[:, None, :] - omegas[None, :, :]).max(axis=2)
    opposite = distance.argmin(axis=1)
    assert distance.min(axis=1).max() < 1.0e-12, "a direction has no opposite in the quadrature"
    recip_psi = global_max(np.abs(psi_adj - psi_tilde[:, opposite]).max()) / scale["psi"]

    # Sign anchor: the ell = 1 harmonic along the axis from A to B is the one that equals that
    # direction cosine, which is read from the discrete-to-moment operator itself.
    weights = np.array(quadrature.weights)
    discrete_to_moment = np.array(quadrature.GetDiscreteToMomentOperator())
    axis_index = 2 if DIM == 1 else 0
    harmonic_values = discrete_to_moment / weights[:, None]
    current = [
        m
        for m in range(num_moments)
        if np.abs(harmonic_values[:, m] - omegas[:, axis_index]).max() < 1.0e-12
    ]
    assert len(current) == 1 and ell[current[0]] == 1, "no harmonic equals the axis cosine"

    def gap_current_ratio(problem):
        fields = problem.GetScalarFluxFieldFunction(only_scalar_flux=False)[0]
        return integral(fields[current[0]], volume_gap) / integral(fields[0], volume_gap)

    adjoint_ratio, tilde_ratio = gap_current_ratio(adjoint), gap_current_ratio(tilde)
    sign_anchor = int(adjoint_ratio > 0.01 and tilde_ratio < -0.01)

    # c. Stored adjoint moments against the moments of the stored adjoint angular flux.
    d2m_even, d2m_odd = parity_errors(phi_adj - psi_adj @ discrete_to_moment)

    # e. Contributon flow through planes, and the same for the uncollided parts.
    evaluator = ResponseEvaluator(problem=forward)
    evaluator.SetOptions(
        data=[
            {
                "name": name,
                "file_prefixes": {"surface_angular_fluxes": PREFIX + name + "_"},
                "surfaces": surfaces,
            }
            for name in ("F", "A", "Fu", "Au")
        ]
    )
    flows = evaluator.EvaluateSurfaceResponse("F", "A", surfaces)
    flows_u = evaluator.EvaluateSurfaceResponse("Fu", "Au", surfaces)
    between = [name for name in surfaces if name != "outside"]
    plane_err = max(abs(flows[name]["total"] / r_fwd - 1.0) for name in between)
    outside_fraction = abs(flows["outside"]["total"] / r_fwd)

    # g. Collided-uncollided split.
    def split_error(total, uncollided, collided):
        error_phi = np.abs(moments(total) - moments(uncollided) - moments(collided)).max()
        error_psi = np.abs(angular(total) - angular(uncollided) - angular(collided)).max()
        return max(
            global_max(error_phi) / global_max(np.abs(moments(total)).max()),
            global_max(error_psi) / global_max(np.abs(angular(total)).max()),
        )

    split_fwd = split_error(forward, forward_u, forward_c)
    split_adj = split_error(adjoint, adjoint_u, adjoint_c)
    r_u_fwd = integral(scalar_flux(forward_u), volume_b)
    r_u_adj = integral(scalar_flux(adjoint_u), volume_a)
    plane_u_err = max(abs(flows_u[name]["total"] / r_u_fwd - 1.0) for name in between)

    def collision_integral(adjoint_problem, forward_moments):
        """sum over materials and degrees of sigma_s,ell (2 ell + 1) sum_m int phi_lm phi_adj_lm."""
        total = 0.0
        for blocks, (_, sigma_s) in (([0, 1, 2], BACKGROUND), ([3], BLOCK)):
            postprocessor = CrossSectionSensitivityPostprocessor(
                problem=adjoint_problem,
                sensitivity_type="scatter",
                block_ids=blocks,
                from_group=0,
                to_group=0,
                forward_flux_moments=forward_moments,
            )
            postprocessor.Execute()
            total += float(np.dot(sigma_s, postprocessor.GetValue()[0]))
        return total

    r_collided = r_fwd - r_u_fwd
    last_collision = collision_integral(adjoint_u, PREFIX + "F_phi_")
    first_collision = collision_integral(adjoint, PREFIX + "Fu_phi_")

    odd_significant = int(scale["odd"] >= 0.05 * max(scale["even"], scale["odd"]))

    if rank == 0:
        print(f"ORIENT_RESPONSE={r_fwd:.10e}")
        print(f"ORIENT_DUALITY_REL_DIFF={abs(r_adj / r_fwd - 1.0):.6e}")
        print(f"ORIENT_RECIP_EVEN_ERR={recip_even:.6e}")
        print(f"ORIENT_RECIP_ODD_ERR={recip_odd:.6e}")
        print(f"ORIENT_RECIP_PSI_ERR={recip_psi:.6e}")
        print(f"ORIENT_GAP_CURRENT_RATIO_ADJOINT={adjoint_ratio:.6e}")
        print(f"ORIENT_GAP_CURRENT_RATIO_FORWARD={tilde_ratio:.6e}")
        print(f"ORIENT_SIGN_ANCHOR={sign_anchor}")
        print(f"ORIENT_D2M_EVEN_ERR={d2m_even:.6e}")
        print(f"ORIENT_D2M_ODD_ERR={d2m_odd:.6e}")
        print(f"ORIENT_PLANE_MAX_ERR={plane_err:.6e}")
        print(f"ORIENT_OUTSIDE_PLANE_FRACTION={outside_fraction:.6e}")
        print(f"ORIENT_SPLIT_FWD_ERR={split_fwd:.6e}")
        print(f"ORIENT_SPLIT_ADJ_ERR={split_adj:.6e}")
        print(f"ORIENT_UNCOLLIDED_DUALITY_REL_DIFF={abs(r_u_adj / r_u_fwd - 1.0):.6e}")
        print(f"ORIENT_UNCOLLIDED_PLANE_MAX_ERR={plane_u_err:.6e}")
        print(f"ORIENT_LAST_COLLISION_REL_DIFF={abs(last_collision / r_collided - 1.0):.6e}")
        print(f"ORIENT_FIRST_COLLISION_REL_DIFF={abs(first_collision / r_collided - 1.0):.6e}")
        print(f"ORIENT_COLLIDED_FRACTION={1.0 - r_u_fwd / r_fwd:.6e}")
        print(f"ORIENT_ODD_MOMENTS_SIGNIFICANT={odd_significant}")

    comm.Barrier()
    if rank == 0:
        for name in os.listdir("."):
            if name.startswith(PREFIX) and name.endswith(".h5"):
                os.remove(name)
