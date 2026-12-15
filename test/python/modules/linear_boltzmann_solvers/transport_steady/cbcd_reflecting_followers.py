#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check device CBC when a single angle set has more than 32 reflecting followers.

gpu_cbc_sweep_workers (default 1) sets the number of GPU CBC sweep workers.
"""

# The exact solution is the uniform flux strength / sigma_a. The reflecting faces do not face each
# other, so no flux is lagged and the first sweep gives the exact flux. The limit of 1e-12 allows
# only for round-off.

import math
from pathlib import Path

from mpi4py import MPI

size = MPI.COMM_WORLD.size

from pyopensn.context import Log
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.mesh import FromFileMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def write_mesh(path, num_facets, reflecting):
    """Write a triangle fan with a separate boundary ID for each reflecting facet."""
    with path.open("w") as mesh:
        mesh.write("$MeshFormat\n2.2 0 8\n$EndMeshFormat\n")
        mesh.write(f"$PhysicalNames\n{len(reflecting) + 1}\n")
        mesh.write('1 1 "rest"\n')
        for side in sorted(reflecting):
            mesh.write(f'1 {side + 2} "r{side}"\n')
        mesh.write(f"$EndPhysicalNames\n$Nodes\n{num_facets + 1}\n")
        for j in range(num_facets):
            azimuth = math.pi * (2 * j - 1) / num_facets
            mesh.write(f"{j + 1} {math.cos(azimuth):.17g} {math.sin(azimuth):.17g} 0\n")
        mesh.write(f"{num_facets + 1} 0 0 0\n")
        mesh.write(f"$EndNodes\n$Elements\n{2 * num_facets}\n")
        for j in range(num_facets):
            tag = j + 2 if j in reflecting else 1
            mesh.write(f"{j + 1} 1 2 {tag} {tag} {j + 1} {(j + 1) % num_facets + 1}\n")
        for j in range(num_facets):
            mesh.write(f"{j + num_facets + 1} 2 2 0 0 {j + 1} "
                       f"{(j + 1) % num_facets + 1} {num_facets + 1}\n")
        mesh.write("$EndElements\n")


def main():
    if size != 1:
        raise RuntimeError("This test requires one rank.")

    # All reflecting normals have a positive x component.
    # The direction at pi/128 is outgoing at all 33 reflecting faces.
    # Each reflection gives a different direction with a smaller x component.
    num_facets = 128
    reflecting = {j % num_facets for j in range(-16, 17)}
    path = Path("reflecting_followers.msh")
    write_mesh(path, num_facets, reflecting)
    grid = FromFileMeshGenerator(filename=str(path)).Execute()
    grid.SetUniformBlockID(0)
    quad = GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=num_facets, scattering_order=0)

    sigma_a = 1.25
    strength = 1.75
    exact = strength / sigma_a
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=sigma_a, c=0.0)
    boundaries = [dict(name=f"r{j}", type="reflecting") for j in sorted(reflecting)]
    # Prescribe the angular value of the uniform absorption solution on the remaining facets.
    boundaries.append(dict(name="rest", type="isotropic",
                           group_strength=[exact / math.fsum(quad.weights)]))
    problem = DiscreteOrdinatesProblem(
        mesh=grid, num_groups=1, sweep_type="CBC", use_gpus=True,
        groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quad,
                        angle_aggregation_type="single", allow_cycles=False,
                        inner_linear_method="classic_richardson", l_max_its=2, l_abs_tol=1e-12)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[strength])],
        boundary_conditions=boundaries,
        options={"gpu_cbc_sweep_workers": globals().get("gpu_cbc_sweep_workers", 1)},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("The absorber solve did not converge.")
    # A nonfinite flux value becomes an infinite error, so the check fails.
    error = max(abs(phi - exact) if math.isfinite(phi) else math.inf
                for phi in problem.GetPhiNewLocal())
    Log(f"CBC_REFLECTING_FOLLOWERS_MAX_ERROR={error:.16e}")


if __name__ == "__main__":
    main()
