#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Pure absorption in cells that are not star-shaped about the average of their vertices.

The piecewise linear basis splits a cell into side simplices around a center. With the average of
the vertices as the center, some sides of these cells are inverted, and the mass matrix is
indefinite. The matrix that the sweep solves in the cell is then singular at some values of
sigma_t, and the flux near these values is arbitrarily large. The basis must use another center.

Checks:
  INVERTED_SIDES_L_MAX_ERR: one L-shaped cell with vacuum boundaries and a source q = sigma_t, in 2D
    and as a prism between reflecting planes. The angular flux at a point is 1 - exp(-sigma_t d),
    with d the distance to the boundary against the direction of flight. The error is that of the
    average flux in the cell, for several values of sigma_t.
  INVERTED_SIDES_MAX_FLUX: an extruded mesh with three non-convex pentagons, no source, and an
    incident flux of one on every boundary. The exact flux is between zero and one.
"""

import os
import sys

import numpy as np
from mpi4py import MPI

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY, GLCProductQuadrature3DXYZ
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

MESHES = "../../../../assets/mesh/"


def make_grid(filename, height=None):
    reader = FromFileMeshGenerator(filename=MESHES + filename)
    if height is not None:
        reader = ExtruderMeshGenerator(inputs=[reader], layers=[{"z": height, "n": 1}])
    grid = reader.Execute()
    grid.SetUniformBlockID(0)
    return grid


def solve(grid, quadrature, sigma_t, source, boundary_conditions):
    """Return the flux at the nodes and its average in the first cell."""
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=0.0)
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[{
            "groups_from_to": (0, 0),
            "angular_quadrature": quadrature,
            "inner_linear_method": "classic_richardson",
            "l_abs_tol": 1.0e-10,
            "l_max_its": 200,
        }],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[source])],
        boundary_conditions=boundary_conditions,
        options={"verbose_inner_iterations": False},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("The transport solve did not converge.")
    phi = np.array(problem.GetPhiNewLocal())
    if not np.all(np.isfinite(phi)):
        raise RuntimeError("The flux is not finite.")
    mass = np.array(problem.GetLocalCellData()["mass_matrices"][0])
    average = mass.sum(axis=0) @ phi[:len(mass)] / mass.sum()
    if not np.isfinite(average):
        raise RuntimeError("The average flux is not finite.")
    return phi, average


def exact_l_averages(quadrature, sigmas):
    """Average flux in the L-shape of l_shaped_polygon.obj, from midpoints of a fine grid."""
    corners = np.array([(0, 0), (3, 0), (3, 1), (1, 1), (1, 3), (0, 3)], dtype=float)
    x = (np.arange(120) + 0.5) / 40.0
    px, py = (a.ravel() for a in np.meshgrid(x, x))
    inside = (px < 1.0) | (py < 1.0)
    px, py = px[inside], py[inside]
    averages = np.zeros(len(sigmas))
    for weight, omega in zip(quadrature.weights, quadrature.omegas):
        distance = np.full(px.size, np.inf)
        for a, b in zip(corners, np.roll(corners, -1, axis=0)):
            edge = b - a
            # Solve p - t omega = a + s edge for the path length t and the edge coordinate s.
            determinant = omega.y * edge[0] - omega.x * edge[1]
            if abs(determinant) < 1.0e-14:
                continue
            t = ((py - a[1]) * edge[0] - (px - a[0]) * edge[1]) / determinant
            s = ((px - a[0]) * -omega.y + (py - a[1]) * omega.x) / -determinant
            distance = np.where((t > 0.0) & (s >= 0.0) & (s <= 1.0) & (t < distance), t, distance)
        averages += [weight * np.mean(1.0 - np.exp(-sigma * distance)) for sigma in sigmas]
    return averages / np.sum(quadrature.weights)


if __name__ == "__main__":
    if MPI.COMM_WORLD.size != 1:
        raise RuntimeError("This test runs on 1 rank.")

    sigmas = [0.5, 2.0, 3.8, 6.0, 9.0, 12.0]
    quadrature = GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=16, scattering_order=0)
    exact = exact_l_averages(quadrature, sigmas)
    polygon = make_grid("l_shaped_polygon.obj")
    prism = make_grid("l_shaped_polygon.obj", 1.0)
    for name, z in (("zmin", 0.0), ("zmax", 1.0)):
        plane = RPPLogicalVolume(infx=True, infy=True, zmin=z - 0.01, zmax=z + 0.01)
        prism.SetBoundaryIDFromLogicalVolume(plane, name, True)
    quadrature_3d = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=16, scattering_order=0)
    planes = [{"name": name, "type": "reflecting"} for name in ("zmin", "zmax")]
    l_error = 0.0
    for sigma, average in zip(sigmas, exact):
        for grid, aquad, boundaries in ((polygon, quadrature, []), (prism, quadrature_3d, planes)):
            computed = solve(grid, aquad, sigma, sigma, boundaries)[1]
            print(f"sigma_t={sigma} exact={average:.6f} computed={computed:.6f}")
            l_error = max(l_error, abs(computed - average))

    pentagons = make_grid("square2x2_partition_cyclic3.obj", 0.2)
    pentagons.SetOrthogonalBoundaries()
    inflow = [{"name": name, "type": "isotropic", "group_strength": [1.0]}
              for name in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")]
    max_flux = 0.0
    # With the vertex average as the center, the sweep matrix of one pentagon is singular at the
    # last value.
    for sigma in (5.0, 80.0, 1447.4445246847):
        phi = solve(pentagons, quadrature_3d, sigma, 0.0, inflow)[0]
        print(f"sigma_t={sigma} minimum={phi.min():.6e} maximum={phi.max():.6e}")
        max_flux = max(max_flux, float(np.abs(phi).max()))

    print(f"INVERTED_SIDES_L_MAX_ERR={l_error:.6e}")
    print(f"INVERTED_SIDES_MAX_FLUX={max_flux:.6e}")
