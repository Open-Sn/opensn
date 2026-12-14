#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SurfacePostprocessor in curvilinear geometry, in physical (full-revolution) units.

An RZ cylinder (R = 3, H = 2) and a 1D solid sphere (R = 1) have a uniform source Q = 1,
sigma_t = 1, and c = 0.6. Reflecting rmin/zmin/zmax and isotropic inflow on the outer surface
equal to the infinite-medium flux give the exact uniform, isotropic solution phi = Q / sigma_a.
On the outer surface of area A (2 pi R H for the cylinder, 4 pi R^2 for the sphere):

- the incoming current integral equals -phi * A * sum(w |Omega . n|) over the entering
  directions of the quadrature (the weights sum to 1), and the average equals it divided by A,
- the net current is zero.

With a vacuum outer surface instead, the net current integral equals ComputeLeakage and
production minus absorption from the balance table. Without the curvilinear measure scale, the
integrals are low by 2 pi in RZ and 4 pi in the sphere.
"""

import math
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DRZ, GLProductQuadrature1DSpherical
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.post import SurfacePostprocessor
from pyopensn.solver import DiscreteOrdinatesCurvilinearProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

Q, SIGMA_T, C = 1.0, 1.0, 0.6
PHI = Q / (SIGMA_T * (1.0 - C))


def rz_grid(radius, height):
    grid = OrthogonalMeshGenerator(
        node_sets=[[radius * i / 6 for i in range(7)], [height * i / 4 for i in range(5)]],
        coord_sys="cylindrical",
    ).Execute()
    grid.SetUniformBlockID(0)
    return grid


def sphere_grid(radius):
    nodes = [radius * i / 10 for i in range(11)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes], coord_sys="spherical").Execute()
    grid.SetUniformBlockID(0)
    return grid


def solve(grid, quad, bcs):
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(SIGMA_T, C)
    problem = DiscreteOrdinatesCurvilinearProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": quad,
                "angle_aggregation_type": "azimuthal",
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 500,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[Q])],
        boundary_conditions=bcs,
        options={"verbose_inner_iterations": False},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    return problem, solver


def surface_value(problem, value_type, current_type, boundary):
    pps = SurfacePostprocessor(
        problem=problem, value_type=value_type, current_type=current_type, boundaries=[boundary]
    )
    pps.Execute()
    return pps.GetValue()[0][0]


def check(label, make_grid, quad, reflecting, outer, area, normal_component):
    # Exact isotropic solution with isotropic inflow on the outer surface.
    bcs = [{"name": name, "type": "reflecting"} for name in reflecting]
    bcs.append({"name": outer, "type": "isotropic", "group_strength": [PHI]})
    problem, _ = solve(make_grid(), quad, bcs)
    entering = sum(
        w * abs(normal_component(omega))
        for omega, w in zip(quad.omegas, quad.weights)
        if normal_component(omega) < 0.0
    )
    reference = -PHI * area * entering
    incoming = surface_value(problem, "integral", "incoming", outer)
    average = surface_value(problem, "avg", "incoming", outer)
    outgoing = surface_value(problem, "integral", "outgoing", outer)
    net = surface_value(problem, "integral", "net", outer)
    incoming_error = abs(incoming - reference) / abs(reference)
    average_error = abs(average - reference / area) / abs(reference / area)
    net_ratio = abs(net) / outgoing

    # Vacuum outer surface: the net current is the leakage.
    bcs = [{"name": name, "type": "reflecting"} for name in reflecting]
    bcs.append({"name": outer, "type": "vacuum"})
    problem, solver = solve(make_grid(), quad, bcs)
    net = surface_value(problem, "integral", "net", outer)
    leakage = float(problem.ComputeLeakage([outer])[outer][0])
    balance = solver.ComputeBalanceTable()
    leakage_error = abs(net - leakage) / abs(leakage)
    balance_error = abs(
        net - (balance["production_rate"] - balance["absorption_rate"])
    ) / balance["production_rate"]

    if rank == 0:
        print(f"SPP_{label}_INCOMING_REL_ERR={incoming_error:.6e}")
        print(f"SPP_{label}_AVG_REL_ERR={average_error:.6e}")
        print(f"SPP_{label}_NET_OVER_OUTGOING={net_ratio:.6e}")
        print(f"SPP_{label}_LEAKAGE_REL_ERR={leakage_error:.6e}")
        print(f"SPP_{label}_BALANCE_REL_ERR={balance_error:.6e}")


if __name__ == "__main__":
    R, H = 3.0, 2.0
    check(
        "RZ",
        lambda: rz_grid(R, H),
        GLCProductQuadrature2DRZ(n_polar=4, n_azimuthal=8, scattering_order=0),
        ["rmin", "zmin", "zmax"],
        "rmax",
        2.0 * math.pi * R * H,
        lambda omega: omega.x,
    )

    R = 1.0
    check(
        "SPH",
        lambda: sphere_grid(R),
        GLProductQuadrature1DSpherical(n_polar=8, scattering_order=0),
        [],
        "zmax",
        4.0 * math.pi * R * R,
        lambda omega: omega.z,
    )
