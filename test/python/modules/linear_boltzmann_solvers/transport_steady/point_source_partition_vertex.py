#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Point source on a vertex shared by every partition.

A point source of strength S sits at the center (1, 1, 1) of a 2 x 2 x 2 cube of pure absorber
(sigma_t = sigma_a = 1) with vacuum boundaries, meshed by 4 x 4 x 4 hexahedra. With 4 ranks the
KBA partitioner cuts the mesh at x = 1 and y = 1, so the source vertex is a corner of two cells
on every rank. The source is split among the eight cells that contain it in proportion to their
volumes, so the split on each rank depends on the volumes of the cells that the other ranks own.

With geometry="rz" the same test runs in RZ geometry on the square (r, z) in [0, 2] x [0, 2]
with a reflecting axis, cut at r = 1 and z = 1 with 4 ranks. The source is then a ring of total
strength S at (r, z) = (1, 1), split among the four cells around the vertex in proportion to
their volumes weighted by r, so the volumes from the other ranks must also carry that weight.

Claims:
  - Conservation: the balance table reports production = S exactly (up to round-off), and
    absorption + outflow = S. If a rank used only the volumes of its own cells it would give each
    of its two cells half of the source instead of an eighth, and the production would be 4 S. In
    RZ, volumes without the r weight would also break the production.
  - Equal shares (Cartesian only): mesh, quadrature, and source are symmetric under reflection
    through each of the planes x = 1, y = 1, and z = 1, so the integral of the scalar flux over
    each of the eight octants of the cube is the same.

Checks:
  PSV_PROD_ERR: |production / S - 1|.
  PSV_BALANCE: |absorption + outflow - S| / S, from the balance table.
  PSV_OCTANT_SPREAD: (max - min) / mean of the octant integrals of the scalar flux (Cartesian).
"""

import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.mesh import OrthogonalMeshGenerator, KBAGraphPartitioner
from pyopensn.xs import MultiGroupXS
from pyopensn.source import PointSource
from pyopensn.aquad import GLCProductQuadrature2DRZ, GLCProductQuadrature3DXYZ
from pyopensn.solver import (DiscreteOrdinatesProblem, DiscreteOrdinatesCurvilinearProblem,
                             SteadyStateSourceSolver)
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume


def get_option(name, default):
    return globals()[name] if name in globals() else default


if __name__ == "__main__":
    if size not in (1, 4):
        sys.exit(f"Incorrect number of processors. Expected 1 or 4 but got {size}.")

    rz = get_option("geometry", "xyz") == "rz"
    nodes = [0.0, 0.5, 1.0, 1.5, 2.0]
    mesh_options = {"node_sets": [nodes, nodes] if rz else [nodes, nodes, nodes]}
    if rz:
        mesh_options["coord_sys"] = "cylindrical"
    if size == 4:
        mesh_options["partitioner"] = KBAGraphPartitioner(nx=2, ny=2, nz=1, xcuts=[1.0],
                                                          ycuts=[1.0])
    grid = OrthogonalMeshGenerator(**mesh_options).Execute()
    grid.SetUniformBlockID(0)

    absorber = MultiGroupXS()
    absorber.CreateSimpleOneGroup(1.0, 0.0)

    strength = 2.5
    groupset = {
        "groups_from_to": (0, 0),
        "inner_linear_method": "petsc_gmres",
        "l_abs_tol": 1.0e-12,
        "l_max_its": 200,
        "gmres_restart_interval": 50,
    }
    if rz:
        problem_type = DiscreteOrdinatesCurvilinearProblem
        groupset["angular_quadrature"] = GLCProductQuadrature2DRZ(n_polar=4, n_azimuthal=8,
                                                                  scattering_order=0)
        groupset["angle_aggregation_type"] = "azimuthal"
        location = [1.0, 1.0, 0.0]
        bcs = [{"name": "rmin", "type": "reflecting"}] + [
            {"name": f, "type": "vacuum"} for f in ("rmax", "zmin", "zmax")]
    else:
        problem_type = DiscreteOrdinatesProblem
        groupset["angular_quadrature"] = GLCProductQuadrature3DXYZ(n_polar=4, n_azimuthal=8,
                                                                   scattering_order=0)
        location = [1.0, 1.0, 1.0]
        bcs = [{"name": f, "type": "vacuum"}
               for f in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")]
    problem = problem_type(
        mesh=grid,
        num_groups=1,
        groupsets=[groupset],
        xs_map=[{"block_ids": [0], "xs": absorber}],
        point_sources=[PointSource(location=location, strength=[strength])],
        boundary_conditions=bcs,
        options={"verbose_inner_iterations": False},
        sweep_type=get_option("sweep_type", "AAH"),
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    table = solver.ComputeBalanceTable()

    prod_err = abs(table["production_rate"] / strength - 1.0)
    balance = abs(table["absorption_rate"] + table["outflow_rate"] - strength) / strength

    spread = None
    if not rz:
        octants = []
        phi = problem.GetScalarFluxFieldFunction()[0]
        for xr in ((0.0, 1.0), (1.0, 2.0)):
            for yr in ((0.0, 1.0), (1.0, 2.0)):
                for zr in ((0.0, 1.0), (1.0, 2.0)):
                    interp = FieldFunctionInterpolationVolume()
                    interp.SetOperationType("sum")
                    interp.SetLogicalVolume(RPPLogicalVolume(xmin=xr[0], xmax=xr[1],
                                                             ymin=yr[0], ymax=yr[1],
                                                             zmin=zr[0], zmax=zr[1]))
                    interp.AddFieldFunction(phi)
                    interp.Execute()
                    octants.append(interp.GetValue())
        mean = sum(octants) / len(octants)
        spread = (max(octants) - min(octants)) / mean

    if rank == 0:
        print(f"PSV_PROD_ERR {prod_err:.6e}")
        print(f"PSV_BALANCE {balance:.6e}")
        if spread is not None:
            print(f"PSV_OCTANT_SPREAD {spread:.6e}")
