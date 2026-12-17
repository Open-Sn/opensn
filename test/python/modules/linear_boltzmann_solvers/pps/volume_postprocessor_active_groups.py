#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Weight one transported group with a two-group library in a unit slab.

The first group is purely absorbing with sigma_t = sigma_a = 10. The
source and both incident traces give a uniform flux of 2, so the volume
integral of the absorption rate is 20. The unused group has sigma_a = 12.
"""

import os
import sys

from mpi4py import MPI

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.post import VolumePostprocessor
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


if __name__ == "__main__":
    grid = OrthogonalMeshGenerator(node_sets=[[0.0, 0.25, 0.75, 1.0]]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/cmfd_signed_absorber_2g.xs")
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[
            {
                "groups_from_to": (0, 0),
                "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
                "l_abs_tol": 1.0e-12,
            }
        ],
        xs_map=[{"block_ids": [0], "xs": xs}],
        boundary_conditions=[
            {"name": name, "type": "isotropic", "group_strength": [2.0]}
            for name in ("zmin", "zmax")
        ],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[20.0])],
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()

    rates = VolumePostprocessor(problem=problem, value_type="integral", xs_multiplier="sigma_a")
    rates.Execute()
    integral = float(rates.GetValue().sum())

    field = problem.CreateFieldFunction("absorption", "sigma_a")
    tally = FieldFunctionInterpolationVolume()
    tally.SetOperationType("sum")
    tally.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, zmin=0.0, zmax=1.0))
    tally.AddFieldFunction(field)
    tally.Execute()
    field_integral = tally.GetValue()
    if MPI.COMM_WORLD.rank == 0:
        print(f"PP_ACTIVE_ABSORPTION= {integral:.12e}")
        print(f"FIELD_ACTIVE_ABSORPTION= {field_integral:.12e}")
