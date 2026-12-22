#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""No slowing-down current crosses the boundary between adjacent charged species.

One group per species with width 1 MeV, total cross section 1/cm, no transfer,
and stopping power 1 MeV/cm for either charge. In a reflecting unit slab the
electron source is uniform. Its slope is -3/4 times the group integral in these
units, so the low-edge current is 7/4 times the integral. Particle conservation
then gives phi = 4/11 and F = 7/11. With no pair production the positron and
photon fluxes must vanish. The same solution holds with a groupset boundary
between the charges. Allow 1e-9 absolute for 1e-12 iterative tolerances.

With use_gpus=True the sweeps run on the GPU.
"""

import math
import os
import struct
import tempfile

from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD


def make_xs():
    path = None
    if comm.rank == 0:
        with tempfile.NamedTemporaryFile(dir=".", suffix=".bxslib", delete=False) as f:
            path = f.name

            def record(payload):
                marker = struct.pack("<I", len(payload))
                f.write(marker + payload + marker)

            table = [0.0] * 33
            for g in range(3):
                table[11 * g + 4] = float(g > 0)
                table[11 * g + 7] = 1.0
            record(b"CSDA ADJACENT SPECIES")
            record(struct.pack("<8i", 3, 1, 11, 8, 9, 1, 0, 1))
            record(struct.pack("<4d", 1.25, 0.25, 0.25, 0.25))
            record(struct.pack("<33d", *table))
    path = comm.bcast(path, root=0)
    xs = MultiGroupXS()
    xs.LoadFromCEPXS(path, material_id=0, csda_format=True,
                     particle_order=["photon", "electron", "positron"])
    comm.Barrier()
    if comm.rank == 0:
        os.remove(path)
    return xs


def integrate(field):
    integral = FieldFunctionInterpolationVolume()
    integral.SetOperationType("sum")
    integral.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, infz=True))
    integral.AddFieldFunction(field)
    integral.Execute()
    return integral.GetValue()


xs = make_xs()
mesh = OrthogonalMeshGenerator(node_sets=[[0.0, 0.25, 0.5, 0.75, 1.0]]).Execute()
mesh.SetUniformBlockID(0)
quad = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)
errors = []
for ranges, dsa in [([(0, 2)], False), ([(0, 2)], True), ([(0, 1), (2, 2)], False)]:
    problem = DiscreteOrdinatesProblem(
        mesh=mesh, num_groups=3,
        groupsets=[dict(groups_from_to=pair, angular_quadrature=quad,
                        inner_linear_method="petsc_gmres", l_abs_tol=1e-12,
                        apply_wgdsa=dsa, wgdsa_l_abs_tol=1e-12) for pair in ranges],
        xs_map=[dict(block_ids=[0], xs=xs)],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[0.0, 1.0, 0.0])],
        boundary_conditions=[dict(name=name, type="reflecting") for name in ("zmin", "zmax")],
        **({"use_gpus": True} if globals().get("use_gpus", False) else {}),
        options=dict(csda_enabled=True),
    )
    solver = SteadyStateSourceSolver(problem=problem, ags_tolerance=1e-10)
    solver.Initialize()
    solver.Execute()
    assert solver.IsConverged()
    balance = solver.ComputeBalanceTable()
    term = problem.CreateFieldFunction("terminal", "csda_charge_deposition_term_cellavg")
    actual = [integrate(field) for field in problem.GetScalarFluxFieldFunction()]
    actual += [integrate(term), balance["csda_particle_deposition_rate"],
               balance["csda_particle_balance"], balance["csda_energy_balance"]]
    expected = [0.0, 4 / 11, 0.0, 7 / 11, 7 / 11, 0.0, 0.0]
    assert len(actual) == len(expected)
    for value, exact in zip(actual, expected):
        assert math.isfinite(value) and abs(value - exact) < 1e-9, (ranges, dsa, actual)
        errors.append(abs(value - exact))

if comm.rank == 0:
    Log(f"CSDA_ADJACENT_MAX_ERROR={max(errors):.12e}")
