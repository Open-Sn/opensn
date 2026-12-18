#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Isolate positron cutoff emission in two materials with a shared energy grid.

The first two solves have identical active blocks. The third disables
stopping in the lower positron group only on the left. The last case
splits the left block in two with a gap in stopping power.
For unit source, reflecting faces and zero transfer,
all photon production must equal twice the integral of positron cutoff loss.

In the first positron group, width 1/2 and unit stopping and removal give
slope = -12 phi/7 and edge current = 26 phi/7. Thus the uniform integrated
flux is 7/33 and the low-edge current is 26/33. When the group terminates
on the left half, two photons per positron yield 26/33 photons there.
The 1e-9 tolerance allows for GMRES (1e-12) and AGS (1e-10).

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


def make_xs(stopping):
    path = None
    if comm.rank == 0:
        with tempfile.NamedTemporaryFile(dir=".", suffix=".bxslib", delete=False) as f:
            path = f.name

            def record(payload):
                marker = struct.pack("<I", len(payload))
                f.write(marker + payload + marker)

            # One photon group followed by two or three positron groups.
            edges = [1.25, 0.25, 0.75] + ([0.5] if len(stopping) == 3 else []) + [0.25]
            n = len(edges) - 1
            rows = 8 + n
            table = [0.0] * (rows * n)
            for g, power in enumerate([0.0, *stopping]):
                table[rows * g + 4] = power
                table[rows * g + 7] = 1.0
            record(b"CSDA MATERIAL CUTOFF")
            record(struct.pack("<8i", n, 1, rows, 8, 9, 1, 0, 1))
            record(struct.pack(f"<{n + 1}d", *edges))
            record(struct.pack(f"<{len(table)}d", *table))
    path = comm.bcast(path, root=0)
    xs = MultiGroupXS()
    xs.LoadFromCEPXS(path, material_id=0, csda_format=True,
                     particle_order=["photon", "positron"])
    comm.Barrier()
    if comm.rank == 0:
        os.remove(path)
    return xs


mesh = OrthogonalMeshGenerator(node_sets=[[i / 8 for i in range(9)]]).Execute()
mesh.SetUniformBlockID(0)
mesh.SetBlockIDFromLogicalVolume(
    RPPLogicalVolume(infx=True, infy=True, zmin=0.5, zmax=1.0), 1, True)
quad = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)
errors = []
for left, right in [([1, 1], [1, 1]), ([1, 0], [1, 0]), ([1, 0], [1, 1]),
                    ([1, 0, 1], [1, 1, 1])]:
    n = 1 + len(left)
    # Drive both left-hand cutoffs in the split case.
    strength = [0.0, 1.0, 0.0] if n == 3 else [0.0, 0.5, 0.0, 0.5]
    problem = DiscreteOrdinatesProblem(
        mesh=mesh, num_groups=n,
        groupsets=[dict(groups_from_to=pair, angular_quadrature=quad,
                        inner_linear_method="petsc_gmres", l_abs_tol=1e-12)
                   for pair in [(0, 0), (1, n - 1)]],
        xs_map=[dict(block_ids=[0], xs=make_xs(left)), dict(block_ids=[1], xs=make_xs(right))],
        volumetric_sources=[VolumetricSource(block_ids=[0, 1], group_strength=strength)],
        boundary_conditions=[dict(name=name, type="reflecting") for name in ("zmin", "zmax")],
        **({"use_gpus": True} if globals().get("use_gpus", False) else {}),
        options=dict(csda_enabled=True, verbose_inner_iterations=False),
    )
    solver = SteadyStateSourceSolver(problem=problem, ags_tolerance=1e-10)
    solver.Initialize()
    solver.Execute()
    assert solver.IsConverged()
    balance = solver.ComputeBalanceTable()
    photons = balance["production_rate"] - 1.0
    errors.extend([abs(photons - 2.0 * balance["csda_particle_deposition_rate"]),
                   abs(balance["csda_particle_balance"]), abs(balance["csda_energy_balance"])])
    if left == [1, 0]:
        integral = FieldFunctionInterpolationVolume()
        integral.SetOperationType("sum")
        integral.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, zmin=0.0, zmax=0.5))
        term = problem.CreateFieldFunction("term", "csda_charge_deposition_term")
        integral.AddFieldFunction(term)
        integral.Execute()
        # A deposited positron counts as minus one deposited electron.
        errors.append(abs(-2.0 * integral.GetValue() - 26.0 / 33.0))

assert all(math.isfinite(error) for error in errors)
if comm.rank == 0:
    Log(f"CSDA_MATERIAL_CUTOFF_MAX_ERROR={max(errors):.12e}")
