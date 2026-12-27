#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Restart data restore the CSDA energy slope and the annihilation source.

One group per species (photon, electron, positron) with total cross section
1/cm, no transfer, and stopping power 1 MeV/cm for either charge. A uniform
positron source in a slab with one reflecting and one vacuum boundary gives a
positron flux and slowing-down current that vary in space, and the positrons
leaving the cutoff source two photons each. A restart written on one partition
is read on another. Without a solve, its volumetric balance terms and its CSDA
field functions over half of the slab, which use the energy slope, must match
an independent solve on the read partition. The boundary rates come from the
last sweep, which restart data do not hold, so they are not compared. The
restarted production must equal the unit positron source plus two photons for
each positron deposited at the cutoff, which holds only with the restored
annihilation source and slope. One across-groupset pass from the restart, with
the photon groupset first, must then reproduce the reference flux: its photon
solve uses only the restored annihilation source at each node. Solves converge
to 1e-12 in GMRES and 1e-10 in the across-groupset iteration, so allow 1e-8
relative.

``sweep_type`` (console argument) selects the sweep, "AAH" by default or "CBC". The claims above
hold for both.
"""

import os
import struct
import tempfile

import numpy as np

from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.context import Log
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import KBAGraphPartitioner, OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
RESTART_STEM = "csda_annihilation_restart/restart"
SWEEP_TYPE = globals().get("sweep_type", "AAH")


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
            record(b"CSDA ANNIHILATION RESTART")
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


def make_mesh(zcut):
    nodes = [i / 8.0 for i in range(9)]
    partitioner = KBAGraphPartitioner(nx=1, ny=1, nz=2, zcuts=[zcut])
    mesh = OrthogonalMeshGenerator(node_sets=[nodes], partitioner=partitioner).Execute()
    mesh.SetUniformBlockID(0)
    return mesh


def make_problem(mesh, xs, options):
    quad = GLProductQuadrature1DSlab(n_polar=4, scattering_order=0)
    return DiscreteOrdinatesProblem(
        mesh=mesh, num_groups=3,
        groupsets=[dict(groups_from_to=pair, angular_quadrature=quad,
                        inner_linear_method="petsc_gmres", l_abs_tol=1e-12)
                   for pair in [(0, 0), (1, 2)]],
        xs_map=[dict(block_ids=[0], xs=xs)],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[0.0, 0.0, 1.0])],
        boundary_conditions=[dict(name="zmin", type="reflecting"),
                             dict(name="zmax", type="vacuum")],
        options=dict(csda_enabled=True, verbose_inner_iterations=False, **options),
        sweep_type=SWEEP_TYPE,
    )


def left_half_integral(problem, name):
    integral = FieldFunctionInterpolationVolume()
    integral.SetOperationType("sum")
    integral.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, zmin=0.0, zmax=0.5))
    integral.AddFieldFunction(problem.CreateFieldFunction(name, name))
    integral.Execute()
    return integral.GetValue()


def summary(problem, solver):
    """Balance entries and field-function integrals."""
    balance = solver.ComputeBalanceTable()
    values = {key: value for key, value in balance.items() if isinstance(value, float)}
    for name in ("csda_energy_deposition", "csda_charge_deposition_term"):
        values[name] = left_half_integral(problem, name)
    return values


def relative_difference(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


if __name__ == "__main__":
    if comm.size != 2:
        raise RuntimeError(f"Expected 2 ranks but got {comm.size}.")
    xs = make_xs()

    # Write the restart on a partition with the cut at z = 0.25.
    writer = make_problem(make_mesh(0.25), xs, dict(restart_writes_enabled=True,
                                                    write_delayed_psi_to_restart=False,
                                                    write_restart_path=RESTART_STEM))
    writer_solver = SteadyStateSourceSolver(problem=writer, ags_tolerance=1e-10)
    writer_solver.Initialize()
    writer_solver.Execute()
    assert writer_solver.IsConverged()

    # An independent solve on a partition with the cut at z = 0.75.
    reference = make_problem(make_mesh(0.75), xs, {})
    reference_solver = SteadyStateSourceSolver(problem=reference, ags_tolerance=1e-10)
    reference_solver.Initialize()
    reference_solver.Execute()
    assert reference_solver.IsConverged()
    expected = summary(reference, reference_solver)
    expected_phi = np.array(reference.GetPhiNewLocal(), copy=True)

    # The restart read on the second partition, without a solve.
    restarted = make_problem(make_mesh(0.75), xs, dict(read_restart_path=RESTART_STEM))
    restarted_solver = SteadyStateSourceSolver(problem=restarted, max_ags_iterations=1,
                                               ags_groupset_order="ascending")
    restarted_solver.Initialize()
    actual = summary(restarted, restarted_solver)

    # One pass from the restart, photons first.
    restarted_solver.Execute()
    actual_phi = np.array(restarted.GetPhiNewLocal(), copy=True)

    # The production includes the annihilation photons besides the unit positron source.
    assert expected["production_rate"] > 1.1, expected
    assert expected.keys() == actual.keys()
    volumetric = [key for key in expected
                  if "flow" not in key and not key.endswith("balance")]
    assert len(volumetric) == 6, volumetric
    errors = [relative_difference(expected[key], actual[key]) for key in volumetric]
    # The slab has unit length and the positron source unit strength.
    errors.append(abs(actual["production_rate"] - 1.0
                      - 2.0 * actual["csda_particle_deposition_rate"]))
    scale = comm.allreduce(float(np.max(np.abs(expected_phi))), op=MPI.MAX)
    errors.append(comm.allreduce(float(np.max(np.abs(expected_phi - actual_phi))),
                                 op=MPI.MAX) / scale)

    comm.Barrier()
    if os.path.exists(f"{RESTART_STEM}{comm.rank}.restart.h5"):
        os.remove(f"{RESTART_STEM}{comm.rank}.restart.h5")
    comm.Barrier()
    if comm.rank == 0:
        os.rmdir(os.path.dirname(RESTART_STEM))
        Log(f"CSDA_RESTART_MAX_ERROR={max(errors):.12e}")
