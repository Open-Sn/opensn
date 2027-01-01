#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""A cross section reloaded in place after initialization, and the CSDA charge-deposition fields.

The problem is that of csda_charge_sign.py: five groups, an electron block (groups 0-1), a photon
group (2) and a positron block (groups 3-4), material A (z < 0.5) with stopping power in both
charged blocks and material B with stopping power in the positron block only, a positron source
in group 3 of material B, and reflecting faces. The fixture has no transfers, so the transport
does not depend on the species; only the signs of the charge deposition do (electrons positive,
positrons negative). The problem keeps the MultiGroupXS objects it was given, so a reload of
those objects (LoadFromCEPXS on them) changes its materials in place; the problem's species map
stays as it was resolved.

The fields checked are the three that sign the charge deposition by species:
csda_charge_deposition_term (nodal), csda_charge_deposition_term_cellavg, and
csda_charge_deposition. A field's values are read cell by cell (the volume sum over a logical
volume holding one cell centroid).

Checks (each flag is 1 when the check holds on every rank; every ValueError must also have the
same text on every rank):
  CSDA_RL_SAME_BITWISE: reloading both materials with the same particle order keeps the species,
    and every field is bitwise the field before the reload, cell by cell.
  CSDA_RL_<FIELD>_REFUSED (TERM, TERM_CELLAVG, CHARGE): after reloading both materials with the
    particle order positron, photon, electron, creating the field raises ValueError naming group
    0 and its old and new species (electron, positron).
  CSDA_RL_UPDATE_REFUSED: updating the csda_charge_deposition field created before that reload
    raises ValueError too.
  CSDA_RL_TABLE_REFUSED: so does the balance table.
  CSDA_RL_MIXED_REFUSED: after reloading material A only, so that the materials give group 0
    different species, creating the csda_charge_deposition field raises ValueError naming the
    group.
  CSDA_RL_RESTORED_BITWISE: reloading both materials with the first particle order is accepted,
    and every field is bitwise the first field.
  CSDA_RL_SETXSMAP_SIGN: after the reload to positron, photon, electron, SetXSMap with the same
    objects and a new solve, the problem takes the new species: both terms are minus the first
    terms, and csda_charge_deposition (the imported charge-deposition response, which does not
    depend on the species, plus the cell-averaged term) is the first field less twice the first
    cell-averaged term, cell by cell, within 1e-10 of the largest magnitude of the first field
    (the new solve starts from the old flux, so it agrees to about 1e-13, not bitwise).
"""

import math
import os
import struct
import tempfile

from mpi4py import MPI

from pyopensn.aquad import GLProductQuadrature1DSlab
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
NUM_GROUPS = 5
NUM_CELLS = 16
FIRST_ORDER = ["electron", "photon", "positron"]
SWAPPED_ORDER = ["positron", "photon", "electron"]
FIELDS = {
    "TERM": "csda_charge_deposition_term",
    "TERM_CELLAVG": "csda_charge_deposition_term_cellavg",
    "CHARGE": "csda_charge_deposition",
}


def write_fixture(stopping):
    """Writes the 5-group CEPXS CSDA fixture of csda_charge_sign.py; returns its path on every
    rank. Rank 0 writes it; a failure there, with any partial file removed, is raised on every
    rank, so that no rank waits in the broadcast for a rank that failed."""
    path = None
    error = None
    if comm.rank == 0:
        try:
            with tempfile.NamedTemporaryFile(dir=os.getcwd(), suffix=".bxslib", delete=False) as f:
                path = f.name

                def record(payload):
                    marker = struct.pack("<I", len(payload))
                    f.write(marker + payload + marker)

                table = [0.0] * (11 * NUM_GROUPS)
                for g in range(NUM_GROUPS):
                    table[11 * g + 1] = 0.01          # charge-deposition response
                    table[11 * g + 2] = 0.1           # energy-deposition response
                    table[11 * g + 4] = stopping[g]
                    table[11 * g + 7] = 0.1            # total cross section
                record(b"CSDA CHARGE SIGN REGRESSION")
                record(struct.pack("<8i", NUM_GROUPS, 1, 11, 8, 9, 1, 0, 1))
                record(struct.pack(f"<{NUM_GROUPS + 1}d", 3.0, 2.0, 1.0, 1.0, 2.0, 1.0))
                record(struct.pack(f"<{11 * NUM_GROUPS}d", *table))
        except Exception as exc:  # broadcast below and raised on every rank
            error = f"rank 0 failed to write the CEPXS fixture: {exc!r}"
            if path is not None:
                try:
                    os.remove(path)
                except OSError:
                    pass
            path = None
    path, error = comm.bcast((path, error), root=0)
    if error is not None:
        raise RuntimeError(error)
    return path


both_path = write_fixture([0.8, 0.8, 0.0, 0.8, 0.8])
positron_path = write_fixture([0.0, 0.0, 0.0, 0.8, 0.8])


def load(xs, path, order):
    xs.LoadFromCEPXS(path, material_id=0, csda_format=True, particle_order=order)
    return xs


def load_both(order):
    load(both_blocks, both_path, order)
    load(positron_only, positron_path, order)


def cell_values(ff):
    values = []
    for i in range(NUM_CELLS):
        interp = FieldFunctionInterpolationVolume()
        interp.SetOperationType("sum")
        interp.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True,
                                                 zmin=(i + 0.25) / NUM_CELLS,
                                                 zmax=(i + 0.75) / NUM_CELLS))
        interp.AddFieldFunction(ff)
        interp.Execute()
        values.append(interp.GetValue())
    return values


def fields():
    return {key: cell_values(problem.CreateFieldFunction(key.lower(), name))
            for key, name in FIELDS.items()}


def refused(call, parts):
    """True when `call` raises ValueError on every rank, with one text that contains every part.
    Collective."""
    message = None
    try:
        call()
    except ValueError as error:
        message = str(error)
    messages = comm.allgather(message)
    good = all(m is not None and m == messages[0] and all(p in m for p in parts)
               for m in messages)
    if not good and comm.rank == 0:
        print(f"not refused with {parts} on every rank: {messages}")
    return good


def flag(name, value):
    """Prints 1 when the value is true on every rank. Collective."""
    good = comm.allreduce(bool(value), op=MPI.LAND)
    if comm.rank == 0:
        print(f"CSDA_RL_{name}={int(good)}")


grid = OrthogonalMeshGenerator(node_sets=[[i / NUM_CELLS for i in range(NUM_CELLS + 1)]]).Execute()
grid.SetUniformBlockID(0)
grid.SetBlockIDFromLogicalVolume(
    RPPLogicalVolume(infx=True, infy=True, zmin=0.5, zmax=1.0), 1, True)

both_blocks = load(MultiGroupXS(), both_path, FIRST_ORDER)
positron_only = load(MultiGroupXS(), positron_path, FIRST_ORDER)

problem = DiscreteOrdinatesProblem(
    mesh=grid,
    num_groups=NUM_GROUPS,
    groupsets=[{
        "groups_from_to": (0, NUM_GROUPS - 1),
        "angular_quadrature": GLProductQuadrature1DSlab(n_polar=4, scattering_order=0),
        "inner_linear_method": "petsc_gmres",
        "l_abs_tol": 1e-12,
        "l_max_its": 1000,
    }],
    xs_map=[{"block_ids": [0], "xs": both_blocks}, {"block_ids": [1], "xs": positron_only}],
    volumetric_sources=[VolumetricSource(block_ids=[1], group_strength=[0.0, 0.0, 0.0, 1.0, 0.0])],
    boundary_conditions=[{"name": name, "type": "reflecting"} for name in ("zmin", "zmax")],
    options={"csda_enabled": True},
)
solver = SteadyStateSourceSolver(problem=problem)
solver.Initialize()
solver.Execute()

first = fields()
charge = problem.CreateFieldFunction("charge_before", FIELDS["CHARGE"])

load_both(FIRST_ORDER)
flag("SAME_BITWISE", fields() == first)

load_both(SWAPPED_ORDER)
for key, name in FIELDS.items():
    flag(f"{key}_REFUSED", refused(lambda n=name: problem.CreateFieldFunction("stale", n),
                                   ["group 0", "electron", "positron"]))
flag("UPDATE_REFUSED", refused(charge.Update, ["group 0", "electron", "positron"]))
flag("TABLE_REFUSED", refused(solver.ComputeBalanceTable, ["group 0", "electron", "positron"]))

load_both(FIRST_ORDER)
load(both_blocks, both_path, SWAPPED_ORDER)
flag("MIXED_REFUSED", refused(lambda: problem.CreateFieldFunction("mixed", FIELDS["CHARGE"]),
                              ["group 0"]))

load_both(FIRST_ORDER)
flag("RESTORED_BITWISE", fields() == first)

load_both(SWAPPED_ORDER)
problem.SetXSMap(xs_map=[{"block_ids": [0], "xs": both_blocks},
                         {"block_ids": [1], "xs": positron_only}])
solver.Execute()
after = fields()
# The terms change sign; csda_charge_deposition is the imported charge-deposition response, which
# the species do not change, plus the cell-averaged term.
expected = {
    "TERM": [-v for v in first["TERM"]],
    "TERM_CELLAVG": [-v for v in first["TERM_CELLAVG"]],
    "CHARGE": [c - 2.0 * t for c, t in zip(first["CHARGE"], first["TERM_CELLAVG"])],
}
ok = True
for key in FIELDS:
    scale = max(abs(v) for v in first[key])
    worst = max(abs(a - b) for a, b in zip(after[key], expected[key])) / scale
    # max can pass over a NaN, so every value must be finite.
    finite = all(math.isfinite(v) for v in first[key] + after[key] + expected[key])
    ok = ok and finite and scale > 0.0 and worst <= 1.0e-10
    if comm.rank == 0:
        print(f"after SetXSMap {key}: largest |new - expected| / scale {worst:.3e}, "
              f"scale {scale:.6e}")
flag("SETXSMAP_SIGN", ok)

comm.Barrier()
if comm.rank == 0:
    os.remove(both_path)
    os.remove(positron_path)
