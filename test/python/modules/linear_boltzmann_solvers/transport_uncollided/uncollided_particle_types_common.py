# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Uncollided source and outflow per particle species: the cases, the generation of their uncollided
flux files and the checks of the balance tables of the collided problems that read them, shared
by uncollided_particle_types_generate.py and uncollided_particle_types.py.

Data H2: group 0 a neutron group (sigma_t = 1, self-scatter 0.5), group 1 a photon group
(sigma_t = 0.1, self-scatter 0.02), fed by the neutron-to-photon transfer 0 -> 1 of 0.3, declared
in PARTICLE_TYPES; the absorption (0.5, 0.08) is left to the same-species inference. Mesh: the
extruded prism mesh of uncollided_3d_multigroup_analytic.py (triangle_mesh2x2.obj, z in [0, 2]),
here with 4 layers, vacuum boundaries unless named.

uncollided_particle_types_generate.py (one rank) writes the uncollided flux files of the cases
below with the H2 data, and, for every group of a case with a nonzero strength, a one-group file
with that group's total cross section and strengths. Uncollided groups do not couple, so the
outflow of a one-group file is the outflow of its group in the two-group file. Cases (point
sources as (location, strengths (neutron, photon)); near-source region a box of half width 0.15
around each source unless named):
  FN  forward, A (1, 0): a source in the neutron group only.
  FB  forward, A (1, 0.35) and B (0.5, 0.75).
  FS  forward, T (1, 0.35) on the top face z = 2 with exact near-source leakage, the
      near-source region the top layer from T to the face x = 1, so the near-source leakage
      through that face and the half of the strength that leaves directly are part of the
      outflow.
  FR  forward, A (1, 0.35), xmin reflecting, so the outflow includes the projected reflected
      image (generated with OPENSN_NUM_THREADS from tests.json). The image of each group is
      projected with that group's cross section, so the one-group files also check that the
      image's outflow is booked to its own group.
  AN  adjoint, A (1, 0): an adjoint source in the neutron group only.
  AB  adjoint, A (0.4, 1).
  FO  forward, A (1, 2^-53) and B (0.5, 2^-53); no one-group files.
A = (0.11, -0.23, 1.07), B = (-0.322228, 0.183878, 0.87), T = (0.11, -0.23, 2).

uncollided_particle_types.py (any number of ranks) solves the H2 problem of every case with its
file and checks the balance table; the one-group files are read by one-group problems for their
uncollided_outflow_rate. Checks, over the cases (FO only its own check):
  UPT_SPECIES_LAYOUT: 1 when every table has the species (neutron, photon) in that order, each
    with exactly the keys absorption_rate, production_rate, inflow_rate, outflow_rate,
    uncollided_outflow_rate, cross_species_transfer_rate, balance, and the total keeps its keys.
  UPT_PRODUCTION_MAX_ERR: the largest error of a species' production against the sum of the
    strengths of its group over the point sources (relative; absolute where that sum is zero):
    without volumetric sources the production is the uncollided source alone.
  UPT_UNCOLLIDED_OUTFLOW_MAX_ERR: the largest error of a species' uncollided_outflow_rate against
    the uncollided_outflow_rate of the one-group file of its group (relative; absolute against 0
    where the group has no strength).
  UPT_UNCOLLIDED_SUM_MAX_ERR: |sum_s uncollided_outflow_rate_s / uncollided_outflow_rate - 1|.
  UPT_NET_OUTFLOW_MAX_ERR: the largest relative error of outflow_s - inflow_s against the net
    collided leakage of the species' groups (ComputeLeakage over every boundary) plus its
    uncollided_outflow_rate.
  UPT_INTEGRAL_MAX_ERR: the largest relative error of a species' absorption against
    sigma_a,g Phi_g and of the receiving species' transfer against 0.3 Phi of the sending group
    (field-function integrals of the total flux); |transfer| of the other species.
  UPT_CLOSURE_RATIO_MAX: the largest over cases and species of |balance_s| / gain_s divided by
    max(1e-8, 10 |balance| / gain) of the same run, gain_s = production_s + inflow_s +
    |transfer_s| and gain = production + inflow; a species with every rate zero (the photon of
    AN, which no adjoint source reaches) is left out.
  UPT_ZERO_SPECIES_MAX_ABS: the largest |rate| of the photon of AN.
  UPT_IDENTITY_MAX: the largest error of the identities between species and total tables: the
    sums of the species' production, inflow, outflow and uncollided outflow against the totals
    and the species' absorption less their transfers against the total absorption (relative),
    and the sum of the balances against the total balance over (production + inflow).
  UPT_FO_SCALAR_EXACT: 1 when the total production of FO is exactly the strengths summed by
    group, in group order, as the file's production attribute holds them: the writer derives its
    totals as the sums of its rates by group, the order in which a reader of the file checks
    them, so the total is (1.0 + 0.5) + (2^-53 + 2^-53) = 1.5 + 2^-52, whereas the strengths
    summed in point-source order, 1.0 + 2^-53 + 0.5 + 2^-53, would round to 1.5 at every step;
    and the species' production are exactly 1.5 and 2^-52.
FN logs its tables (compute_balance=True); the log checks read the "of which uncollided" lines
of the species blocks.
"""

import math
import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator
from pyopensn.solver import (
    DiscreteOrdinatesProblem,
    SteadyStateSourceSolver,
    UncollidedProblem,
    UncollidedSolver,
)
from pyopensn.source import PointSource
from pyopensn.xs import MultiGroupXS


SIGMA_T = (1.0, 0.1)
SIGMA_A = (0.5, 0.08)
TRANSFER = 0.3
H2_TEXT = """NUM_GROUPS 2
NUM_MOMENTS 1
PARTICLE_TYPES_BEGIN
0 neutron
1 photon
PARTICLE_TYPES_END
SIGMA_T_BEGIN
0 1.0
1 0.1
SIGMA_T_END
TRANSFER_MOMENTS_BEGIN
M_GFROM_GTO_VAL 0 0 0 0.5
M_GFROM_GTO_VAL 0 0 1 0.3
M_GFROM_GTO_VAL 0 1 1 0.02
TRANSFER_MOMENTS_END
"""

A = (0.11, -0.23, 1.07)
B = (-0.322228, 0.183878, 0.87)
T = (0.11, -0.23, 2.0)
TINY = 2.0**-53
LAYERS = 4

# name: (adjoint, point sources, source on the boundary, reflecting, one-group files)
CASES = {
    "FN": (False, [(A, (1.0, 0.0))], False, False, True),
    "FB": (False, [(A, (1.0, 0.35)), (B, (0.5, 0.75))], False, False, True),
    "FS": (False, [(T, (1.0, 0.35))], True, False, True),
    "FR": (False, [(A, (1.0, 0.35))], False, True, True),
    "AN": (True, [(A, (1.0, 0.0))], False, False, True),
    "AB": (True, [(A, (0.4, 1.0))], False, False, True),
    "FO": (False, [(A, (1.0, TINY)), (B, (0.5, TINY))], False, False, False),
}

SPECIES = ["neutron", "photon"]
SPECIES_KEYS = {"absorption_rate", "production_rate", "inflow_rate", "outflow_rate",
                "uncollided_outflow_rate", "cross_species_transfer_rate", "balance"}
TOTAL_KEYS = {"absorption_rate", "production_rate", "inflow_rate", "outflow_rate",
              "uncollided_outflow_rate", "balance", "species"}
REFLECTING = [{"name": "xmin", "type": "reflecting"}]


def file_name(case, group=None):
    suffix = "" if group is None else f"_g{group}"
    return f"uncollided_particle_types_{case}{suffix}.h5"


_GRID = []


def mesh():
    """The mesh, built once and shared by every problem of the run."""
    if not _GRID:
        path = os.path.abspath(os.path.join(os.path.dirname(__file__),
                                            "../../../../assets/mesh/triangle_mesh2x2.obj"))
        grid = ExtruderMeshGenerator(
            inputs=[FromFileMeshGenerator(filename=path)],
            layers=[{"z": 2.0, "n": LAYERS}],
        ).Execute()
        grid.SetUniformBlockID(0)
        grid.SetOrthogonalBoundaries()
        _GRID.append(grid)
    return _GRID[0]


def h2_xs():
    # Each rank reads its own copy of the file.
    path = f"uncollided_particle_types_h2_r{rank}.xs"
    with open(path, "w") as f:
        f.write(H2_TEXT)
    xs = MultiGroupXS()
    try:
        xs.LoadFromOpenSn(path)
    finally:
        os.remove(path)
    return xs


def one_group_xs(group):
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(sigma_t=SIGMA_T[group], c=0.0)
    return xs


def near_region(location, boundary):
    """A box of half width 0.15 around the source. For the source on the top face, the top layer
    from the source to the face x = 1, so that near-source cells have outgoing faces on the
    boundary (the faces in the plane of the source carry no current)."""
    if boundary:
        return RPPLogicalVolume(xmin=location[0] - 0.15, xmax=1.01,
                                ymin=location[1] - 0.3, ymax=location[1] + 0.3,
                                zmin=2.0 - 2.0 / LAYERS - 0.01, zmax=2.01)
    return RPPLogicalVolume(
        xmin=location[0] - 0.15, xmax=location[0] + 0.15,
        ymin=location[1] - 0.15, ymax=location[1] + 0.15,
        zmin=location[2] - 0.15, zmax=location[2] + 0.15,
    )


def generate(case, group=None):
    adjoint, sources, boundary, reflecting, _ = CASES[case]
    if group is None:
        xs, num_groups, strengths = h2_xs(), 2, [s for _, s in sources]
    else:
        xs, num_groups, strengths = one_group_xs(group), 1, [[s[group]] for _, s in sources]
    name = file_name(case, group)
    if os.path.exists(name):
        os.remove(name)
    params = {
        "mesh": mesh(),
        "num_groups": num_groups,
        "groupsets": [{"groups_from_to": [0, num_groups - 1]}],
        "xs_map": [{"block_ids": [0], "xs": xs}],
        "point_sources": [PointSource(location=list(loc), strength=list(s))
                          for (loc, _), s in zip(sources, strengths)],
        "near_source": [near_region(loc, boundary) for loc, _ in sources],
        "scattering_order": 0,
        "options": {"adjoint": adjoint},
    }
    if boundary:
        params["exact_near_source_leakage"] = True
    if reflecting:
        params["boundary_conditions"] = REFLECTING
    solver = UncollidedSolver(problem=UncollidedProblem(**params), file_name=name)
    solver.Initialize()
    solver.Execute()


def collided(case, group=None, log_balance=False):
    """Solves the problem of a file and returns the balance table with the problem."""
    adjoint, _, _, reflecting, _ = CASES[case]
    if group is None:
        xs, num_groups = h2_xs(), 2
    else:
        xs, num_groups = one_group_xs(group), 1
    params = {
        "mesh": mesh(),
        "num_groups": num_groups,
        "groupsets": [
            {
                "groups_from_to": [0, num_groups - 1],
                "angular_quadrature": GLCProductQuadrature3DXYZ(
                    n_polar=4, n_azimuthal=12, scattering_order=0),
                "inner_linear_method": "petsc_gmres",
                "l_abs_tol": 1.0e-12,
                "l_max_its": 300,
            }
        ],
        "xs_map": [{"block_ids": [0], "xs": xs}],
        "uncollided_flux": file_name(case, group),
        "options": {
            "adjoint": adjoint,
            "save_angular_flux": True,
            "verbose_inner_iterations": False,
            "verbose_outer_iterations": False,
        },
    }
    if reflecting:
        params["boundary_conditions"] = REFLECTING
    problem = DiscreteOrdinatesProblem(**params)
    solver = SteadyStateSourceSolver(problem=problem, compute_balance=log_balance)
    solver.Initialize()
    solver.Execute()
    return solver.ComputeBalanceTable(), problem


def flux_integrals(problem):
    phi = problem.GetScalarFluxFieldFunction(only_scalar_flux=True)
    values = []
    for g in range(2):
        ffi = FieldFunctionInterpolationVolume()
        ffi.SetOperationType("sum")
        ffi.SetLogicalVolume(RPPLogicalVolume(infx=True, infy=True, infz=True))
        ffi.AddFieldFunction(phi[g])
        ffi.Execute()
        values.append(ffi.GetValue())
    return values


def net_leakage(problem):
    leakage = problem.ComputeLeakage([])
    return [float(sum(values[g] for values in leakage.values())) for g in range(2)]


def err(value, ref):
    """Relative error where ref is nonzero, absolute error where it is zero; NaN gives inf."""
    d = abs(value - ref) / abs(ref) if ref != 0.0 else abs(value)
    return d if math.isfinite(d) else math.inf


def worst(values):
    return max(v if math.isfinite(v) else math.inf for v in values)


def layout(table):
    species = table.get("species")
    if set(table) != TOTAL_KEYS or not isinstance(species, dict) or list(species) != SPECIES:
        return False
    return all(set(t) == SPECIES_KEYS for t in species.values())


def check(case, table, problem, references):
    """The errors of a case, by check name."""
    adjoint, sources, _, _, _ = CASES[case]
    species = table["species"]
    rows = [species[name] for name in SPECIES]
    strengths = [math.fsum(s[g] for _, s in sources) for g in range(2)]
    phi = flux_integrals(problem)
    leak = net_leakage(problem)
    receiving, sending = (0, 1) if adjoint else (1, 0)
    result = {
        "PRODUCTION_MAX_ERR": worst(err(t["production_rate"], strengths[g])
                                    for g, t in enumerate(rows)),
        "UNCOLLIDED_SUM_MAX_ERR": err(sum(t["uncollided_outflow_rate"] for t in rows),
                                      table["uncollided_outflow_rate"]),
        "INTEGRAL_MAX_ERR": worst(
            [err(t["absorption_rate"], SIGMA_A[g] * phi[g]) for g, t in enumerate(rows)
             if phi[g] != 0.0]
            + [err(rows[receiving]["cross_species_transfer_rate"], TRANSFER * phi[sending]),
               abs(rows[sending]["cross_species_transfer_rate"])]),
        "IDENTITY_MAX": worst([
            err(sum(t["production_rate"] for t in rows), table["production_rate"]),
            err(sum(t["inflow_rate"] for t in rows), table["inflow_rate"]),
            err(sum(t["outflow_rate"] for t in rows), table["outflow_rate"]),
            err(sum(t["uncollided_outflow_rate"] for t in rows), table["uncollided_outflow_rate"]),
            err(sum(t["absorption_rate"] for t in rows)
                - sum(t["cross_species_transfer_rate"] for t in rows), table["absorption_rate"]),
            abs(sum(t["balance"] for t in rows) - table["balance"])
            / (table["production_rate"] + table["inflow_rate"]),
        ]),
    }
    if references is not None:
        result["UNCOLLIDED_OUTFLOW_MAX_ERR"] = worst(
            err(t["uncollided_outflow_rate"], references[g]) for g, t in enumerate(rows))
    net = []
    for g, t in enumerate(rows):
        reference = leak[g] + t["uncollided_outflow_rate"]
        if reference != 0.0 or t["outflow_rate"] != 0.0:
            net.append(err(t["outflow_rate"] - t["inflow_rate"], reference))
    result["NET_OUTFLOW_MAX_ERR"] = worst(net)
    bound = max(1.0e-8, 10.0 * abs(table["balance"])
                / (table["production_rate"] + table["inflow_rate"]))
    ratios, zero = [], 0.0
    for t in rows:
        gain = t["production_rate"] + t["inflow_rate"] + abs(t["cross_species_transfer_rate"])
        if gain == 0.0:
            zero = max([zero] + [abs(v) for v in t.values()])
        else:
            ratios.append(abs(t["balance"]) / gain / bound)
    result["CLOSURE_RATIO_MAX"] = worst(ratios)
    result["ZERO_SPECIES_MAX_ABS"] = zero
    return result


def run_generate():
    if size != 1:
        sys.exit(f"Expected one process, got {size}.")
    for case, (_, sources, _, _, one_group) in CASES.items():
        generate(case)
        if one_group:
            for g in range(2):
                if any(s[g] != 0.0 for _, s in sources):
                    generate(case, g)
    print("UPT_GENERATED=1")


def run_balance():
    errors = {}
    per_case = {}
    layout_ok = True
    zero_species = 0.0
    tables = {}
    for case, (_, sources, _, _, one_group) in CASES.items():
        table, problem = collided(case, log_balance=(case == "FN"))
        tables[case] = table
        layout_ok = layout_ok and layout(table)
        references = None
        if one_group:
            references = []
            for g in range(2):
                if any(s[g] != 0.0 for _, s in sources):
                    references.append(collided(case, g)[0]["uncollided_outflow_rate"])
                else:
                    references.append(0.0)
        result = check(case, table, problem, references)
        per_case[case] = result
        if case == "AN":
            zero_species = result["ZERO_SPECIES_MAX_ABS"]
        elif result["ZERO_SPECIES_MAX_ABS"] != 0.0:
            result["CLOSURE_RATIO_MAX"] = math.inf
        for key, value in result.items():
            if key != "ZERO_SPECIES_MAX_ABS":
                errors.setdefault(key, []).append(value)
    # A species without any rate is expected only for the photon of AN.
    an_photon = tables["AN"]["species"]["photon"]
    if any(v != 0.0 for v in an_photon.values()):
        zero_species = max(zero_species, max(abs(v) for v in an_photon.values()))

    fo = tables["FO"]
    by_group = [0.0, 0.0]
    for _, s in CASES["FO"][1]:
        for g, value in enumerate(s):
            by_group[g] += value
    in_group_order = 0.0
    for value in by_group:
        in_group_order += value
    fo_species = fo["species"]
    fo_exact = (in_group_order == 1.5 + 2.0**-52 and fo["production_rate"] == in_group_order
                and fo_species["neutron"]["production_rate"] == 1.5
                and fo_species["photon"]["production_rate"] == 2.0**-52)

    if rank == 0:
        for case, table in tables.items():
            print(f"UPT_TABLE {case} {table!r}")
        for case, result in per_case.items():
            print(f"UPT_CASE {case} " + " ".join(f"{k}={v:.6e}" for k, v in result.items()))
        print(f"UPT_SPECIES_LAYOUT={int(layout_ok)}")
        for key, values in errors.items():
            print(f"UPT_{key}={worst(values):.6e}")
        print(f"UPT_ZERO_SPECIES_MAX_ABS={zero_species:.6e}")
        print(f"UPT_FO_SCALAR_EXACT={int(fo_exact)}")
        sys.stdout.flush()
