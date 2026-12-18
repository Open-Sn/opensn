#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""CSDA sweeps on the GPU against the CPU sweeps, in 3D.

A 3D hexahedral mesh holds a source region of the synthetic 3-group electron
CSDA material, a void gap, and a second region of the same material. The xmin
boundary is reflecting and the others are vacuum, so the flux and its energy
slope vary in space and stream through the void, across ranks, and through the
reflecting boundary. The CPU sweep is the reference: the CEPXS benchmarks and
the infinite-medium, void, and balance tests anchor it.

The same problem is solved with the CPU sweeps and with the GPU sweeps, without
and with the fused all-at-once scheduler. Each GPU solve must reproduce the CPU
flux moments at every node, and the conservative energy deposition and charge
deposition, which depend on the energy slope, in each region. Every solve must
also close the CSDA particle and energy balances.

Each solve converges GMRES to 1e-12. The acceptance tolerance of 1e-9 on the
relative differences covers that and the different order of floating-point
operations of the two sweeps. For a zero reference integral in the void,
the same tolerance applies to the absolute difference.
"""

import os
import struct
import tempfile

from mpi4py import MPI

from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS

comm = MPI.COMM_WORLD
NUM_GROUPS = 3
# Regions along x: source material, void gap, second material.
REGIONS = [(0.0, 1.0), (1.0, 1.5), (1.5, 2.5)]


def make_void_xs():
    """Write a CEPXS CSDA fixture with no interactions, shared by ranks and deleted after import."""
    path = None
    if comm.rank == 0:
        with tempfile.NamedTemporaryFile(dir=os.getcwd(), suffix=".bxslib", delete=False) as f:
            path = f.name

            def record(payload):
                marker = struct.pack("<I", len(payload))
                f.write(marker + payload + marker)

            record(b"CSDA GPU PARITY VOID")
            record(struct.pack("<8i", NUM_GROUPS, 1, 11, 8, 9, 1, 0, 1))
            record(struct.pack(f"<{NUM_GROUPS + 1}d", *[float(NUM_GROUPS - i)
                                                        for i in range(NUM_GROUPS + 1)]))
            record(struct.pack(f"<{11 * NUM_GROUPS}d", *([0.0] * (11 * NUM_GROUPS))))
    path = comm.bcast(path, root=0)
    xs = MultiGroupXS()
    xs.LoadFromCEPXS(path, material_id=0, csda_format=True)
    comm.Barrier()
    if comm.rank == 0:
        os.remove(path)
    return xs


def integrate(field, xmin, xmax):
    interp = FieldFunctionInterpolationVolume()
    interp.SetOperationType("sum")
    interp.SetLogicalVolume(RPPLogicalVolume(xmin=xmin, xmax=xmax, infy=True, infz=True))
    interp.AddFieldFunction(field)
    interp.Execute()
    return interp.GetValue()


def solve(grid, material, void, use_gpus=False, fused=False):
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=NUM_GROUPS,
        groupsets=[{
            "groups_from_to": (0, NUM_GROUPS - 1),
            "angular_quadrature": GLCProductQuadrature3DXYZ(
                n_polar=4, n_azimuthal=8, scattering_order=0),
            "inner_linear_method": "petsc_gmres",
            "l_abs_tol": 1e-12,
            "l_max_its": 200,
        }],
        xs_map=[{"block_ids": [0, 2], "xs": material}, {"block_ids": [1], "xs": void}],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0, 0.0, 0.0])],
        boundary_conditions=[{"name": "xmin", "type": "reflecting"}],
        use_gpus=use_gpus,
        options={"csda_enabled": True, "fused_aao_sweep": fused},
    )
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    balance = solver.ComputeBalanceTable()
    energy = problem.CreateFieldFunction("energy", "csda_energy_deposition")
    charge = problem.CreateFieldFunction("charge", "csda_charge_deposition")
    integrals = []
    for xmin, xmax in REGIONS:
        integrals.append(integrate(energy, xmin, xmax))
        integrals.append(integrate(charge, xmin, xmax))
    balances = max(abs(balance["csda_particle_balance"]), abs(balance["csda_energy_balance"]))
    return list(problem.GetPhiNewLocal()), integrals, balances


def relative_difference(values, reference):
    """Largest difference, relative to the largest reference magnitude, over all ranks."""
    assert len(values) == len(reference)
    difference = max((abs(a - b) for a, b in zip(values, reference)), default=0.0)
    scale = max((abs(b) for b in reference), default=0.0)
    difference = comm.allreduce(difference, op=MPI.MAX)
    scale = comm.allreduce(scale, op=MPI.MAX)
    return difference / scale


if __name__ == "__main__":
    nodes_x = [0.25 * i for i in range(11)]
    nodes_yz = [0.25 * i for i in range(5)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes_x, nodes_yz, nodes_yz]).Execute()
    grid.SetUniformBlockID(0)
    for block, (xmin, xmax) in enumerate(REGIONS):
        grid.SetBlockIDFromLogicalVolume(
            RPPLogicalVolume(xmin=xmin, xmax=xmax, infy=True, infz=True), block, True)

    material = MultiGroupXS()
    material.LoadFromCEPXS(
        os.path.abspath(os.path.join(os.path.dirname(__file__),
                                     "../../../../assets/xs/cepxs_synthetic_csda_3g.bxslib")),
        material_id=0, csda_format=True)
    void = make_void_xs()

    phi_cpu, integrals_cpu, balance_cpu = solve(grid, material, void)
    cases = {
        "AAO": {"use_gpus": True},
        "FUSED": {"use_gpus": True, "fused": True},
    }
    for name, problem_options in cases.items():
        phi, integrals, balance = solve(grid, material, void, **problem_options)
        phi_error = relative_difference(phi, phi_cpu)
        integral_error = max(
            abs(a / b - 1.0) if b != 0.0 else abs(a)
            for a, b in zip(integrals, integrals_cpu)
        )
        if comm.rank == 0:
            print(f"CSDA_GPU_PARITY_{name}_PHI_ERROR={phi_error:.6e}")
            print(f"CSDA_GPU_PARITY_{name}_DEPOSITION_ERROR={integral_error:.6e}")
            print(f"CSDA_GPU_PARITY_{name}_BALANCE={balance:.6e}")
    if comm.rank == 0:
        print(f"CSDA_GPU_PARITY_CPU_BALANCE={balance_cpu:.6e}")
    # The comparison is vacuous unless the slope-dependent fields are nonzero downstream.
    if not all(abs(integrals_cpu[i]) > 1e-8 for i in (0, 1, 4, 5)):
        raise RuntimeError(f"CSDA deposition does not reach the second region: {integrals_cpu}")
