#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Check sweep sources against a uniform solution and particle conservation.

For the reflecting cube, an isotropic constant solution has no streaming. We set
q = (T - S - F) phi for known phi. The fission arm has a nonzero F. For the
mixed-boundary cube with an interior point, global balance gives absorption
plus net leakage = volume strength plus point strength.
"""

# The gold is the host AAH result with allow_cycles=True. The uniform solution and zero net
# particle imbalance check the source independently.

import os
import tempfile

import numpy as np

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank


def MPIAllReduce(value, op):
    return MPI.COMM_WORLD.allreduce(value, op={"max": MPI.MAX}[op])


from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.context import Log
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import PointSource, VolumetricSource
from pyopensn.xs import MultiGroupXS


def material(fission):
    sigma_t = np.array([2.0, 3.0, 4.0])
    scattering = np.array([[0.5, 0.125, 0.0625],
                           [0.25, 0.75, 0.25],
                           [0.125, 0.25, 0.5]])
    production = np.zeros_like(scattering)
    if fission:
        production[0, :] = [0.125, 0.25, 0.375]
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        path = os.path.join(tmp, "material.xs")
        with open(path, "w") as output:
            output.write("NUM_GROUPS 3\nNUM_MOMENTS 2\n")
            data = [("SIGMA_T", sigma_t)]
            if fission:
                data += [("SIGMA_F", production[0] / 2),
                         ("NU_PROMPT", [2.0] * 3), ("CHI_PROMPT", [1.0, 0.0, 0.0])]
            for name, values in data:
                output.write(f"{name}_BEGIN\n")
                for g, value in enumerate(values):
                    output.write(f"{g} {value:.17g}\n")
                output.write(f"{name}_END\n")
            output.write("TRANSFER_MOMENTS_BEGIN\n")
            for ell in range(2):
                for g in range(3):
                    for gp in range(3):
                        term = scattering[g, gp] * (0.25 if ell else 1.0)
                        output.write(f"M_GFROM_GTO_VAL {ell} {gp} {g} {term:.17g}\n")
            output.write("TRANSFER_MOMENTS_END\n")
        xs = MultiGroupXS()
        xs.LoadFromOpenSn(path)
    return xs, np.diag(sigma_t) - scattering - production, sigma_t - scattering.sum(axis=0)


if __name__ == "__main__":
    mode = globals().get("case", "volume")
    use_gpu = globals().get("use_gpu", False)
    sweep = globals().get("sweep", "AAH")
    fused = globals().get("fused", False)
    deterministic = globals().get("deterministic", False)
    dump_outflow = globals().get("dump_outflow")

    nodes = [0.0, 0.5, 1.0]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes, nodes]).Execute()
    grid.SetUniformBlockID(0)
    quadrature = GLCProductQuadrature3DXYZ(n_polar=2, n_azimuthal=4, scattering_order=1)
    xs, removal, absorption = material(mode == "fission")
    exact = np.array([1.0, 2.0, 3.0])
    strength = removal @ exact
    volume = VolumetricSource(block_ids=[0], group_strength=strength.tolist())

    if mode == "point":
        point_strength = [0.5, 0.25, 0.125]
        points = [PointSource(location=[0.2, 0.3, 0.4], strength=point_strength)]
        boundaries = [{"name": "xmin", "type": "isotropic", "group_strength": [0.1, 0.2, 0.3]},
                      {"name": "ymin", "type": "reflecting"}]
    else:
        points = []
        boundaries = [{"name": face, "type": "reflecting"}
                      for face in ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")]

    inner_method = "classic_richardson" if mode == "point" else "petsc_gmres"
    problem = DiscreteOrdinatesProblem(
        mesh=grid,
        num_groups=3,
        groupsets=[{"groups_from_to": span, "angular_quadrature": quadrature,
                    "inner_linear_method": inner_method,
                    "l_abs_tol": 1.0e-13, "l_max_its": 250}
                   for span in ((0, 1), (2, 2))],
        xs_map=[{"block_ids": [0], "xs": xs}],
        volumetric_sources=[volume],
        point_sources=points,
        boundary_conditions=boundaries,
        options={"verbose_inner_iterations": False, "verbose_outer_iterations": False,
                 "fused_aao_sweep": fused, "deterministic_sweeps": deterministic,
                 "save_angular_flux": deterministic},
        sweep_type=sweep,
        use_gpus=use_gpu,
    )
    solver = SteadyStateSourceSolver(problem=problem, compute_balance=False,
                                     max_ags_iterations=150, ags_tolerance=1e-12)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("Device source fixture did not converge")
    phi = np.asarray(problem.GetPhiNewLocal()).reshape((-1, quadrature.GetNumMoments(), 3))
    if not np.all(np.isfinite(phi)):
        raise RuntimeError("Nonfinite flux")
    if dump_outflow is not None:
        # In the non-deterministic point case this is the first outflow observation after the
        # two-groupset Richardson solve. These vacuum faces carry positive leakage in all groups.
        faces = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
        leakage = problem.ComputeLeakage(list(faces))
        leakage = np.stack([leakage[face] for face in faces])
        if leakage.shape != (6, 3) or not np.all(np.isfinite(leakage)):
            raise RuntimeError("Invalid boundary leakage")
        if mode == "point" and not np.all(leakage[3:, :] > 0.0):
            raise RuntimeError("Expected positive leakage on the vacuum faces in every group")
    balance = solver.ComputeBalanceTable()
    if dump_outflow is not None:
        gross = np.array([balance["outflow_rate"], balance["inflow_rate"]])
        np.testing.assert_allclose(leakage.sum(), gross[0] - gross[1], atol=2e-11, rtol=2e-10)
        if rank == 0:
            np.save(f"{dump_outflow}.npy", np.concatenate((gross, leakage.ravel())),
                    allow_pickle=False)
    if mode == "point":
        loss = balance["absorption_rate"] + balance["outflow_rate"] - balance["inflow_rate"]
        source = float(strength.sum() + sum(point_strength))
        error = abs(loss - source) / source
    else:
        scalar_error = np.max(np.abs(phi[:, 0, :] - exact), initial=0.0)
        higher_error = np.max(np.abs(phi[:, 1:, :]), initial=0.0)
        absorption_error = abs(balance["absorption_rate"] / float(absorption @ exact) - 1.0)
        error = np.max([scalar_error, higher_error, absorption_error])
    error = MPIAllReduce(float(error) if np.isfinite(error) else np.inf, "max")
    if rank == 0:
        Log(f"DEVICE_SOURCE_REFERENCE_ERROR={error:.17e}")
    # The prescribed fields and global balance have no spatial truncation error.
    # Allow accumulation of the configured inner and outer iteration tolerances.
    if not np.isfinite(error) or error > 2.0e-10:
        raise RuntimeError(f"Device source reference discrepancy: {error:.17e}")
    dump = globals().get("dump")
    if dump is not None:
        np.save(f"{dump}.{rank}.npy", phi, allow_pickle=False)
