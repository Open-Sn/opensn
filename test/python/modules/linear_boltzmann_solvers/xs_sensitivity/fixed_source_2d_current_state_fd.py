"""2D fixed-source sensitivities with one term taken from the problem's current state.

CrossSectionSensitivityPostprocessor reads a term that has no file prefix from the problem's
current solution. This test checks that path against the path that reads both terms from files,
and anchors the file path in central finite differences of the forward response.

The model is a three-group fixed-source problem with vacuum boundaries: a group-0 source corner,
a reflector with P1 scattering and downscatter, and an absorber strip that is also the detector.
Group 0 is one groupset and groups 1 and 2 are another, with different product quadratures, so
the angular flux of each groupset has its own size, direction ordering, and group count. The flux
is spatially and angularly nonuniform, so a term read with a wrong cell, node, direction, or group
index changes the result.

The response is R = integral over the detector of the group-2 scalar flux, which is <q^dagger, phi>
with the adjoint source q^dagger = 1 in group 2 on the detector. For each checked coefficient x,
dR/dx from the postprocessor is compared with the central difference
(R(x + h) - R(x - h)) / (2 h). The truncation error is O(h^2) with h = 1e-4 and the solver
tolerances are 1e-13, so the relative agreement is limited to about 1e-7. Without upscatter, R is
linear in the downscatter coefficient, so its central difference is exact up to the solver error.

The sensitivities are computed three ways in one run:

1. both terms from files;
2. the adjoint term from the current adjoint solution, the forward term from a file;
3. the forward term from the current forward solution (solved again), the adjoint term from a file.

Path 2 reads the same values as path 1 and sums them in the same order, so the results agree to
round-off. Path 3 differs from path 1 by the convergence of the second forward solve. Each path
computes sigma_t sensitivities for every group and P0 and P1 downscatter sensitivities over two
logical volumes, so the row, column, groupset, and moment placement are all compared.

A current-state angular-flux term requires `save_angular_flux=True`; without it, Execute raises
ValueError on every rank.

With use_gpus=True the sweeps run on the GPU.
"""

import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank
size = MPI.COMM_WORLD.size
barrier = MPI.COMM_WORLD.Barrier
global_sum = MPI.COMM_WORLD.allreduce

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature2DXY
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import OrthogonalMeshGenerator
from pyopensn.post import CrossSectionSensitivityPostprocessor, VolumePostprocessor
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


PREFIX = "xs_sens_current_state_2d_"
# Coefficients perturbed for the finite differences: sigma_t of the reflector in group 1 and
# the P1 downscatter 0 -> 1 of the reflector.
BASE = {"sigma_t1_refl": 1.2, "sigma_s1_01_refl": 0.08}
# Reflector, source, and absorber data: sigma_t per group and transfer moments
# (moment, from group, to group, value).
MATERIALS = {
    "refl": lambda p: (
        [1.0, p["sigma_t1_refl"], 1.3],
        [
            (0, 0, 0, 0.5),
            (0, 0, 1, 0.3),
            (0, 0, 2, 0.05),
            (0, 1, 1, 0.6),
            (0, 1, 2, 0.2),
            (0, 2, 2, 0.8),
            (1, 0, 0, 0.2),
            (1, 0, 1, p["sigma_s1_01_refl"]),
            (1, 1, 1, 0.2),
            (1, 1, 2, 0.05),
            (1, 2, 2, 0.25),
        ],
    ),
    "src": lambda p: (
        [0.8, 1.0, 1.1],
        [(0, 0, 0, 0.3), (0, 0, 1, 0.2), (0, 1, 1, 0.4), (0, 1, 2, 0.2), (0, 2, 2, 0.5)],
    ),
    "abs": lambda p: (
        [1.5, 2.0, 2.5],
        [(0, 0, 0, 0.4), (0, 0, 1, 0.1), (0, 1, 1, 0.3), (0, 1, 2, 0.1), (0, 2, 2, 0.3)],
    ),
}


def raises_on_all_ranks(action, error_type):
    try:
        action()
        raised = 0
    except error_type:
        raised = 1
    return int(global_sum(raised) == size)


def write_xs(path, sigma_t, transfers):
    with open(path, "w") as f:
        f.write("NUM_GROUPS 3\nNUM_MOMENTS 2\n\nSIGMA_T_BEGIN\n")
        for g, value in enumerate(sigma_t):
            f.write(f"{g} {value!r}\n")
        f.write("SIGMA_T_END\n\nTRANSFER_MOMENTS_BEGIN\n")
        for m, g_from, g_to, value in transfers:
            f.write(f"M_GFROM_GTO_VAL {m} {g_from} {g_to} {value!r}\n")
        f.write("TRANSFER_MOMENTS_END\n")


def load_xs(tag, params):
    files = [f"{PREFIX}{tag}_{name}.xs" for name in MATERIALS]
    if rank == 0:
        for path, make in zip(files, MATERIALS.values()):
            write_xs(path, *make(params))
    barrier()
    xs = []
    for path in files:
        x = MultiGroupXS()
        x.LoadFromOpenSn(path)
        xs.append(x)
    barrier()
    if rank == 0:
        for path in files:
            os.remove(path)
    return xs


def remove_rank_file(prefix):
    try:
        os.remove(prefix + str(rank) + ".h5")
    except FileNotFoundError:
        pass


def max_relative_difference(values, reference):
    """Largest difference over all entries, relative to the largest reference entry."""
    scale = max(abs(v) for row in reference for v in row)
    return max(
        abs(v - r) / scale for row, ref_row in zip(values, reference) for v, r in zip(row, ref_row)
    )


if __name__ == "__main__":
    use_gpus = globals().get("use_gpus", False)

    nodes = [i * 0.5 for i in range(13)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=0.0, xmax=2.0, ymin=0.0, ymax=2.0, infz=True), 1, True
    )
    grid.SetBlockIDFromLogicalVolume(
        RPPLogicalVolume(xmin=4.0, xmax=5.0, ymin=2.0, ymax=5.0, infz=True), 2, True
    )
    quadratures = [
        GLCProductQuadrature2DXY(n_polar=2, n_azimuthal=8, scattering_order=1),
        GLCProductQuadrature2DXY(n_polar=4, n_azimuthal=12, scattering_order=1),
    ]
    boundaries = [{"name": n, "type": "vacuum"} for n in ("xmin", "xmax", "ymin", "ymax")]
    forward_source = VolumetricSource(block_ids=[1], group_strength=[1.0, 0.0, 0.0])
    response_source = VolumetricSource(block_ids=[2], group_strength=[0.0, 0.0, 1.0])

    def make_problem(tag, params, save_angular_flux=True):
        xs = load_xs(tag, params)
        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=3,
            groupsets=[
                {
                    "groups_from_to": groups,
                    "angular_quadrature": quadrature,
                    "inner_linear_method": "petsc_gmres",
                    "l_abs_tol": 1.0e-13,
                    "l_max_its": 500,
                }
                for groups, quadrature in zip([(0, 0), (1, 2)], quadratures)
            ],
            xs_map=[{"block_ids": [i], "xs": xs[i]} for i in range(3)],
            volumetric_sources=[forward_source],
            boundary_conditions=boundaries,
            options={
                "save_angular_flux": save_angular_flux,
                "verbose_inner_iterations": False,
                "verbose_outer_iterations": False,
            },
            **({"use_gpus": True} if use_gpus else {}),
        )

    def make_solver(problem):
        solver = SteadyStateSourceSolver(
            problem=problem, max_ags_iterations=100, ags_tolerance=1.0e-13
        )
        solver.Initialize()
        return solver

    def response(problem):
        detector = VolumePostprocessor(
            problem=problem, value_type="integral", block_ids=[2], group=2
        )
        detector.Execute()
        return float(detector.GetValue()[0][0])

    def perturbed_response(key, delta):
        params = dict(BASE)
        params[key] += delta
        problem = make_problem(f"{key}_{'p' if delta > 0 else 'm'}", params)
        make_solver(problem).Execute()
        return response(problem)

    h = 1.0e-4
    fd = {
        key: (perturbed_response(key, h) - perturbed_response(key, -h)) / (2.0 * h)
        for key in BASE
    }

    # Forward and adjoint solves at the base state.
    problem = make_problem("base", BASE)
    solver = make_solver(problem)
    solver.Execute()
    fwd_psi, fwd_phi = PREFIX + "fwd_psi_", PREFIX + "fwd_phi_"
    problem.WriteAngularFluxes(fwd_psi)
    problem.WriteFluxMoments(fwd_phi)

    problem.SetAdjoint(True)
    problem.SetVolumetricSources(volumetric_sources=[response_source])
    solver.Execute()
    adj_psi, adj_phi = PREFIX + "adj_psi_", PREFIX + "adj_phi_"
    problem.WriteAngularFluxes(adj_psi)
    problem.WriteFluxMoments(adj_phi)

    regions = [
        RPPLogicalVolume(xmin=0.0, xmax=3.0, infy=True, infz=True),
        RPPLogicalVolume(xmin=3.0, xmax=6.0, ymin=0.0, ymax=4.0, infz=True),
    ]
    # Each case: the options and whether it reads angular fluxes (sigma_t) or flux moments.
    cases = {
        "sigma_t_fd": ({"sensitivity_type": "sigma_t", "block_ids": [0], "group": 1}, True),
        "scatter_fd": (
            {
                "sensitivity_type": "scatter",
                "block_ids": [0],
                "moment": 1,
                "from_group": 0,
                "to_group": 1,
            },
            False,
        ),
        "sigma_t_regions": ({"sensitivity_type": "sigma_t", "logical_volumes": regions}, True),
        "scatter_regions": (
            {
                "sensitivity_type": "scatter",
                "logical_volumes": regions,
                "from_group": 0,
                "to_group": 1,
            },
            False,
        ),
    }

    def sensitivities(forward_from_file, adjoint_from_file):
        results = {}
        for name, (options, angular) in cases.items():
            files = {}
            if forward_from_file:
                files["forward_angular_fluxes" if angular else "forward_flux_moments"] = (
                    fwd_psi if angular else fwd_phi
                )
            if adjoint_from_file:
                files["adjoint_angular_fluxes" if angular else "adjoint_flux_moments"] = (
                    adj_psi if angular else adj_phi
                )
            pp = CrossSectionSensitivityPostprocessor(problem=problem, **options, **files)
            pp.Execute()
            results[name] = [[float(v) for v in row] for row in pp.GetValue()]
        return results

    # Paths 1 and 2 with the adjoint solution current, then path 3 with the forward one.
    from_files = sensitivities(True, True)
    adjoint_current = sensitivities(True, False)
    problem.SetAdjoint(False)
    problem.SetVolumetricSources(volumetric_sources=[forward_source])
    solver.Execute()
    forward_current = sensitivities(False, True)

    sigma_t_fd_err = abs(from_files["sigma_t_fd"][0][0] - fd["sigma_t1_refl"]) / abs(
        fd["sigma_t1_refl"]
    )
    scatter_fd_err = abs(from_files["scatter_fd"][0][0] - fd["sigma_s1_01_refl"]) / abs(
        fd["sigma_s1_01_refl"]
    )
    adjoint_current_diff = max(
        max_relative_difference(adjoint_current[name], from_files[name]) for name in cases
    )
    forward_current_diff = max(
        max_relative_difference(forward_current[name], from_files[name]) for name in cases
    )

    # A current-state angular-flux term needs the problem to keep its angular flux.
    unsaved = make_problem("unsaved", BASE, save_angular_flux=False)
    unsaved_pp = CrossSectionSensitivityPostprocessor(
        problem=unsaved, sensitivity_type="sigma_t", adjoint_angular_fluxes=adj_psi
    )
    unsaved_rejected = raises_on_all_ranks(unsaved_pp.Execute, ValueError)

    if rank == 0:
        print(f"XS_SENS_CURRENT_STATE_2D_SIGMA_T_FD_REL_ERR={sigma_t_fd_err:.12e}")
        print(f"XS_SENS_CURRENT_STATE_2D_SCATTER_FD_REL_ERR={scatter_fd_err:.12e}")
        print(f"XS_SENS_CURRENT_STATE_2D_ADJOINT_CURRENT_REL_DIFF={adjoint_current_diff:.12e}")
        print(f"XS_SENS_CURRENT_STATE_2D_FORWARD_CURRENT_REL_DIFF={forward_current_diff:.12e}")
        print(f"XS_SENS_CURRENT_STATE_2D_UNSAVED_PSI_REJECTED={unsaved_rejected}")

    barrier()
    for prefix in (fwd_psi, fwd_phi, adj_psi, adj_phi):
        remove_rank_file(prefix)
