#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Cross-section sensitivities on 3 ranks from adjoint data written on 4 ranks.

fixed_source_2d_repartition_write.py writes the adjoint flux moments and angular fluxes of its model
as sets of 4 files. This test solves the forward problem of the same model on 3 ranks, with a
uniform source q = 1 in the source region, so the sets hold more files than there are ranks: rank 0
reads two files, ranks 1 and 2 one each, and every cell's values must reach the rank that owns it
here. The response is the detector reaction rate Q = int_det sigma_d phi dV.

By forward-adjoint duality, the derivative of Q with respect to the background total cross section
at fixed scattering is dQ/dsigma_t = -int_B int psi^dagger psi dOmega dV, which pairs the forward
angular flux with the adjoint angular flux read from the files, and the derivative with respect to
the background isotropic scattering cross section at fixed sigma_t is
dQ/dsigma_s = int_B phi^dagger phi dV, which pairs the scalar fluxes. B is the background, blocks 0
and 2, which share one material; the detector material is not perturbed.

Each sensitivity is checked against

* central finite differences (Q(x + h) - Q(x - h)) / (2 h) of forward solves with the background
  coefficient perturbed, an independent reference; and
* the same sensitivity with the adjoint solved on these 3 ranks and held in memory, which does not
  read the 4-file sets, so that a value that reaches the wrong cell or node shows up far above the
  solver tolerance.

The solves converge to an absolute residual of 1e-12. The central-difference error is O(h^2): with
the relative step h / x halved from 2e-3 to 1e-4 it falls as h^2, from 1.1e-5 to 2.9e-8 relative
for sigma_t and from 2.8e-6 to 7.1e-9 for scattering, so the solver error is smaller still. With
h / x = 1e-4 the finite-difference tolerance is 1e-6 relative. The file and in-memory
sensitivities differ only by the solver error of two adjoints converged on different partitions,
measured at 2e-13 relative, so their tolerance is 1e-10.
"""

import os
import sys

from mpi4py import MPI

size = MPI.COMM_WORLD.Get_size()
rank = MPI.COMM_WORLD.Get_rank()
barrier = MPI.COMM_WORLD.Barrier

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.aquad import GLCProductQuadrature2DXY
    from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.post import CrossSectionSensitivityPostprocessor
    from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
    from pyopensn.source import VolumetricSource
    from pyopensn.xs import MultiGroupXS


if __name__ == "__main__":
    num_procs = 3
    if size != num_procs:
        sys.exit(f"Incorrect number of processors. Expected {num_procs} processors but got {size}.")

    nodes = [i * 0.5 for i in range(21)]
    grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
    grid.SetOrthogonalBoundaries()
    grid.SetUniformBlockID(0)
    detector_volume = RPPLogicalVolume(xmin=9.0, xmax=10.0, ymin=4.0, ymax=6.0, infz=True)
    source_volume = RPPLogicalVolume(xmin=0.0, xmax=1.0, ymin=4.0, ymax=6.0, infz=True)
    grid.SetBlockIDFromLogicalVolume(detector_volume, 1, True)
    grid.SetBlockIDFromLogicalVolume(source_volume, 2, True)

    sigma_t = 0.3
    sigma_s = 0.15
    detector_sigma = 0.8
    xs_detector = MultiGroupXS()
    xs_detector.CreateSimpleOneGroup(detector_sigma, 0.0)
    source_strength = 1.0
    background_blocks = [0, 2]
    adj_phi_prefix = "XsSensRepartitionAdjPhi_p"
    adj_psi_prefix = "XsSensRepartitionAdjPsi_p"
    num_files = 4
    fwd_phi_prefix = "xs_sens_repartition_fwd_phi_"
    fwd_psi_prefix = "xs_sens_repartition_fwd_psi_"
    # Relative finite-difference step h / x.
    fd_step = 1.0e-4

    def make_problem(background_sigma_t, background_sigma_s):
        xs_background = MultiGroupXS()
        xs_background.CreateSimpleOneGroup(
            background_sigma_t, background_sigma_s / background_sigma_t
        )
        return DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[
                {
                    "groups_from_to": (0, 0),
                    "angular_quadrature": GLCProductQuadrature2DXY(
                        n_polar=4, n_azimuthal=16, scattering_order=0
                    ),
                    "inner_linear_method": "petsc_gmres",
                    "l_abs_tol": 1.0e-12,
                    "l_max_its": 500,
                }
            ],
            xs_map=[
                {"block_ids": background_blocks, "xs": xs_background},
                {"block_ids": [1], "xs": xs_detector},
            ],
            boundary_conditions=[
                {"name": name, "type": "vacuum"} for name in ("xmin", "xmax", "ymin", "ymax")
            ],
            volumetric_sources=[
                VolumetricSource(block_ids=[2], group_strength=[source_strength])
            ],
            options={"save_angular_flux": True},
        )

    def solve(problem):
        solver = SteadyStateSourceSolver(problem=problem)
        solver.Initialize()
        solver.Execute()
        return solver

    def detector_response(problem):
        interpolator = FieldFunctionInterpolationVolume()
        interpolator.SetOperationType("sum")
        interpolator.SetLogicalVolume(detector_volume)
        interpolator.AddFieldFunction(problem.GetScalarFluxFieldFunction()[0])
        interpolator.Execute()
        return detector_sigma * interpolator.GetValue()

    def forward_response(background_sigma_t, background_sigma_s):
        problem = make_problem(background_sigma_t, background_sigma_s)
        solve(problem)
        return detector_response(problem)

    def sensitivity(problem, sensitivity_type, **files):
        options = {}
        if sensitivity_type == "scatter":
            options = {"moment": 0, "from_group": 0, "to_group": 0}
        postprocessor = CrossSectionSensitivityPostprocessor(
            problem=problem,
            block_ids=background_blocks,
            sensitivity_type=sensitivity_type,
            **options,
            **files,
        )
        postprocessor.Execute()
        return postprocessor.GetValue()[0][0]

    # Forward solve; the sensitivities pair its current state with the 4-file adjoint sets.
    problem = make_problem(sigma_t, sigma_s)
    solver = solve(problem)
    response = detector_response(problem)
    file_sigma_t = sensitivity(problem, "sigma_t", adjoint_angular_fluxes=adj_psi_prefix)
    file_scatter = sensitivity(problem, "scatter", adjoint_flux_moments=adj_phi_prefix)

    # The same sensitivities with the adjoint solved here: the forward state is written on these
    # ranks and read back on the same partition, and the adjoint is the problem's current state.
    problem.WriteFluxMoments(fwd_phi_prefix)
    problem.WriteAngularFluxes(fwd_psi_prefix)
    problem.SetAdjoint(True)
    problem.SetVolumetricSources(
        volumetric_sources=[
            VolumetricSource(logical_volume=detector_volume, group_strength=[detector_sigma])
        ]
    )
    solver.Execute()
    memory_sigma_t = sensitivity(problem, "sigma_t", forward_angular_fluxes=fwd_psi_prefix)
    memory_scatter = sensitivity(problem, "scatter", forward_flux_moments=fwd_phi_prefix)

    # Central finite differences of the forward response.
    h_t = fd_step * sigma_t
    fd_sigma_t = (
        forward_response(sigma_t + h_t, sigma_s) - forward_response(sigma_t - h_t, sigma_s)
    ) / (2.0 * h_t)
    h_s = fd_step * sigma_s
    fd_scatter = (
        forward_response(sigma_t, sigma_s + h_s) - forward_response(sigma_t, sigma_s - h_s)
    ) / (2.0 * h_s)

    if rank == 0:
        print(f"Detector response={response:.10e}")
        print(f"sigma_t sensitivity: file={file_sigma_t:.12e} memory={memory_sigma_t:.12e} "
              f"fd={fd_sigma_t:.12e}")
        print(f"scatter sensitivity: file={file_scatter:.12e} memory={memory_scatter:.12e} "
              f"fd={fd_scatter:.12e}")
        print(f"XS_SENS_REPARTITION_SIGMA_T_FD_REL_ERR={abs(file_sigma_t / fd_sigma_t - 1.0):.3e}")
        print(f"XS_SENS_REPARTITION_SCATTER_FD_REL_ERR={abs(file_scatter / fd_scatter - 1.0):.3e}")
        print("XS_SENS_REPARTITION_SIGMA_T_MEMORY_REL_DIFF="
              f"{abs(file_sigma_t / memory_sigma_t - 1.0):.3e}")
        print("XS_SENS_REPARTITION_SCATTER_MEMORY_REL_DIFF="
              f"{abs(file_scatter / memory_scatter - 1.0):.3e}")

    barrier()
    for prefix in (fwd_phi_prefix, fwd_psi_prefix):
        os.remove(f"{prefix}{rank}.h5")
    barrier()
    if rank == 0:
        for prefix in (adj_phi_prefix, adj_psi_prefix):
            for k in range(num_files):
                os.remove(f"{prefix}{k}.h5")
