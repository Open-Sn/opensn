# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""RZ reflection follows the actual face location, including after a rejected change."""

from mpi4py import MPI

from pyopensn.aquad import GLCProductQuadrature2DRZ
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import FromFileMeshGenerator, KBAGraphPartitioner, OrthogonalMeshGenerator
from pyopensn.solver import DiscreteOrdinatesCurvilinearProblem, SteadyStateSourceSolver
from pyopensn.source import VolumetricSource
from pyopensn.xs import MultiGroupXS


def check(grid, lower, hollow):
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.CreateSimpleOneGroup(1.0, 0.0)
    quad = GLCProductQuadrature2DRZ(n_polar=4, n_azimuthal=8, scattering_order=0)
    problem = DiscreteOrdinatesCurvilinearProblem(
        mesh=grid,
        num_groups=1,
        groupsets=[dict(groups_from_to=(0, 0), angular_quadrature=quad,
                        inner_linear_method="petsc_gmres", l_abs_tol=1.0e-12)],
        xs_map=[dict(block_ids=[0], xs=xs)],
        volumetric_sources=[VolumetricSource(block_ids=[0], group_strength=[1.0])],
        boundary_conditions=[
            dict(name=lower, type="reflecting"),
            dict(name="zmax", type="reflecting"),
            dict(name="rmax", type="isotropic", group_strength=[1.0]),
            dict(name="rmin", type="isotropic", group_strength=[1.0]) if hollow
            else dict(name="rmin", type="reflecting"),
        ],
    )

    # The radial partition gives each radial boundary to only one rank.
    for face in (["rmin", "rmax"] if hollow else ["rmax"]):
        message = ""
        try:
            problem.SetBoundaryOptions(boundary_conditions=[dict(name=face, type="reflecting")])
        except ValueError as exc:
            message = str(exc)
        messages = MPI.COMM_WORLD.allgather(message)
        if len(set(messages)) != 1 or f"Reflecting boundary on {face}" not in message:
            raise RuntimeError(f"Expected a collective rejection on {face}, got {messages}")

    # The original boundaries must still produce the uniform solution.
    solver = SteadyStateSourceSolver(problem=problem)
    solver.Initialize()
    solver.Execute()
    if not solver.IsConverged():
        raise RuntimeError("Uniform RZ solve failed to converge")
    error = max(abs(v - 1.0) for v in problem.GetPhiNewLocal())
    return MPI.COMM_WORLD.allreduce(error, op=MPI.MAX)


if __name__ == "__main__":
    partitioner = KBAGraphPartitioner(nx=2, xcuts=[0.625])
    annulus = FromFileMeshGenerator(
        filename="../../../../assets/mesh/rz_annulus_single.msh",
        coord_sys="cylindrical",
        partitioner=partitioner,
    ).Execute()
    # A file mesh can give its lower constant-z cap any name.
    cap = RPPLogicalVolume(infx=True, ymin=-1.0e-8, ymax=1.0e-8, infz=True)
    annulus.SetBoundaryIDFromLogicalVolume(cap, "xmax")
    hollow_error = check(annulus, "xmax", True)

    solid = OrthogonalMeshGenerator(
        node_sets=[[0.0, 0.625, 1.0], [0.0, 1.0, 2.0]],
        coord_sys="cylindrical",
        partitioner=partitioner,
    ).Execute()
    solid_error = check(solid, "zmin", False)
    if MPI.COMM_WORLD.rank == 0:
        print(f"RZ-reflection-error= {max(solid_error, hollow_error):.12e}")
