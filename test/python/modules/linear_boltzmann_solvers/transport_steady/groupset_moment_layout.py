# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check the shared flux-moment layout before constructing groupset sweep data."""

from mpi4py import MPI

if "opensn_console" not in globals():
    from pyopensn.aquad import GLCProductQuadrature3DXYZ
    from pyopensn.mesh import OrthogonalMeshGenerator
    from pyopensn.solver import DiscreteOrdinatesProblem
    from pyopensn.xs import MultiGroupXS


def quadrature(order, method="standard", n_polar=2):
    return GLCProductQuadrature3DXYZ(
        n_polar=n_polar, n_azimuthal=4, scattering_order=order, operator_method=method
    )


def problem(grid, xs, first, second):
    return DiscreteOrdinatesProblem(
        mesh=grid, num_groups=2,
        groupsets=[{"groups_from_to": (g, g), "angular_quadrature": q}
                   for g, q in enumerate((first, second))],
        xs_map=[{"block_ids": [0], "xs": xs}],
    )


if __name__ == "__main__":
    comm = MPI.COMM_WORLD
    grid = OrthogonalMeshGenerator(node_sets=[[0., 1., 2.], [0., 1.], [0., 1.]]).Execute()
    grid.SetUniformBlockID(0)
    xs = MultiGroupXS()
    xs.LoadFromOpenSn("../../../../assets/xs/simple_2g_downscatter_td.cxs")

    # Different numbers of ordinates may produce identical ordered harmonic maps.
    problem(grid, xs, quadrature(1), quadrature(1, n_polar=4))

    for order in (1, 2):
        # At P1 the maps have equal lengths but different order. Only rank 1 has the
        # mismatch. At P2 the maps have different lengths on both ranks.
        method = "galerkin_three" if comm.rank == 1 or order == 2 else "standard"
        try:
            problem(grid, xs, quadrature(order), quadrature(order, method))
        except ValueError as error:
            rejected = "Groupset 1" in str(error) and "ordered spherical harmonics" in str(error)
        else:
            rejected = False
        count = comm.allreduce(int(rejected), op=MPI.SUM)
        if comm.rank == 0:
            print(f"LAYOUT_P{order}_REJECTED_RANKS={count}")
