import sys
import os

from mpi4py import MPI
size = MPI.COMM_WORLD.size
rank = MPI.COMM_WORLD.rank

if "opensn_console" not in globals():
    # Append parent directory to locate the pyopensn modules
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
    from pyopensn.mesh import FromFileMeshGenerator

if __name__ == "__main__":

    # Test Wedge
    meshgen = FromFileMeshGenerator(
        filename="openfoam_meshes/wedge"
    )
    grid = meshgen.Execute()
