#!/usr/bin/env python3

# The gold integral is the serial host AAH result. The check is that the number of ranks and the
# sweep do not change it.

import importlib
import os
import sys

from mpi4py import MPI

rank = MPI.COMM_WORLD.rank

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../../")))
from pyopensn.aquad import GLCProductQuadrature3DXYZ
from pyopensn.fieldfunc import FieldFunctionInterpolationVolume
from pyopensn.logvol import RPPLogicalVolume
from pyopensn.mesh import ExtruderMeshGenerator, FromFileMeshGenerator
from pyopensn.solver import DiscreteOrdinatesProblem, SteadyStateSourceSolver
from pyopensn.xs import MultiGroupXS

sys.path.append(os.path.dirname(__file__))
run = importlib.import_module("uncollided_parallel_common").run

run(globals(), rank)
