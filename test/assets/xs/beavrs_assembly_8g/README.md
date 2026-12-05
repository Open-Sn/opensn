# 8-group cross sections of the quarter BEAVRS assembly

`mat<N>.xs` are OpenSn cross sections of the materials of `../../mesh/beavrs_assembly`, 8 groups
with P0 and P1 transfer moments, in cm^-1. `collapse.py` writes them from a 361-group P3
OpenMC library of the 3D quarter assembly (`mgxs.h5`, 566.483 K) that internal scripts generated
from the BEAVRS model. There is no formal validation package. `collapse.py` checks the library's
digest. OpenMC tallied that
library in two 1D models: materials 5, 7, 10 and 16 in a pin cell, and 2, 3, 6, 17 and 18 in an
axial slab of the assembly's structures.

The coarse group edges are 0.1, 0.3, 0.625, 1, 4, 5530 and 821000 eV. Every material is
collapsed with the infinite-medium spectrum of the assembly's midplane mixture, so these cross
sections give a realistic structure (thermal upscatter, a heterogeneous lattice, fuel with a
fission spectrum) but not a physical eigenvalue. Use them to compare iterative methods on the
same discretization, not to compare with the benchmark.
