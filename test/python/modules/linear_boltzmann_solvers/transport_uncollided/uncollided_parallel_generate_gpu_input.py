#!/usr/bin/env python3
"""Generate the serial input file for the device MPI test."""

# This input prepares the mesh for the host AAH reference comparison. Its check records successful
# generation.

from pathlib import Path
from runpy import run_path


run_path(str(Path(__file__).with_name("uncollided_parallel_generate.py")),
         init_globals=globals(), run_name="__main__")
