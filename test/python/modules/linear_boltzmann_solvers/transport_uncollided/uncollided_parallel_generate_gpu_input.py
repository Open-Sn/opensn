#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT
"""Generate the serial input file for the device MPI test."""

# The GPU CBC test on two ranks reads the uncollided flux file that this input writes on one rank.

from pathlib import Path
from runpy import run_path


run_path(str(Path(__file__).with_name("uncollided_parallel_generate.py")),
         init_globals=globals(), run_name="__main__")
