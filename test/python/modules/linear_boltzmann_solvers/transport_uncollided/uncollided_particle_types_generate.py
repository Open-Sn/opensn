#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Generates the uncollided flux files of uncollided_particle_types.py on one rank; the cases are
described in uncollided_particle_types_common.py.

Checks:
  UPT_GENERATED: 1 when every file is written.
"""

import importlib
import os
import sys

sys.path.append(os.path.dirname(__file__))
common = importlib.import_module("uncollided_particle_types_common")

if __name__ == "__main__":
    common.run_generate()
