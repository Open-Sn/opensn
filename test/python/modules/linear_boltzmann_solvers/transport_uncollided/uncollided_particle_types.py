#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""
Balance tables per particle species of problems with an uncollided flux, from the files of
uncollided_particle_types_generate.py; the cases and the checks are described in
uncollided_particle_types_common.py.
"""

import importlib
import os
import sys

sys.path.append(os.path.dirname(__file__))
common = importlib.import_module("uncollided_particle_types_common")

if __name__ == "__main__":
    common.run_balance()
