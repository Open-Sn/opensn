#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Inputs written for earlier consoles check opensn_console, and in the console use the classes that
the console defines in their globals instead of importing them. The console still defines those
names, as the same objects that pyopensn provides, so such inputs still run. With the module, the
input imports them. In both, Vector3 is pyopensn.math.Vector3, Log is pyopensn.context.Log, and
|(3, 4, 0)| = 5 exactly.
"""

import os
import sys

if "opensn_console" not in globals():
    sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../")))
    from pyopensn.math import Vector3
    from pyopensn.context import Log

import pyopensn.context
import pyopensn.math

if __name__ == "__main__":
    print(f"SAME_OBJECT_AS_PYOPENSN={int(Vector3 is pyopensn.math.Vector3)}")
    print(f"LOG_FROM_PYOPENSN={int(Log is pyopensn.context.Log)}")
    print(f"VECTOR_NORM={Vector3(3.0, 4.0, 0.0).Norm()}")
