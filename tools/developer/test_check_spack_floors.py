#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Tests for check-spack-floors.py. Each test runs the check on a small recipe and floors file of
its own, so the tests do not change when the real floors do.

    python3 tools/developer/test_check_spack_floors.py
"""

import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

CHECK = Path(__file__).with_name("check-spack-floors.py")

FLOORS = """\
set(OPENSN_MIN_MPICPP_LITE_VERSION 3.1.0)
set(OPENSN_MIN_BOOST_VERSION 1.86)
set(OPENSN_MIN_PETSC_VERSION 3.23)
set(OPENSN_MIN_HDF5_VERSION 1.14)
set(OPENSN_MIN_VTK_VERSION 9.3)
set(OPENSN_MIN_CALIPER_VERSION 2.11)
set(OPENSN_MIN_CUDA_VERSION 12.0)
set(OPENSN_MIN_PYTHON_VERSION 3.9)
"""

RECIPE = """\
from spack.package import *


class Opensn(CMakePackage):
    depends_on("mpicpp-lite@3.1.0:")
    depends_on("boost@1.86:")
    depends_on("hdf5@1.14:+hl+mpi")
    depends_on("vtk@9.3:+mpi io=exodusii")
    depends_on("caliper@2.13:+mpi")
    depends_on(
        "petsc@3.24.1:+mpi+hypre"
    )
    depends_on("cuda@12:", when="+cuda")
    depends_on("python@3.9:", when="+python")
"""


def check(recipe=RECIPE, floors=FLOORS):
    """Run the check in a scratch tree holding the given recipe and floors file."""
    with tempfile.TemporaryDirectory() as root:
        root = Path(root)
        files = {
            "cmake/OpenSnDependencyVersions.cmake": floors,
            "distribution/spack/packages/opensn/package.py": recipe,
        }
        for path, text in files.items():
            (root / path).parent.mkdir(parents=True)
            (root / path).write_text(text)
        (root / "tools/developer").mkdir(parents=True)
        script = shutil.copy(CHECK, root / "tools/developer")
        return subprocess.run([sys.executable, script], capture_output=True, text=True)


def replace(old, new):
    assert RECIPE.count(old) == 1, old
    return RECIPE.replace(old, new)


class CheckSpackFloorsTest(unittest.TestCase):
    def assert_passes(self, recipe):
        result = check(recipe)
        self.assertEqual(result.returncode, 0, result.stderr)

    def assert_fails(self, recipe, message):
        result = check(recipe)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn(message, result.stderr)

    def test_recipe_at_the_floors_passes(self):
        self.assert_passes(RECIPE)

    def test_declarations_that_keep_the_floor_pass(self):
        for line in [
            '    depends_on("petsc@3.25:+cuda", when="+cuda")',
            '    # depends_on("boost@1.80:")',
            "    depends_on('boost@1.86:+python')",
            '    depends_on("boost@1.86:1.90", when="+cuda")',
            '    depends_on("vtk@9.3:+mpi io=exodusii,netcdf", when="+cuda")',
            '    depends_on("boost-python")',
            '    depends_on("py-petsc4py", when="+python")',
            '    """depends_on("boost@1.0:") is not a call."""',
        ]:
            with self.subTest(line=line):
                self.assert_passes(RECIPE + line + "\n")

    def test_lower_floor_fails(self):
        self.assert_fails(replace('"boost@1.86:"', '"boost@1.85:"'), "Spack accepts boost@1.85")
        self.assert_fails(replace('"petsc@3.24.1:', '"petsc@3.16:'), "Spack accepts petsc@3.16")

    def test_lower_floor_fails_however_the_call_is_written(self):
        for lines in [
            '    depends_on("boost@1.85:+python", when="+python")',
            "    depends_on('boost@1.85:', when='+python')",
            '    depends_on (r"boost@1.85:", when="+cuda")',
            '    depends_on("hip"); depends_on("boost@1.85:")',
            '    if True: depends_on("boost@1.85:")',
            '    depends_on \\\n        ("boost@1.85:", when="+python")',
            '    spack.package.depends_on("boost@1.85:", when="+python")',
            '    with when("+python"):\n        depends_on("boost@1.85:")',
            '    depends_on(spec="boost@1.85:", when="+python")',
            '    depends_on("boost@" "1.85:", when="+python")',
            '    depends_on(" boost@1.85:", when="+python")',
            '    extends("boost@1.85:", when="+python")',
        ]:
            with self.subTest(lines=lines):
                self.assert_fails(RECIPE + lines + "\n", "Spack accepts boost@1.85")

    def test_unreadable_declaration_fails(self):
        for line, message in [
            ('    depends_on(f"boost@{LOW}:", when="+cuda")', "not a string literal"),
            ('    depends_on(LOW_BOOST, when="+cuda")', "not a string literal"),
            ('    depends_on("petsc+cuda", when="+cuda")', 'cannot read depends_on("petsc+cuda")'),
            ('    depends_on("boost+mpi@1.80:")', 'cannot read depends_on("boost+mpi@1.80:")'),
            ('    depends_on("boost@:1.90")', 'cannot read depends_on("boost@:1.90")'),
            ('    depends_on("boost@1.86:,1.85")', 'cannot read depends_on("boost@1.86:,1.85")'),
            ('    depends_on("boost@1.86:1.90 , 1.85")', "cannot read"),
        ]:
            with self.subTest(line=line):
                self.assert_fails(RECIPE + line + "\n", message)

    def test_missing_dependency_fails(self):
        recipe = replace('depends_on("mpicpp-lite@3.1.0:")', '# depends_on("mpicpp-lite@3.1.0:")')
        self.assert_fails(recipe, 'has no depends_on("mpicpp-lite@<version>:")')

    def test_unreadable_floors_file_fails(self):
        floors = FLOORS.replace("VTK_VERSION 9.3)", 'VTK_VERSION "9.3")')
        result = check(floors=floors)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Could not read every floor", result.stderr)


if __name__ == "__main__":
    unittest.main()
