#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check that each dependency floor in the Spack recipe is at least the floor in
cmake/OpenSnDependencyVersions.cmake, so Spack cannot pick a version that CMake rejects.

    python3 tools/developer/check-spack-floors.py
"""

import ast
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FLOORS = "cmake/OpenSnDependencyVersions.cmake"
RECIPE = "distribution/spack/packages/opensn/package.py"

# Spack package name and the floor's name in OpenSnDependencyVersions.cmake. preCICE has no Spack
# dependency.
PACKAGES = {
    "mpicpp-lite": "MPICPP_LITE",
    "boost": "BOOST",
    "petsc": "PETSC",
    "hdf5": "HDF5",
    "vtk": "VTK",
    "caliper": "CALIPER",
    "cuda": "CUDA",
    "python": "PYTHON",
}

# The Spack directives that declare a dependency.
DIRECTIVES = ("depends_on", "extends")

VERSION = r"\d+(?:\.\d+)*"


def read_floors():
    text = (ROOT / FLOORS).read_text()
    floors = dict(re.findall(rf"^set\(OPENSN_MIN_(\w+)_VERSION ({VERSION})\)$", text, re.MULTILINE))
    if not floors or len(floors) != len(re.findall(r"^\s*set\(OPENSN_MIN_", text, re.MULTILINE)):
        sys.exit(f"Could not read every floor in {FLOORS}")
    missing = set(PACKAGES.values()) - floors.keys()
    if missing:
        sys.exit(f"{FLOORS} has no floor for {', '.join(sorted(missing))}")
    return floors


def version_less(a, b):
    a, b = ([int(part) for part in version.split(".")] for version in (a, b))
    length = max(len(a), len(b))
    return a + [0] * (length - len(a)) < b + [0] * (length - len(b))


def declarations(recipe):
    """Yield (line, directive, spec) for each dependency directive in the recipe. The spec is None
    when it is not a string literal."""
    for node in ast.walk(recipe):
        if not isinstance(node, ast.Call):
            continue
        directive = getattr(node.func, "id", getattr(node.func, "attr", None))
        if directive not in DIRECTIVES:
            continue
        spec = node.args[0] if node.args else None
        spec = next((k.value for k in node.keywords if k.arg == "spec"), spec)
        if isinstance(spec, ast.Constant) and isinstance(spec.value, str):
            yield node.lineno, directive, spec.value.strip()
        else:
            yield node.lineno, directive, None


def main():
    floors = read_floors()
    recipe = ast.parse((ROOT / RECIPE).read_text(), filename=RECIPE)
    errors = []
    declared = set()
    # Check every declaration, since a conditional one (when="+cuda") can carry its own floor. A
    # declaration whose floor the check cannot read fails rather than being skipped.
    for line, directive, spec in declarations(recipe):
        where = f"{RECIPE}:{line}"
        if spec is None:
            errors.append(
                f"{where}: the {directive} spec is not a string literal, which this check cannot "
                "read. Write the spec as a string."
            )
            continue
        package = re.match(r"[\w-]*", spec).group()
        if package not in PACKAGES:
            continue
        declared.add(package)
        floor_name = f"OPENSN_MIN_{PACKAGES[package]}_VERSION"
        floor = floors[PACKAGES[package]]
        match = re.match(rf"{re.escape(package)}@({VERSION}):[\w.-]*", spec)
        if not match or re.match(r"\s*,", spec[match.end():]):
            errors.append(
                f'{where}: this check cannot read {directive}("{spec}"). Write it with a single '
                f'version range, as {directive}("{package}@<version>:...").'
            )
            continue
        spack_floor = match.group(1)
        if version_less(spack_floor, floor):
            errors.append(
                f"{where}: Spack accepts {package}@{spack_floor}, but OpenSn requires {floor} or "
                f"newer ({floor_name}). Raise the floor in {RECIPE}."
            )
        else:
            print(f"{package}: Spack {spack_floor}, OpenSn {floor}")
    for package in sorted(PACKAGES.keys() - declared):
        errors.append(f'{RECIPE} has no depends_on("{package}@<version>:").')
    if errors:
        print("\n".join(errors), file=sys.stderr)
        sys.exit(f"{RECIPE} does not match {FLOORS}")


if __name__ == "__main__":
    main()
