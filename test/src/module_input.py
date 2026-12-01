"""Runs an OpenSn input with the Python module, given the console's command-line arguments.

Usage: python3 module_input.py INPUT [ARGUMENT ...]

The regression runner gives the module and jupyter engines the arguments it gives the console, such
as ``--py name=value`` and ``-v 1``. pyopensn.context.InitializeWithArgv applies them as the console
does, in the dictionary that becomes the input's globals, so each ``--py`` assignment defines a
global of the input. The input then runs as ``python3 INPUT`` runs it, except that ``sys.path[0]``
is the input's directory without resolving links. The runner runs each test in a directory of links
to the input directory, so modules that the input imports from there write their files in that
directory, as the input does, not in the input directory.
"""

import os
import runpy
import sys


def main():
    path = os.path.abspath(sys.argv[1])
    arguments = sys.argv[2:]
    sys.argv = [path]
    sys.path[0] = os.path.dirname(path)
    input_globals = {}
    if arguments:
        from pyopensn.context import InitializeWithArgv

        input_globals.update(InitializeWithArgv=InitializeWithArgv, argv=[path] + arguments)
        exec("InitializeWithArgv(argv)", input_globals)
        for name in ("InitializeWithArgv", "argv", "__builtins__"):
            del input_globals[name]
    runpy.run_path(path, init_globals=input_globals, run_name="__main__")


if __name__ == "__main__":
    main()
