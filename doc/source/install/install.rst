OpenSn Installation
===================

Install Development Tools
-------------------------

Before installing OpenSn, you must have the following packages installed on
your system:

1. A recent version of ``clang++``/``g++`` that supports C++20
2. Python 3.9+ with pybind11, ``pip``, and ``mpi4py`` built with the MPI that
   builds OpenSn (see :ref:`install-mpi4py`). The module, the regression inputs,
   and inputs that import ``mpi4py`` require it. The console runs an input that
   does not import ``mpi4py`` without it.
3. Git version control system
4. CMake v3.29+
5. MPI (OpenMPI, MPICH, and MVAPICH have been tested)
6. ``flex`` (required by the PTSCOTCH component of PETSc)
7. Pandoc and Doxygen (only if you plan to build documentation)

You can install these packages using your system package manager:

.. tab-set::

   .. tab-item:: Linux (Ubuntu)

      .. code-block:: shell

         sudo apt install build-essential python3-dev python3-pip \
             git cmake libopenmpi-dev flex doxygen pandoc
         export NPROC=$(nproc)

   .. tab-item:: macOS

      .. code-block:: shell

         brew install gcc python git cmake open-mpi flex doxygen pandoc
         export NPROC=$(sysctl -n hw.ncpu)

The following additional packages will be installed by the OpenSn dependency 
build (if not found on your system):

1. PETSc 3.17.0+
2. Boost 1.86+
3. HDF5 1.14+
4. VTK 9.3.0+
5. Caliper 2.11+

OpenSn calls LAPACK through PETSc and links the BLAS/LAPACK libraries that
PETSc was built with, which CMake reads from ``BLASLAPACK_LIB`` in PETSc's
``lib/petsc/conf/petscvariables``. The configure output reports them on the
``BLAS/LAPACK:`` line. If PETSc does not record them, CMake searches for a
system LAPACK with the integer width of PETSc's BLAS (32-bit, or 64-bit when
PETSc uses 64-bit BLAS indices). In that case, set ``BLA_VENDOR`` or
``LAPACK_LIBRARIES`` to the LAPACK that PETSc uses.

Install with Docker
-------------------

OpenSn provides a Dockerfile under ``distribution/docker`` for building and
running OpenSn in an Ubuntu-based container.

See ``distribution/docker/README.md`` for build and run instructions.

Install with Spack
------------------

OpenSn provides a local Spack package repository under ``distribution/spack``.
This can be used to install OpenSn and its dependency stack with Spack.

See ``distribution/spack/README.md`` for install commands, supported variants,
test behavior, executable lookup, and development workflows.

Virtual environments (recommended)
----------------------------------

Using a virtual environment keeps Python dependencies isolated from your system
packages and makes it easier to cleanly uninstall or upgrade later.

.. code-block:: shell

   python3 -m venv .venv
   source .venv/bin/activate
   python -m pip install --upgrade pip

The environment must be activated in each new shell session before running
``pip`` or OpenSn's Python tools.

.. code-block:: shell

   source .venv/bin/activate
   python -m pip install pybind11

To leave the environment, run:

.. code-block:: shell

   deactivate

.. _install-mpi4py:

Install mpi4py
--------------

OpenSn inputs do their own MPI work, such as finding their rank, reducing a
result, or waiting at a barrier, with ``mpi4py``, in both the console and the
module. OpenSn and ``mpi4py`` run in one process and must use one MPI library,
the one that builds OpenSn.

The dependency build (see :ref:`install-dependencies`) builds ``mpi4py`` from
source with that MPI's ``mpicc``, for the Python that is active when you
configure it, and ``set_opensn_env.sh`` puts it ahead of any other ``mpi4py``
on ``PYTHONPATH``. Activate the Python environment you will use with OpenSn
before you configure the dependency build.

Without the dependency build, or with ``-DENABLE_MPI4PY=OFF``, build ``mpi4py``
from source with the ``mpicc`` of the MPI that builds OpenSn, before you install
the module, which would otherwise install ``mpi4py`` from a binary package.
Either way, install the module without pip's build isolation (see
:ref:`install-module`), so that its build uses this ``mpi4py``.
``--force-reinstall`` replaces an ``mpi4py`` that is already installed, which pip
would otherwise keep:

.. code-block:: shell

   MPI4PY_BUILD_MPICC=$(command -v mpicc) python -m pip install \
       --no-binary=mpi4py --no-cache-dir --force-reinstall mpi4py

Check that ``mpi4py`` reports the MPI library and version that ``mpicc``
belongs to, as ``mpichversion`` (MPICH) or ``ompi_info --version`` (Open MPI)
reports them:

.. code-block:: shell

   python -c "from mpi4py import MPI; print(MPI.Get_library_version())"

Rebuild ``mpi4py`` whenever OpenSn moves to another MPI, by rerunning the
dependency build or with the command above.

When you configure OpenSn, CMake compares the MPI library that ``mpi4py`` loads
with the one that builds OpenSn, each in its own process, and stops if they
differ. ``-DOPENSN_CHECK_MPI4PY=OFF`` skips the check. The console checks
``mpi4py`` again at startup, before it initializes MPI, and the module checks
it when it is imported. If ``mpi4py`` loads, and was built with a different MPI
library, both stop with an error that names the ``mpi4py`` and the MPI library
that OpenSn uses. If ``mpi4py`` cannot be imported, for example because the MPI
library it was built with cannot be found, the console runs the input, and the
input's own import of ``mpi4py`` reports the error. The console also prints the
MPI library that OpenSn uses at startup.

Clone OpenSn
------------

.. important::

   If you want to contribute to **OpenSn**, it is strongly recommended that you
   first fork the **OpenSn** repository then clone your fork.

To clone the **OpenSn** repository:

.. code-block:: shell

   git clone https://github.com/Open-Sn/opensn.git

To clone your fork of **OpenSn**:

.. code-block:: shell

   git clone https://github.com/<username>/opensn.git

.. _install-dependencies:

Install dependencies
--------------------

You can install all required dependencies for **OpenSn** into a dedicated
directory using **CMake**:

.. code-block:: shell

   mkdir build_deps && cd build_deps
   cmake -DCMAKE_INSTALL_PREFIX=/path/to/dependencies/directory \
         /path/to/opensn/tools/dependencies
   make -j
   cd ..
   rm -rf build_deps

During this step, **CMake** automatically searches for compatible system
installations of the required packages. Any missing dependencies will be
downloaded, built, and installed into the specified directory. ``mpi4py`` is
always built, with the MPI that **CMake** finds, unless you configure with
``-DENABLE_MPI4PY=OFF`` (see :ref:`install-mpi4py`).

When the process completes, a helper script named ``set_opensn_env.sh``
is generated in the installation directory:

.. code-block:: shell

   /path/to/dependencies/directory/bin/set_opensn_env.sh

This script updates your environment so that future **CMake** builds can
locate the installed libraries and headers, and Python finds the ``mpi4py``
built with your MPI. To make these settings
persistent, add the following line to your shell's startup file (for
example, ``~/.bashrc`` or ``~/.zshrc``):

.. code-block:: shell

   source /path/to/dependencies/directory/bin/set_opensn_env.sh

Sourcing this script ensures that **OpenSn** uses the correct versions
of all required dependencies. This setup is recommended for both end
users and developers working on the OpenSn code base.

Configure and build OpenSn
--------------------------

**OpenSn** provides a Python interface. It is available in two formats: a
console application ``opensn`` and a Python module ``pyopensn``.

Classes and functions in the Python interface are detailed in :ref:`pyapi`.

An input imports OpenSn's classes and functions from the submodules of
``pyopensn``, and the same input runs in the console and with the module:

.. code-block:: python

   from pyopensn.mesh import OrthogonalMeshGenerator
   from pyopensn.solver import DiscreteOrdinatesProblem

The console does not load the Python module. It is built with the same
bindings and provides ``pyopensn`` itself, so it runs inputs without the
module installed, and a ``pyopensn`` installed in its Python is not used.

Console application
^^^^^^^^^^^^^^^^^^^

To compile the console application:

.. code-block:: shell

   mkdir build
   cd build
   cmake ..
   make -j$NPROC

.. note::

   CMake builds also compile the unit-test executable ``test/opensn-unit``,
   downloading GoogleTest if it is not found on the system. To skip the tests
   in a production build, configure with ``-DOPENSN_BUILD_TESTING=OFF``. If
   that option is not set, it follows the standard CMake ``BUILD_TESTING``
   variable when one is provided. The module build performed by
   ``pip install .`` always disables the tests.

.. note::

   On Linux, ``libopensn`` is linked with ``-z defs``, so the link fails if a
   symbol it uses is not provided by one of the libraries it links, as on
   macOS. When the sanitizer runtime is static, and linked only into
   executables, CMake skips this check. The ``clang+debug+sanitizer`` preset
   links the static runtime, because the shared runtime aborts when another
   library is preloaded ahead of it, as some toolchain environments do with
   ``LD_PRELOAD``. To keep the check with Clang sanitizers, link the shared
   runtime with ``-shared-libsan -frtlib-add-rpath`` and preload nothing ahead
   of it.

.. note::

   On Linux, importing a ``pyopensn`` module built with AddressSanitizer from
   an ordinary Python interpreter aborts with "ASan runtime does not come first
   in initial library list". Preload the runtime of the Clang that built the
   module. LeakSanitizer then reports the interpreter's own allocations at
   exit, so disable leak detection:

   .. code-block:: shell

      LD_PRELOAD=$(clang -print-file-name=libclang_rt.asan.so) \
        ASAN_OPTIONS=detect_leaks=0 python3 input.py

.. note::

   Earlier consoles did not provide ``pyopensn``. They defined every class and
   function in the input's globals, and ``opensn_console``, which inputs
   checked to import from ``pyopensn`` only with the module. The console still
   defines these names, so such inputs run, and it warns when an input uses a
   name without importing it or checks for ``opensn_console``. These names are
   deprecated, and a future release will remove them. Import from ``pyopensn``
   instead.

The console initializes and finalizes MPI on ``MPI_COMM_WORLD``. An input uses
``mpi4py`` for its own MPI work, as it does with the module, and ``mpi4py``
neither initializes nor finalizes MPI in the console:

.. code-block:: python

   from mpi4py import MPI

   rank = MPI.COMM_WORLD.rank
   size = MPI.COMM_WORLD.size

Finalization is the same. The console finalizes OpenSn, PETSc, and MPI after
the input ends, and the module when Python exits, also in a Jupyter kernel that
shuts down. Both do so after the input's objects, which use PETSc and MPI, are
destroyed. An input finalizes nothing itself. An input that calls
``MPI.Finalize()`` stops with an error.

Memory allocator
^^^^^^^^^^^^^^^^

If CMake finds TCMalloc from gperftools, it links the console application and
the unit tests with it. TCMalloc keeps per-thread caches, which avoids the
growth in memory use that the glibc allocator can show when many threads
allocate. The configure output reports the library on the ``Found TCMalloc:``
line.

TCMalloc is optional. You can install it with
``apt install libgoogle-perftools-dev``, ``brew install gperftools``, or
``spack install gperftools``, and add a non-system prefix to
``CMAKE_PREFIX_PATH``. The dependency build installs it when configured with
``-DENABLE_TCMALLOC=ON``. CMake searches for ``libtcmalloc_minimal`` first and
then ``libtcmalloc``. Set ``TCMALLOC_LIBRARY`` to use a particular library.

``OPENSN_USE_TCMALLOC`` controls the search:

- ``AUTO`` (default) uses TCMalloc if it is found.
- ``ON`` requires TCMalloc and stops the configuration if it is not found.
- ``OFF`` uses the system allocator.

Builds with the address, memory, or thread sanitizer do not use TCMalloc,
because the sanitizer replaces the allocator. An allocator takes effect only
when the program loads it at startup, so the ``pyopensn`` module is not linked
with TCMalloc. To use it with the module on Linux, preload it:

.. code-block:: shell

   LD_PRELOAD=/path/to/libtcmalloc_minimal.so python3 input.py

GPU builds
^^^^^^^^^^

GPU sweeps need one GPU backend, chosen at configure time with
``-DOPENSN_WITH_CUDA=ON``, ``-DOPENSN_WITH_HIP=ON``, or
``-DOPENSN_WITH_SYCL=ON``, and the device architecture, for example
``-DCMAKE_CUDA_ARCHITECTURES=90`` or ``-DCMAKE_HIP_ARCHITECTURES=gfx942``.
``-DOPENSN_USE_GPU_AWARE_MPI=ON`` passes device buffers directly to MPI. CMake
then checks that the MPI library supports the backend, and on Cray MPICH it links
the needed GPU transport library. See :doc:`../userguide/running_problems` for
the run-time settings.

.. _install-module:

Module
^^^^^^

To compile the module and install it in the Python ``site-packages`` path,
install ``mpi4py`` as described in :ref:`install-mpi4py`, then the other
packages that the build needs, and build without pip's build isolation. Run
these commands from the top of the OpenSn source tree, which contains
``setup.py``. After the console build above, return there with ``cd ..``:

.. code-block:: bash

   python -m pip install setuptools wheel "cmake>=3.29" pybind11 numpy
   python -m pip install --no-build-isolation .

``cmake --install`` of a build configured with
``-DOPENSN_WITH_PYTHON_MODULE=ON`` also installs the module, under the install
prefix in ``<libdir>/pythonX.Y/site-packages``, where ``<libdir>`` is the
library directory of the installation, usually ``lib`` or ``lib64``, and ``X.Y``
is the Python version.
``-DOPENSN_PYTHON_INSTALL_DIR`` sets another directory, relative to the prefix
or absolute. Add the directory to ``PYTHONPATH``. An application that builds its
own Python module uses this installation, not pip's (see
:doc:`../devguide/applications`).

By default, pip builds in a separate environment with packages that it
downloads, including ``mpi4py`` from a binary package. The build would then
check and compile against that ``mpi4py`` instead of the one built with the MPI
that builds OpenSn, and the check can stop the build if the two use different
MPI libraries.

For developers, it is recommended to use the following command to install the
additional packages required for running regression tests:

.. code-block:: bash

   python -m pip install --no-build-isolation .[dev]

.. tip::

   The module runs OpenSn on ``mpi4py``'s ``MPI.COMM_WORLD``, so scripts can
   combine OpenSn with other work that uses ``mpi4py``.

Run regression tests
--------------------

The regression inputs use NumPy and ``mpi4py``. Install ``mpi4py`` as
described in :ref:`install-mpi4py`, and NumPy in the virtual environment:

.. code-block:: shell

   python -m pip install numpy

Run the regression tests to verify your installation:

.. code-block:: shell

   cd /path/to/opensn
   test/run_tests -d test/python -j$NPROC -v 1 -w 3

.. attention::

   Regression tests require both the console and the module. This can be
   achieved with:

   .. code-block:: shell

      cmake -DOPENSN_WITH_PYTHON_MODULE=ON ..

Build documentation
-------------------

Install the required Python packages to the virtual environment using ``pip``:

.. code-block:: shell

   cd doc
   pip install -r requirements.txt

.. important::

   Compiling documentation requires the **Python module of OpenSn**.

Then, from your ``build`` directory, generate the documentation with:

.. code-block:: shell

   cd doc
   make html

Once the build process is complete, you can view the generated documentation by
opening ``doc/build/html/index.html`` in your preferred web browser.
