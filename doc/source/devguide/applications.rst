Developing Applications
=======================

An application adds C++ classes to **OpenSn**, such as a new solver, and binds
them to Python, so that inputs use them together with the classes of
``pyopensn``. It is built against an installed **OpenSn** and is not part of the
**OpenSn** source tree.

An application reaches its users in one or both of the two ways that **OpenSn**
itself does:

* A **Python module**. The application builds an extension module, which an
  input imports along with the ``pyopensn`` module and runs with ``python3``.
  The application has no executable.
* A **console application**. The application builds an executable, like
  ``opensn``, that runs inputs with ``-i``. It provides ``pyopensn`` and the
  application's own module as built-in modules, with the names and contents of
  the Python modules.

Both use the same binding code, so an application can provide both from one
source tree.

The ``example`` application in the
`OpenSnApp repository <https://github.com/Open-Sn/OpenSnApp>`_ is a complete,
minimal example of this page. Its one C++ class takes an
**OpenSn** mesh and returns the volume of the cells with a given block ID. The
application provides it as both a Python module and a console application, and
tests it with ``test/run_tests``.

Building against OpenSn
-----------------------

Install **OpenSn** with ``cmake --install``. A console application needs only
the console, which **OpenSn** builds by default. A Python module also needs the
``pyopensn`` of the same installation. Build **OpenSn** with
``-DOPENSN_WITH_PYTHON_MODULE=ON``, and ``cmake --install`` installs
``pyopensn`` in ``<prefix>/<libdir>/pythonX.Y/site-packages``, where
``<libdir>`` is the library directory of the installation, usually ``lib`` or
``lib64``, and ``X.Y`` is the version of the Python that built it, or in the
directory that ``OPENSN_PYTHON_INSTALL_DIR`` names. The application's module and ``pyopensn``
must load the same ``libopensn``. A ``pyopensn`` that pip installed has a
``libopensn`` of its own, so do not use it with an application's module.

An application finds **OpenSn** with

.. code-block:: cmake

   find_package(OpenSn CONFIG REQUIRED)

and is configured with ``-DCMAKE_PREFIX_PATH=<OpenSn install prefix>``, or with
``-DOpenSn_DIR=<OpenSn install prefix>/lib/cmake/opensn``. The package finds
the dependencies that **OpenSn** was built with, including MPI, PETSc, Python,
and pybind11. With the Python module, it sets ``OpenSn_PYTHON_DIR`` to the
directory that holds the installed ``pyopensn``.

Build the application with the compiler, MPI library, Python, and pybind11 that
built **OpenSn**. An application's module and ``pyopensn`` share their classes
only if the same pybind11 and compiler built both.

Writing the bindings
--------------------

An application binds its classes in a function that takes the module to bind
them in, following :doc:`py_bindings`. The examples below keep it in
``myapp.cc``, declared in ``myapp.h``:

.. code-block:: cpp

   // myapp.h
   #pragma once

   #include <pybind11/pybind11.h>

   namespace py = pybind11;

   void WrapMyApp(py::module& m);

.. code-block:: cpp

   // myapp.cc
   #include "myapp.h"
   #include "framework/mesh/mesh/mesh.h"
   #include <memory>

   void
   WrapMyApp(py::module& m)
   {
     m.def("GlobalCellCount",
           [](const std::shared_ptr<opensn::Mesh>& mesh)
           { return mesh->GetGlobalNumberOfCells(); });
   }

The application's functions and classes take and return the objects of
``pyopensn``, such as the mesh that a mesh generator returns. ``pyopensn`` holds
its objects in ``std::shared_ptr``, so a function takes one as a
``std::shared_ptr`` or a reference. A function that is collective, such as
``GlobalCellCount``, which sums the cells of every rank, is called on every
rank, as the functions of ``pyopensn`` are.

Python module
-------------

The module's source calls the binding function, after it imports ``pyopensn``:

.. code-block:: cpp

   // module.cc
   #include "myapp.h"

   PYBIND11_MODULE(myapp, m)
   {
     // pyopensn checks mpi4py, selects the GPU, initializes PETSc, and registers the OpenSn
     // classes that myapp uses.
     py::module_::import("pyopensn");
     WrapMyApp(m);
   }

The module links only ``opensn::opensn``:

.. code-block:: cmake

   find_package(OpenSn CONFIG REQUIRED)

   pybind11_add_module(myapp module.cc myapp.cc)
   target_link_libraries(myapp PRIVATE opensn::opensn)

``opensn::opensn`` is a shared library, so the module and ``pyopensn`` share
one copy of **OpenSn**. The module does not link ``opensn::libopensnpy``, which
holds the console, or ``opensn::libopensnpy_bindings``, the bindings that
``pyopensn`` already contains.

An input imports the module as it imports ``pyopensn``:

.. code-block:: python

   from mpi4py import MPI
   from pyopensn.mesh import OrthogonalMeshGenerator
   from myapp import GlobalCellCount

   nodes = [0.0, 0.5, 1.0]
   grid = OrthogonalMeshGenerator(node_sets=[nodes, nodes]).Execute()
   num_cells = GlobalCellCount(grid)
   if MPI.COMM_WORLD.rank == 0:
       print(num_cells)

and runs with Python, with the directory of the installed ``pyopensn`` and the
directory of the module on ``PYTHONPATH``:

.. code-block:: shell

   export PYTHONPATH=<OpenSn_PYTHON_DIR>:<module directory>${PYTHONPATH:+:$PYTHONPATH}
   mpiexec -n 4 python3 input.py

As with ``pyopensn``, ``mpi4py`` initializes and finalizes MPI, and
``pyopensn`` initializes and finalizes PETSc. The module does neither.

Console application
-------------------

A console application provides its module as a built-in module, as the console
provides ``pyopensn``, with the name of the Python module. Inputs then import
the application's classes the same way in the console and with the module.
Python finds a built-in module before any package on its path, so an input run
by the console cannot import an installed package with the same name. Give the
module a distinctive name, for example one that starts with ``opensn_``.
``PYBIND11_EMBEDDED_MODULE`` registers the module before ``main`` runs, so
before Python starts. ``main`` returns ``RunConsole``, which runs the
application as ``opensn`` runs:

.. code-block:: cpp

   // main.cc
   #include "myapp.h"
   #include "python/lib/py_app.h"
   #include "python/lib/run_console.h"
   #include <pybind11/embed.h>

   PYBIND11_EMBEDDED_MODULE(myapp, m)
   {
     py::module_::import("pyopensn");
     WrapMyApp(m);
   }

   int
   main(int argc, char** argv)
   {
     return opensnpy::RunConsole<opensnpy::PyApp>(argc, argv);
   }

``RunConsole`` starts Python, checks ``mpi4py``, initializes MPI, selects each
rank's GPU, and initializes PETSc, in the order that the console requires. It
then runs the application, and stops Python, PETSc, and MPI, in that order, so
that the Python objects that hold **OpenSn** objects are destroyed while PETSc
and MPI are active. An input that finalizes MPI, for example with
``MPI.Finalize()``, stops the run with an error. ``main`` does not start any of
them itself.

The executable links ``opensn::opensn`` and ``opensn::libopensnpy``:

.. code-block:: cmake

   find_package(OpenSn CONFIG REQUIRED)

   add_executable(myapp_exec main.cc myapp.cc)
   target_link_libraries(myapp_exec PRIVATE opensn::opensn opensn::libopensnpy)

``opensn::libopensnpy`` holds the console and links
``opensn::libopensnpy_bindings``, so the executable provides ``pyopensn``
without the Python module. The input of the Python module runs unchanged with
the executable:

.. code-block:: shell

   mpiexec -n 4 ./myapp_exec -i input.py

The executable accepts the command-line options of ``opensn``.

Applications that used ``Console::BindModule``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``Console::BindModule`` bound an application's classes in the submodule
``pyopensn.<name>``, and in the input's globals. It is removed, so that the
inputs of an application are the same with the console and with its Python
module. To update an application:

#. Register the module with ``PYBIND11_EMBEDDED_MODULE``, as above, instead of
   calling ``BindModule`` in the constructor of a class derived from
   ``opensnpy::PyApp``. ``main`` then returns
   ``RunConsole<opensnpy::PyApp>``, unless the class does more.
#. In the inputs, replace ``from pyopensn.<name> import ...`` with
   ``from <module> import ...``. Inputs that used the classes without importing
   them import them now.

Providing both
--------------

An application that provides both builds the module and the executable from
the same binding function, with both targets in one ``CMakeLists.txt``:

.. code-block:: cmake

   find_package(OpenSn CONFIG REQUIRED)

   pybind11_add_module(myapp module.cc myapp.cc)
   target_link_libraries(myapp PRIVATE opensn::opensn)

   add_executable(myapp_exec main.cc myapp.cc)
   target_link_libraries(myapp_exec PRIVATE opensn::opensn opensn::libopensnpy)

Their inputs are the same. The console provides the built-in module ``myapp``
before it searches Python's path, so it does not load the Python module, even
if it is installed.

Testing
-------

An application tests its inputs with the regression runner of **OpenSn**,
``test/run_tests``, and ``tests.json`` files beside the inputs, as **OpenSn**
does. The runner runs the inputs with the console application with
``--exe <path to the executable>``, and with the Python module with
``--engine=module``, with ``pyopensn`` and the application's module on
``PYTHONPATH``.
