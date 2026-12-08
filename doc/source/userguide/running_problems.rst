================
Running Problems
================

This section explains how to run OpenSn problems once an input is written.
The examples here focus on the OpenSn console application.

Basic command-line usage
========================

An OpenSn Python input is typically run with the ``opensn`` executable and the
``-i`` option:

.. code-block:: bash

   build/python/opensn -i my_input.py

Most users run inputs this way during development and debugging. The input
script creates meshes, materials, problems, and solvers, then calls the solver
methods needed for the calculation.

.. note::

   OpenSn inputs are Python scripts. This means a problem input can contain
   loops, helper functions, conditionals, and post-processing logic in addition
   to the solver setup itself.

Running under MPI
=================

Parallel runs are launched with ``mpirun`` or the site-specific MPI launcher:

.. code-block:: bash

   mpirun -np 4 build/python/opensn -i my_input.py

The number of MPI ranks should be chosen with the mesh partitioning and problem
size in mind. Very small problems generally do not benefit from large MPI
counts, while large three-dimensional transport problems are usually intended
to run in parallel.

If an exception that the input does not catch ends the input on any rank,
OpenSn prints the error and aborts every rank. This holds for the console and
for the Python module (``mpirun -np 4 python my_input.py``). Without the abort,
the other ranks would wait for the failed rank indefinitely. An exception in a
thread that the input starts ends only that thread, not the input, and does
not abort the run.

``sys.exit()`` behaves differently in the two modes. The console reports it as
an error and aborts every rank with exit code 1, whatever the exit code. The
module does not treat it as an error: a rank that calls ``sys.exit()`` exits,
and the other ranks wait for it if they are still communicating. To stop a run
from one rank, raise an exception or call ``MPI.COMM_WORLD.Abort()``.

.. note::

   If a mesh generator or imported mesh already contains partitioning
   information, make sure that the run configuration is compatible with the
   intended decomposition.

The minimum ``max_mpi_message_size`` is 1024 bytes, including the OpenSn message
header where present. The option sets the largest MPI message, in
bytes, for AAH and CBC on CPUs and GPUs. These sweeps split larger angular-flux
transfers into messages within the limit. Ordinary host CBC messages use the
sending rank's limit. Delayed host CBC chunks use the smallest limit across all
ranks. All ranks must use the same limit for device CBC. The limit applies
separately to each control message and each payload chunk. The default, 4194304
bytes (4 MiB), sends most transfers whole. Small limits split large transfers
into many messages, and each one adds posting, matching, and polling work. With
a 32 KiB limit, GPU sweeps on a few nodes ran up to 2.8 times slower. Messages
below the limit are not affected, so the default rarely needs changing.

The ``max_mpi_outstanding_sends`` problem option limits how many sweep messages
each rank may have posted and not yet completed in a CPU AAH or CBC sweep. Messages
beyond the limit wait in a queue and are posted as earlier ones complete. With
CSDA, the angular-flux message and its energy-derivative partner count as two
sends and are posted together. A pair is posted when no other send is
outstanding, so with CSDA a limit of 1 allows 2 posted sends. The default, 0, sets no limit. Use the option
when the network runs out of transmit resources. On Slingshot, MPICH then warns
that OFI is failing to make progress on posting a send because of rendezvous
message resource exhaustion, and a run can hang. Set the limit a little below
``FI_CXI_DEFAULT_TX_SIZE``, for example 448 for a transmit queue of 512. The
limit does not change the solution, but a small limit can slow the sweep. The
option requires a CPU sweep (``use_gpus=False``).

Running with GPUs
=================

GPU acceleration is requested in the problem definition with ``use_gpus=True``.
For example:

.. code-block:: python

   phys = opensn.DiscreteOrdinatesProblem(
       mesh=mesh,
       num_groups=20,
       groupsets=groupsets,
       xs_map=xs_map,
       use_gpus=True,
       sweep_type="AAH",
   )

This does not change the command-line launch pattern. A GPU-enabled input is
still run with the normal OpenSn executable, either in serial or under MPI:

.. code-block:: bash

   mpirun -np 4 build/python/opensn -i my_input.py

Important restrictions:

* OpenSn must be built with GPU support.
* Curvilinear discrete ordinates problems do not support GPU acceleration.
* Time-dependent problems do not support GPU acceleration.
* OpenSn uses one GPU per MPI rank.

Practical guidance:

* First make the problem work on the CPU path.
* Then enable ``use_gpus=True`` and keep the rest of the input as unchanged as
  possible.
* If a GPU run fails immediately, check the build configuration, and whether the
  problem is steady-state or transient.
* See :doc:`discrete_ordinates_problems` for GPU CBC worker and sweep setup
  options, MPI requirements, and host-buffer support.

Each MPI rank selects its GPU at startup:

* Ranks on a node that see the same GPUs, in any order, share them in turn by
  node-local rank. With four GPUs, node-local ranks 0-3 use GPUs 0-3, rank 4
  uses GPU 0, and so on.
* A batch system or launcher that assigns GPUs to ranks does so by restricting
  the GPUs each rank sees, for example with ``CUDA_VISIBLE_DEVICES``,
  ``ROCR_VISIBLE_DEVICES``, ``HIP_VISIBLE_DEVICES``, or
  ``ONEAPI_DEVICE_SELECTOR`` (Slurm's ``--gpu-bind``, for instance). A rank
  given one GPU uses it; ranks given the same GPUs share them in turn.
* With CUDA or HIP, OpenSn passes the selected GPU to PETSc as
  ``-device_select_cuda`` or ``-device_select_hip``, so PETSc uses the same GPU.
  Do not select a different PETSc device, for example through
  ``PETSC_OPTIONS``.
* With SYCL, OpenSn recognizes a GPU by its PCI address and UUID. A SYCL
  runtime that reaches one GPU through two backends, for example Level Zero and
  OpenCL, lists it twice, and OpenSn counts it once. If the device does not
  report its PCI address or UUID, OpenSn compares device indices instead, which
  is correct when every rank sees all GPUs of its node or only its own. A
  PETSc built with SYCL keeps its own GPU selection.
* An MPI library built with GPU support can create a context on the first GPU
  each rank sees while MPI initializes, before OpenSn selects a GPU. When
  ranks share GPUs, every rank then also holds memory on the node's first GPU.
  MPICH, for example, does so to register its host buffers. Restricting the
  GPUs each rank sees avoids this, and so does setting
  ``MPIR_CVAR_ENABLE_GPU_REGISTER=0`` for MPICH.
* A SYCL runtime can create a context on every GPU it can see when it starts.
  DPC++ with its CUDA backend does so even when ``ONEAPI_DEVICE_SELECTOR``
  limits the GPUs it lists, so every rank then holds memory on every GPU of
  its node. Restricting the GPUs each rank sees with ``CUDA_VISIBLE_DEVICES``
  avoids this.

.. note::

   GPU acceleration is mainly a sweep-execution choice, not a different problem
   formulation. The same mesh, materials, groupsets, sources, and solver setup
   should usually be validated on CPU first.

Device CBC shares face metadata across compatible angle sets and groupsets.
Each angle set keeps its own local face flux.

GPU-aware MPI
-------------

With ``-DOPENSN_USE_GPU_AWARE_MPI=ON``, GPU AAH and CBC pass device
angular-flux buffers directly to MPI. The MPI library must support the GPU
backend. With the option disabled, AAH stages angular flux through host memory.
Device CBC uses the same device storage in both MPI modes. With the option
disabled, it copies ordinary and lagged values through pinned host buffers at
MPI transfers. CMake's checks depend on the MPI library.

* Cray MPICH: CMake links the GPU Transport Layer library (``libmpi_gtl_hsa``
  for HIP, ``libmpi_gtl_cuda`` for CUDA). Set ``MPICH_GPU_SUPPORT_ENABLED=1``
  when running. Without it, Cray MPICH treats device pointers as host memory.
* MPICH: configuration fails if the library was configured without the backend,
  for example ``--without-cuda``. If it was configured without
  ``--with-cuda``, ``--with-hip``, or ``--with-ze``, CMake reports that support
  could not be verified, since MPICH then enables the backend only if its
  configure step detected the GPU runtime.
* Open MPI: configuration fails if ``mpi-ext.h`` defines
  ``MPIX_CUDA_AWARE_SUPPORT`` (CUDA) or ``MPIX_ROCM_AWARE_SUPPORT`` (HIP) as 0,
  which means the library was built without that support. CMake warns if the
  macro is not defined, as in Open MPI versions without the extension.

On AMD MI300A nodes with Cray MPICH, GPU-aware AAH sweeps have shown
intermittent GPU memory access faults with Cray MPICH's intra-node GPU IPC
path. Set ``MPICH_GPU_IPC_ENABLED=0`` to use its other intra-node path. In
OpenSn scaling runs this cost no measurable time.

Peak memory reporting
=====================

At the end of a run, the console and the Python module report peak memory usage
in decimal GB (10⁹ bytes) with six significant digits. The decimal points
and the units line up. A run on a GPU with OpenSn device allocations shows
these lines:

.. code-block:: text

   Total peak host memory usage:           1.84236 GB
   Total peak device memory usage:        13.2119  GB (OpenSn allocations, 8 ranks)
   Total peak host + device memory usage: 15.0543  GB (upper bound)
   Elapsed execution time:                00:01:23.4

``Total peak host memory usage`` is the sum of the peak resident set sizes
(RSS) of all MPI ranks. The line appears only when every rank can read its
peak RSS.

``Total peak device memory usage`` is the sum, over all MPI ranks, of the peak
live bytes that each rank requested through OpenSn's device allocator. A rank
without device allocations adds 0. The line appears when at least one rank
made a device allocation. Thus it appears for device AAH and CBC runs. It does
not appear in CPU-only builds. The line also gives the number of MPI ranks in
the sum. Each rank's peak is an upper bound on its live
requested bytes.
The allocator reserves bytes before it calls the backend and releases them
after a free or a failed allocation. It updates the peak only on success.
Allocations and frees on different threads can overlap. Then the reported peak
can be larger than the actual peak. The device value excludes pinned and mapped
host memory and runtime and driver overhead. It also excludes memory that
libraries such as PETSc, HYPRE and GPU-aware MPI allocate internally.

``Total peak host + device memory usage`` is the sum of the two values above.
It appears only when both of the other lines appear. It is an upper bound on
the peak of host RSS plus OpenSn device bytes. The peaks of different ranks can
occur at different times. The host and device peaks of one rank can also occur
at different times.

On MI300A, which shares physical memory between the CPU and the GPU, memory
from ``hipMalloc`` does not appear in host RSS. Thus the sum does not count
OpenSn device allocations twice there.

Caliper records the per-rank values in bytes as
``opensn.memory.highwatermark_bytes`` and
``opensn.memory.device.highwatermark_bytes``. In GPU builds, every rank records
the device value, which is 0 on a rank without device allocations.

For each allocation category with activity, the console reports the maximum
and sum across ranks in decimal GB. It includes device bytes at the device
peak and peaks for device, pinned host, and registered host allocations.
At verbosity 1, the console also reports each rank's category values. It
compares the current device's tracked bytes with runtime use if the backend
supplies that value.

Typical execution pattern
=========================

Most inputs follow the same high-level structure:

1. Create or import the mesh.
2. Create materials and cross sections.
3. Define sources, boundaries, quadratures, and groupsets.
4. Construct the problem object.
5. Construct the solver object.
6. Call ``Initialize()``.
7. Run the solve with ``Execute()`` or an explicit transient time loop.
8. Create field functions or other outputs from the completed state.

For steady-state and eigenvalue problems, a typical driver looks like:

.. code-block:: python

   # This groupset covers all energy groups, numbered from zero.
   num_groups = groupset["groups_from_to"][1] + 1
   phys = opensn.DiscreteOrdinatesProblem(
       mesh=mesh,
       num_groups=num_groups,
       groupsets=[groupset],
       xs_map=xs_map,
       boundary_conditions=boundary_conditions,
   )

   solver = opensn.SteadyStateSourceSolver(problem=phys)
   solver.Initialize()
   solver.Execute()

For transient problems, the driver can either call ``Execute()`` directly or
advance the state manually:

.. important::

   Transient problems require ``save_angular_flux=True`` in the problem
   options when constructing ``phys``. After creating ``phys``, call
   ``phys.SetTimeDependentMode()`` before constructing the
   :py:class:`pyopensn.solver.TransientSolver`.

.. code-block:: python

   phys.SetTimeDependentMode()
   dt = 1.0e-3
   stop_time = 1.0e-1
   num_steps = round(stop_time / dt)  # Fixed steps starting at time zero.

   solver = opensn.TransientSolver(
       problem=phys,
       dt=dt,
       stop_time=stop_time,
       initial_state="zero",
   )

   solver.Initialize()

   for _ in range(num_steps):
       solver.Advance()

Using ``Advance()`` is useful when the input needs to update sources,
boundaries, or other problem data between timesteps.

.. note::

   A manual transient loop is the right choice whenever the input itself needs
   to decide what happens next. If the timestep sequence is fixed and no
   mid-run updates are needed, ``Execute()`` is usually simpler.

Inputs, logs, and outputs
=========================

OpenSn writes its progress and solver information to standard output. During
development, this is often enough. For production runs, users commonly redirect
the output to a log file:

.. code-block:: bash

   mpirun -np 16 build/python/opensn -i problem.py > problem.log 2>&1

Field functions are created from the solved state after ``Execute()`` or after
an ``Advance()`` step in a transient loop. These can then be exported for
visualization or evaluated with post-processing utilities.

For transient problems, this includes the same requirement:
``save_angular_flux=True`` must already be enabled on the problem.

Restart and repeated solves
===========================

Because inputs are Python, it is natural to run multiple solves in one script.
For example, a study may:

1. Build a base problem.
2. Solve it once.
3. Change a source or boundary condition.
4. Solve again.

This is a useful pattern, but it is important to keep the distinction between
problem data and solver state in mind. If a change affects the transport
operator or the source model, make sure the updated objects are set on the
problem before executing the next solve.

Practical advice
================

- Start by running new inputs on one MPI rank before scaling out.
- Keep the first version of an input simple: one groupset, one source, one
  field-function export.
- Add post-processing only after the physics setup and solver convergence are
  behaving as expected.
- For transient problems, call ``Update()`` on existing field functions after
  each completed ``Advance()`` step, or create fresh field functions from the
  current state. Do not assume an earlier field-function object updates
  automatically.

.. note::

   Many input problems that look like "solver failures" are actually setup
   problems: wrong material assignment, an inconsistent groupset split, a
   missing source, or a boundary condition that does not match the intended
   physical model. When in doubt, reduce the input to the smallest case that
   should still work and build back up from there.
