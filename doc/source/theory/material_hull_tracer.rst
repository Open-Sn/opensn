.. _material-hull-tracer:

Material-Hull Segment Tracing
=============================

The optical depth of a straight path through the mesh is needed wherever a
quantity is ray traced. This chapter describes how the length of a segment in
each material is computed without visiting the cells along the segment, from the
faces between materials only. The implementation is in
``framework/mesh/raytrace``: ``MaterialHull``, ``HullSegmentTracer`` and its two
implementations.

Motivation
----------

The optical depth between two points is

.. math::

   \tau_g = \int_0^L \sigma_{t,g}\bigl(\mathbf{x}_0 + s\,\boldsymbol{\Omega}\bigr)\,ds
          = \sum_m \sigma_{t,g,m}\,\ell_m ,

where :math:`g` is the energy group, :math:`\mathbf{x}_0` the start point of the
segment, :math:`\boldsymbol{\Omega}` the unit vector along it, :math:`s` the
distance from :math:`\mathbf{x}_0` along it, :math:`L` its length,
:math:`\sigma_{t,g}` the macroscopic total cross section, in the inverse of the
length unit of the mesh coordinates (:math:`\sigma_{t,g,m}` in material
:math:`m`), so that the optical depth :math:`\tau_g` is dimensionless, and
:math:`\ell_m` the length of the segment in material :math:`m`. Cross
sections are constant in a material, so a face between two cells of the same
material does not change the integrand. Only the faces across which the material
changes matter, together with the faces on the domain boundary. A mesh can have
millions of cells and only a few material regions. When these regions are compact,
their surfaces stay fixed as the mesh is refined, and the refinement is about
uniform and shape-regular in three dimensions, the faces on these surfaces are
few: their number grows like the two-thirds power of the number of cells.
Refinement concentrated near the surfaces puts a larger share of the faces on
them. The
hull is not always small: materials that alternate from cell to cell, such as thin
layers each one cell thick, put a number of faces proportional to the number of
cells on the hull, and the tracer then has no advantage over a walk through the
cells.

The lengths :math:`\ell_m` do not depend on the energy group. They are computed
once per segment and combined with the cross sections of every group.

The material hull
-----------------

A material hull is built from a three-dimensional mesh; ``MaterialHull::Extract``
throws ``std::invalid_argument`` for a mesh of another dimension. It loops over the
faces of the mesh and keeps a face when

- its two cells have different block ids, or
- it is a domain-boundary face. Its far side is the *exterior*, a material of its
  own with a zero cross section.

A kept face is turned into triangles in the same way the piecewise-linear
spatial discretization defines the surface of a cell: it is split into one
triangle per edge around the face centroid, which is the average of the face
vertices. The tracer therefore sees the faceted geometry of the solver,
including for non-planar faces, and each hull triangle is a side triangle of the
discretization, identified by its cell, face and side.

A face with three vertices is planar, so splitting it does not change the
surface. It is split all the same: the rule is then the same for every face, at
the cost of three times as many triangles on tetrahedral meshes and of about one
fifth more tracing time there.

Each triangle stores its three vertices, the material on each side, the boundary
id of a boundary face, and the cell, face and side it comes from. The normal
:math:`(\mathbf{v}_1 - \mathbf{v}_0) \times (\mathbf{v}_2 - \mathbf{v}_0)` points
from the *back* material, that of the cell that wrote the triangle, to the
*front* material. Materials are indices into the sorted list of block ids; the
index after the last block id is the exterior.

A material region does not have to be convex, and nothing in the tracer assumes
it is: a segment may enter and leave the same region several times.

Parallel meshes
~~~~~~~~~~~~~~~

``Extract`` is collective. A face between two cells is written by the cell with
the lower global id, which is a local cell on exactly one rank; the block id of
the other cell is available there because ghost cells carry their block id. The
triangles of all ranks are gathered on every rank and sorted by (global cell id,
face, side). The hull is then the same on every rank and for every
partitioning, and a rank can trace any segment without communication.

The cost is the memory of one copy of the hull per rank.

Crossing a triangle
-------------------

``IntersectSegmentTriangle`` is the edge-function test of Woop, Benthin and Wald
("Watertight Ray/Triangle Intersection", Journal of Computer Graphics Techniques
2(1), 2013), in double precision. The triangle is sheared into a frame in which
the segment runs along one axis. With :math:`\mathbf{a}`, :math:`\mathbf{b}`,
:math:`\mathbf{c}` the sheared vertices relative to the start point, the edge
functions are

.. math::

   e_{ab} = a_x b_y - a_y b_x, \qquad
   e_{bc} = b_x c_y - b_y c_x, \qquad
   e_{ca} = c_x a_y - c_y a_x ,

and the line of the segment crosses the triangle when the three have the same
sign and their sum, twice the sheared area of the triangle, is not zero. The
position of the crossing along the segment is
:math:`(e_{bc} a_z + e_{ca} b_z + e_{ab} c_z) / (e_{ab} + e_{bc} + e_{ca})`, a
fraction of the segment length, and the segment crosses the triangle only when
this fraction lies in :math:`[0, 1]`: a triangle beyond either end point is not
crossed even though the signs agree. The common sign tells whether the segment
runs from the back side to the front side.

A segment that passes through an edge or a vertex of the hull must be counted by
the right triangles: once when it goes through a surface, and either twice or
not at all when it only touches one. Two rules ensure this.

#. *The triangles that share an edge compute the same value for it.* The edge
   function is evaluated from the two end points taken in lexicographic order,
   in a function that is never inlined, and the sign is flipped for the triangle
   that runs along the edge the other way. The two values are then exact
   opposites. The same holds for the sheared coordinates of a shared vertex. The
   file is compiled without floating-point contraction: a fused multiply-add
   would round one of the two products of an edge function only, so an edge
   function that is exactly zero, as those of a triangle seen edge-on are, could
   become nonzero in some builds and escape the second rule.
#. *A zero is resolved as an infinitesimal displacement.* When an edge function
   is exactly zero the segment passes through the edge or one of its vertices.
   The sign is then that of the edge function of a segment displaced by
   :math:`(\varepsilon, \varepsilon^2)` in the sheared frame,

   .. math::

      e(\mathbf{p}, \mathbf{q}) + \varepsilon\,(p_y - q_y) + \varepsilon^2\,(q_x - p_x) ,

   which is never zero for an edge of nonzero sheared length. Every triangle
   uses the same displacement, so the triangles report what one displaced
   segment would cross.

A triangle seen edge-on has a zero sheared area and is not crossed.

Lengths per material
--------------------

``ComputeMaterialLengths`` turns the crossings of a segment into the lengths
:math:`\ell_m`. The material at the end point of the segment is supplied by the
caller. Let :math:`L` be the length of the segment and :math:`t_k = f_k L` the
distance of crossing :math:`k` from the start point, :math:`f_k \in [0, 1]` being
its fraction; the crossing leaves material :math:`b_k` and enters material
:math:`a_k`. With :math:`[\cdot]` equal to one when its condition holds and to zero
otherwise,

.. math::

   \ell_m = [m = m_\text{end}]\,L + \sum_k t_k \bigl([b_k = m] - [a_k = m]\bigr) .

For a segment of length 2 that crosses from material :math:`A` into its end
material :math:`B` at its midpoint, :math:`t_1 = 1` and the formula gives
:math:`\ell_A = 1` and :math:`\ell_B = 2 - 1 = 1`.

The sum does not depend on the order of the crossings, so they do not have to be
sorted or paired. It is anchored at the end point for a reason: a crossing at the
start point has :math:`t_k \approx 0` and weighs nothing. A start point that lies
inside a hull facet, which is the case of every face quadrature point on a material
interface, therefore needs no special treatment. Whether or not round-off reports
the facet, the lengths are the same.

The same crossings give a check. The quantity

.. math::

   [m = m_\text{end}] + \sum_k \bigl([b_k = m] - [a_k = m]\bigr)

is one for the material at the start point and zero for every other material.
``ComputeMaterialLengths`` returns the start material found this way, or
``HullSegmentTracer::INVALID_MATERIAL`` when the crossings do not satisfy the
identity, which means a crossing was missed or counted twice. It also returns
``INVALID_MATERIAL`` when a length is negative by more than :math:`10^{-9} L`,
which means that crossings were missed in pairs, and when a material index is
out of range. A caller that knows the material at the start point should
compare.

These checks can miss errors. A segment that enters a material and leaves it
again, with both crossings missed, keeps every net count and every length
nonnegative: the check passes and the length inside is assigned to the material
around it.

The start material is only defined for a start point that does not lie on a
facet between two materials. On such a facet, the crossing at fraction zero may
be reported or not; the lengths are the same either way, but the returned start
material is the material on either side of the facet. A caller that compares
must then accept both, as the uncollided problem does for its face quadrature
points. The end-point rule below does not apply to start points: a start point
may lie inside any facet.

A start point on an edge or a vertex of the hull is different, because each of
the facets that meet there rounds its own fraction. A segment that leaves the
edge of a region tangentially touches the region and crosses either no facet or
two, both at fractions within round-off of zero; if one of them rounds into
:math:`[0, 1]` and the other does not, the crossings are inconsistent and
``INVALID_MATERIAL`` is returned, although the lengths are well defined. The same
holds on an edge where three materials meet. A caller whose start points can lie
on an edge of the hull must therefore handle ``INVALID_MATERIAL``, for instance
by moving the start point slightly into its cell and tracing again.

The end point
~~~~~~~~~~~~~

A crossing at the end point has the full weight :math:`L`, so the end point must
not lie on a facet that can be reported. ``MaterialHull::FindEndPointExclusions``
handles this once per end point, not per segment: it tests every triangle of the
hull, at a cost proportional to the size of the hull.

- a point inside a material touches no triangle;
- a point on the domain boundary returns the boundary triangles that contain it.
  They are passed to the tracer as excluded triangles, and the end material is
  that of the cell the point belongs to;
- a point on a facet between two materials has no defined end material, and the
  function throws ``std::invalid_argument``.

The exclusions assume that the segment reaches the point from inside the domain,
through a cell that contains the point. A segment that reaches a boundary point
from the exterior, which can happen in a non-convex domain, crosses an excluded
triangle at the point, and that crossing is not reported. With the material of
the cell as end material its crossings are then inconsistent, or consistent with
a start material other than the material at the start point: a segment with no
other crossing, such as one from outside a cube to a point of its face, is
consistent with either end material. The procedure therefore needs the material
at the start point. A caller that cannot rule out an exterior approach compares
it with the start material returned, and when they differ traces again with the
exterior as end material.

A triangle is matched when it passes within :math:`10^{-10}` times its longest
edge of the point, whether or not it contains it, so that a point given with a
little round-off is still found on its face. Near an end point, the hull must
therefore not have two surfaces closer than this distance, such as the two walls
of a narrow vacuum gap or the two sides of a very thin layer, and an end point
must not lie this close to a facet it is not on: such a facet is excluded too.

The fraction of a crossing carries a round-off of a few units in the last place,
so a facet within about :math:`10^{-16} L` of the end point can be reported or
missed. This is why the end point must be farther than this round-off, about
:math:`10^{-15} L`, from every facet that is not excluded. The tolerance above
covers this as long as :math:`L` is less than about :math:`10^5` times the
length of the edges of the hull near the end point.

Implementation
--------------

``HullSegmentTracer`` is the interface: it is built from a hull, ``Trace`` returns the
crossings of a batch of segments and ``TraceLengths`` their lengths per material.
A tracer is only read after construction, so several threads may trace with it at
the same time.

``BruteForceSegmentTracer`` tests every triangle against every segment. It is the
reference for tests.

``BVHSegmentTracer`` is the tracer for production use. It builds a binary
bounding volume hierarchy with the binned surface-area heuristic and tests only
the triangles in the boxes a segment passes through. The boxes are padded by
more than the round-off of the box test and of the triangle test, including the
round-off from a start point far from the origin, and both tracers use the same
triangle test, so their crossings are identical.

``HullSegmentTracer::Create`` selects a tracer by name; there is no default. A
tracer built on a third-party library would be a third implementation of the
interface, enabled by its own CMake option.

Use in the uncollided problem
-----------------------------

``UncollidedProblem`` uses the tracer when ``ray_tracer="material_hull"``. The
hull, the tracer, the total cross section of each hull material and the hull
material of each cell are built at the start of ``Execute``, once for all
sources. For each source, ``FindEndPointExclusions`` gives the triangles to
ignore and the material at the source is that of its cell.

``RaytraceLineInto`` computes the optical depth of one path either with
``ComputeCellWalkOpticalDepth`` or with ``ComputeHullOpticalDepth``. Everything
else, the quadrature points, the projection, the exact integration next to the
source and the conservation correction, is shared by the two tracers.

``ComputeHullOpticalDepth`` checks every path:

- The start material returned by ``ComputeMaterialLengths`` must be the material
  of the cell the point belongs to. For a point on a face of the cell, the
  material beyond that face is accepted too.
- If the check fails, the start point is displaced into the cell by about
  :math:`10^{-10}` of its distance to the cell centroid, slightly sideways so
  that it also leaves any plane of symmetry, and the path is traced again, up
  to four times. The number of retries is logged: a path traced again twice
  counts twice.
- A path to a physical source on a vacuum boundary can reach the source from the
  exterior, through a vacuum region of a non-convex domain. It crosses one of
  the excluded triangles at the source, so the material just before the source
  is the exterior, and every attempt above fails. Its crossings are then
  evaluated with the exterior as end material; when they are consistent the
  path has a length in the exterior and gives zero flux, as below.
- A path that still fails is an error.
- A path to an image source with more than :math:`10^{-9}` of its length in the
  exterior is an error: an image source must see every cell through the mesh.
  A path to a physical source in that case gives zero flux, as described below.

The path to an image source is folded at the reflecting planes. Its pieces are
traced together and processed from the source end backwards: the material at the
start of a piece is the material at the end of the piece before it. A folded
path touches the reflecting boundaries without crossing them, so their triangles
are excluded for image sources.

A source on reflecting planes has no image across them
(``SourcePoint::on_plane_mask``), so sources can have different numbers of
images. Each image records the index of its physical source
(``physical_source_index``), from which ``BuildMaterialHull`` takes its end
material and its excluded triangles.

The cell walk (``ray_tracer="cell_walk"``) does not use the hull. It follows a
path from cell to cell with ``MeshSegmentTracer``
(``framework/mesh/raytrace/mesh_segment_tracer.h``), which computes the exact
interval of the fixed path in each cell and resolves paths through mesh edges
and vertices without moving them. It is built only in that mode, so a
material-hull run neither pays for it nor depends on the cells it accepts. A
path to a physical source that leaves a non-convex domain through a vacuum
boundary gives zero flux there and is counted in a warning. The material-hull
tracer does the same when a path to a physical source has a length in the
exterior material, more than 1e-9 of the path; the count is summed over the
ranks before the warning. The threshold separates a path that only touches the
boundary, whose length in the exterior is round-off, from a path that runs
outside the mesh. A vacuum gap that a path crosses over less than 1e-9 of its
length is therefore taken for a touch, and the path is attenuated as if the gap
were not there.

Ray tracing every cell on several ranks
---------------------------------------

With ``method="ray_trace"`` every cell is traced and corrected, and with the
material-hull tracer this runs on several ranks. The work is split in two.

``TraceNearSourceCell`` computes what a cell needs from ray tracing: the leakage
through its outgoing faces, its projected flux, and the exact integrals of the
cells next to the source. It reads nothing that another cell writes. Each rank
runs it for its own cells, on ``OPENSN_NUM_THREADS`` threads, against its copy
of the hull, in batches of at most 16384 cells. The projected flux of a batch
goes to the flux vector and only the numbers the correction needs, a few per
face and group, are kept for every cell, so a rank holds the ray-traced data of
one batch at a time.

``CorrectCellBalance`` applies the conservation correction to one cell. Its
inputs are the corrected leakage of the cells upwind and a few numbers of the
cell itself: its raw leakages, the integral of its projected flux, its total
cross section and the part of the source emitted into it.
``CorrectRayTracedCells`` gathers these numbers from all ranks on rank 0, where
the cells of the whole mesh are corrected from the source outward: a cell is
ready when the cells upwind of it are done, and among the ready cells the lowest
global id goes first. The scale factors are then sent back to the ranks, which
scale their fluxes. The order depends only on the mesh, so the fluxes, and the
round-off of the totals, do not depend on the partitioning. Rank 0 holds
:math:`O(\text{faces} \times \text{groups})` numbers during the correction,
which is less than the flux moments it gathers to write the output file.

Two more things make the run collective:

- The orientation of a face is decided by the cell with the lower global id. On
  a partition boundary that cell can be a ghost; the rank then decides from the
  ghost's copy of the face, which has the same vertices and therefore the same
  centroid and normal as on the rank that owns it.
- Rank 0 creates and writes the output file. A failure there is rethrown on
  every rank, so that no rank waits for a rank that has stopped.
- The work of a rank on its own cells makes no MPI call: the tracing, the
  projection of the image sources and the accumulation of the moments. A
  failure in it on one rank, such as a path with inconsistent crossings, is
  raised on every rank before the next collective, with the message of the
  lowest failing rank.
- A rank sees only the faces between its own cells, so it cannot tell whether
  the face orientations form a cycle around the source. ``BuildSweepOrdering``
  therefore leaves a cycle to ``CorrectRayTracedCells``, which reports it on
  any number of ranks; without the correction no order is needed and a cycle is
  no error.

The default method keeps its own correction loop, because the corrected leakage
of a near-source cell also feeds the sweep of the bulk cells next to it; it
calls the same ``CorrectCellBalance``, on batches of at most 16384 cells taken
in sweep order. A batch is traced on the threads and corrected before the next
is traced, and only the corrected leakage of a cell is kept, until the last
cell downwind of it has read it. The result does not depend on the batch size:
the cells are corrected in the same order with the same arithmetic.

With ``conservation_correction=False`` the second half is left out.
``KeepRayTracedCells`` replaces ``CorrectRayTracedCells``: each rank stores the
projected flux of its own cells as it is and adds the ray-traced leakage
through the vacuum boundary faces of these cells to the outflow. Nothing is
gathered on rank 0 and no scale factor is sent back. The ranks exchange four
totals only: the fraction of the source emitted into the cells of the source,
which gives the part emitted out of the domain, the two counts of the cells
integrated exactly, and the number of cells. The flux of a cell is computed
from that cell alone, so it does not depend on the partitioning or on the
number of threads.

What is lost is the balance of each cell and, with it, the global balance to
round-off. ``FinalizeBalance`` then reports the source against the removal of
the projected flux and the uncorrected leakage through the boundary, states
that this balance is not expected to close, and does not treat a removal above
the source as an error. What is gained is that the leakage error of a cell is
no longer handed to the cells downwind of it as inflow, where it changes the
scale factor of cells whose projected flux was accurate, and that the pass on
rank 0 over all cells is gone. The switch requires ``method="ray_trace"``:
with the default method the corrected leakage of the near-source cells is the
inflow of the swept cells, and ``CheckConfigurationErrors`` rejects it. The
diagnostics file then has no scale factors and no balance residuals. A
residual of the uncorrected flux would need, for each cell, the leakage of the
cells upwind of it, which on a partition boundary belong to another rank.

Verification
------------

``test/unit/framework/mesh/material_hull_test.cc`` and ``hull_segment_tracer_test.cc``
run at one, two and four ranks. The reference is a description of the materials
on a grid of boxes that shares no code with the tracer: its triangles are written
down directly and the length of a segment in each material is obtained by
clipping the segment against every box. The tests cover segments through hull
vertices and edges, a non-convex region that is entered more than once, an edge
where three materials meet, start points on a facet, end points at a corner of
the domain, a start point far from the origin, a segment in the plane of a
triangle, tracing against every cell face, the cell-by-cell walk of
``RayTracer``, and every quadrature point of a regular mesh whose source is
placed so that some paths pass exactly through mesh edges.

The regression tests in
``test/python/modules/linear_boltzmann_solvers/transport_uncollided`` run the
analytic uncollided problems with both tracers against the same reference
values, compare the two tracers and the two tracer backends directly, and run
``method="ray_trace"`` on one, two and four ranks with the same reference
values.

The variants with ``conservation_correction=False`` check the uncorrected flux
against the analytic references on one, two and four ranks and the balance
that is reported for it; those with ``compare_correction`` also solve with the
correction and require the ratio of the two fluxes to be the same at all nodes
of a cell, to round-off, and its extremes to be the smallest and the largest
scale factor of the corrected solve.
