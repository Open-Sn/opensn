// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_wrappers.h"
#include "modules/linear_boltzmann_solvers/response_evaluator/response_evaluator.h"
#include <pybind11/stl.h>
#include <memory>

namespace opensn
{

// Wrap response evaluator
void
WrapResEval(py::module& response)
{
  // clang-format off
  // response evaluator
  auto res_eval = py::class_<ResponseEvaluator, std::shared_ptr<ResponseEvaluator>>(
    response,
    "ResponseEvaluator",
    R"(
    Response evaluator by folding sources against adjoint solutions.

    Wrapper of :cpp:class:`opensn::ResponseEvaluator`.

    The workflow for this utility is constructed to minimize the file reading necessary for
    evaluations. To begin, one should add all adjoint solutions that are desired for response
    computations as named data sets. Then, one should define the different forward source
    configurations of interest. With this, the user can now iterate over the source
    configurations and convolve them against all available adjoint data sets.
    )"
  );
  res_eval.def(
    py::init(
      [](py::kwargs& params)
      {
        return ResponseEvaluator::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    Construct a response evaluator object.

    This call is collective. Every rank must give the same options, because adding data sets and
    material sources communicates over all ranks.

    Parameters
    ----------
    problem: pyopensn.solver.DiscreteOrdinatesProblem
        A handle to an existing LBS problem.
    options: Dict
        The specification of data sets and forward sources to use. Supported keys:
          - data: List[Dict], default=[]
              Data set specifications, as for :py:meth:`SetDataOptions`.
          - clear_sources: bool, default=False
              If true, clears any existing forward sources.
          - sources: Dict, default={}
              Dictionary describing forward sources. Supported keys:
                - material: List[Dict], default=[]
                    Each dictionary supports:
                      - block_id: int (required)
                          Block id for the material source.
                      - strength: List[float] (required)
                          Group-wise source strength (length must match number of groups).
                - point: List[pyopensn.source.PointSource], default=[]
                    Point source handles.
                - volumetric: List[pyopensn.source.VolumetricSource], default=[]
                    Volumetric source handles.
                - boundary: List[Dict], default=[]
                    Boundary source dictionaries. Each dictionary supports:
                      - name: str (required)
                          Boundary name that identifies the specific boundary.
                      - type: {'isotropic'} (required)
                          Boundary type. Only isotropic boundary sources are supported.
                      - group_strength: List[float] (required)
                          Isotropic incident angular flux per group.

                      A boundary may have only one boundary source.
    )"
  );
  res_eval.def(
    "EvaluateResponse",
    &ResponseEvaluator::EvaluateResponse,
    R"(
    Evaluate a response by folding the currently defined forward sources against the adjoint
    flux moments and angular fluxes of a data set added with ``SetOptions(data=...)`` or
    :py:meth:`SetDataOptions`.

    For adjoint data :math:`\phi^\dagger, \psi^\dagger` this returns
    :math:`R = \int \phi^\dagger q\,dV + W \sum_{n:\,\Omega_n\cdot n < 0} w_n \int_{\partial D}
    |\Omega_n\cdot n| \psi^\dagger_n \psi^{\text{in}}_n\,dA` over the material, point,
    volumetric, and boundary sources. The boundary sum runs over the incoming directions of each
    boundary face, :math:`w_n` is the quadrature weight, and :math:`W` is the sum of the
    quadrature weights (1 for OpenSn quadratures, applied per groupset). For data from a
    fixed-source adjoint solve, this equals the forward response to the adjoint source that
    produced the data, for a forward problem with the same mesh, cross sections, quadrature, and
    vacuum and reflecting boundaries. A k-eigenvalue adjoint has an arbitrary normalization and
    gives no detector response.
    Volumetric sources are integrated with the consistent mass matrix, as in the forward solve.
    Point and volumetric sources are evaluated at the problem's current time, and sources that
    are inactive then are skipped. In RZ geometry the result includes the :math:`2\pi` azimuthal
    factor. This call is collective.

    Parameters
    ----------
    data_name: str
        Name of the data set holding the adjoint flux moments (``flux_moments``) and, for boundary
        sources, adjoint angular fluxes (``angular_fluxes``).

    Returns
    -------
    float
        The response, identical on every rank.

    Raises
    ------
    ValueError
        If no data set has this name.
    RuntimeError
        If the data set lacks the flux moments or angular fluxes the defined sources require.
    )",
    py::arg("data_name")
  );
  res_eval.def(
    "EvaluateSurfaceResponse",
    [](const ResponseEvaluator& self,
       const std::string& fwd_data_name,
       const std::string& adj_data_name,
       const std::vector<std::string>& surfaces)
    {
      py::dict result;
      for (const auto& surface_response :
           self.EvaluateSurfaceResponse(fwd_data_name, adj_data_name, surfaces))
      {
        py::dict parts;
        parts["outgoing"] = surface_response.outgoing;
        parts["incoming"] = surface_response.incoming;
        parts["total"] = surface_response.Total();
        result[py::str(surface_response.name)] = std::move(parts);
      }
      return result;
    },
    R"(
    Evaluate the surface inner products of forward and adjoint surface angular fluxes.

    Both data sets must have been added with ``SetOptions(data=...)`` using the
    ``surface_angular_fluxes`` prefix. Faces are matched by location, so the two data sets may have
    been written by different numbers of ranks and partitions, and neither needs to match the
    partitioning of the current run. Each surface is paired with the tags of the same name in the
    adjoint data, and both data sets must hold the same faces. Faces are not matched across
    surfaces, and the common faces of two different surfaces are not evaluated on their own.

    For a surface :math:`S` with faces :math:`f`, the response carried across it is

    .. math::

       R = W \sum_{f \in S} \sum_{d \in D_f} \mu_{f,d}\, w_d \sum_{ij} M_{f,ij} \sum_g
           \psi_{f,i,d,g}\, \psi^\dagger_{f,j,d,g},

    with :math:`\mu_{f,d} = \Omega_d \cdot n_f`, :math:`w_d` the quadrature weight, :math:`W` the
    sum of the quadrature weights (1 for OpenSn quadratures, applied per groupset),
    :math:`M_{f,ij}` the mass matrix of face :math:`f`, and :math:`\psi_{f,i,d,g}` and
    :math:`\psi^\dagger_{f,j,d,g}` the forward and adjoint angular fluxes at nodes :math:`i` and
    :math:`j` of face :math:`f`.

    For a boundary, :math:`n_f` is the outward normal and :math:`D_f` holds every direction. For the
    outflow directions (:math:`\mu_{f,d} > 0`), the forward flux is that of the face's cell and the
    adjoint flux is the adjoint boundary-condition value (0 for a vacuum boundary), which is upwind
    for the adjoint because it travels along :math:`-\Omega_d`. For the inflow directions, the
    forward flux is the forward boundary-condition value (0 for a vacuum boundary) and the adjoint
    flux that of the face's cell. This is the boundary term of the discrete adjoint identity, so a
    boundary response is exact for the discretization, like an interior surface response: its
    ``outgoing`` part is the response to the particles leaving through the boundary (for a
    detector outside the domain, represented by an adjoint boundary source, the detector
    response), and its ``incoming`` part minus the response to a forward boundary source on it.
    On a reflecting boundary both sides use the reflected angular flux of the final iterate, so its
    response is zero to the iteration tolerance.

    The surface files record whether each tag is a boundary or one side of an interior surface,
    so a boundary is evaluated as a boundary whatever its name, including names ending in ``_u``
    or ``_d``.

    An interior surface is stored under tags ``<name>_u`` and ``<name>_d``, one per side. Its faces
    are those of the ``_u`` side, each matched to the ``_d`` face at the same location; the forward
    and adjoint data must orient the two sides of every face alike, or the surface is rejected.
    :math:`n_f` is the outward normal of the side the surface is requested by: the ``_u`` normal for
    ``<name>`` or ``<name>_u`` (for a planar surface, the positive axis), and the ``_d`` normal for
    ``<name>_d``, which gives the same response with the opposite sign. :math:`D_f` holds every
    direction. The forward flux is taken from the side of the face upwind of :math:`\Omega_d`, the
    side it leaves. The adjoint flux is taken from the downwind side, which is upwind for the
    adjoint because it travels along :math:`-\Omega_d`.

    When an interior surface separates the forward source from the detector (the region the adjoint
    source scores), its response equals the detector response if :math:`n_f` points from the source
    side to the detector side, and the negative of it otherwise. Request the surface by the tag of
    the side the source is on to get the positive value: ``<name>_u`` when the source is on the
    ``_u`` side, the side of the cells that write ``_u`` (the negative side of a planar surface),
    and ``<name>_d`` when it is on the ``_d`` side. If the source and detector both lie entirely on
    the same side, the total is zero. For extended sources and detectors, split each into its parts
    on the two sides. Along the ``_u`` normal, the total is the response of the ``_d``-side detector
    to the ``_u``-side source minus the response of the ``_u``-side detector to the ``_d``-side
    source.

    These identities need the surface to separate the source from the detector by itself. A
    logical-volume surface that reaches the exterior boundary omits the boundary faces of its inside
    cells, so they hold only where that omitted part contributes nothing: on a boundary that is
    vacuum, or reflecting, in both the forward and the adjoint problem. A prescribed incoming flux
    there, forward or adjoint, can make the omitted part nonzero, and the response along the
    written faces can then differ from the detector response by it.

    Each response is split by the sign of :math:`\mu_{f,d}`: ``outgoing`` sums the directions
    with :math:`\mu_{f,d} > 0`, which cross along :math:`n_f`, and ``incoming`` those with
    :math:`\mu_{f,d} < 0`, which cross back; ``total`` is their sum, :math:`R`. For an interior
    surface ``x20`` requested along its ``_u`` normal (+x), ``outgoing`` is the part carried in the
    +x direction and ``incoming`` minus the part carried in the -x direction. Requested as
    ``x20_d``, the two parts swap and change sign.

    Forward and adjoint directions are paired by equal direction vectors, and the nodes of matched
    faces by location. The responses are also logged at verbosity 1. This call is collective.
    The adjoint data must come from an adjoint problem, which OpenSn supports only in Cartesian
    geometry, so surface responses are not available for curvilinear (RZ) problems.

    Parameters
    ----------
    fwd_data_name: str
        Name of the forward data set. It must have been written from a forward problem.
    adj_data_name: str
        Name of the adjoint data set. It must have been written from an adjoint problem.
    surfaces: List[str], default=[]
        Surfaces to evaluate: boundary names, and interior surface names, bare (``<name>``, along
        the ``_u`` normal) or with the tag of the side whose normal to use (``<name>_u`` or
        ``<name>_d``). Each surface may be requested once, under one of its names. If empty, every
        surface in the forward data is evaluated, in name order, interior surfaces along their
        ``_u`` normals.

    Returns
    -------
    Dict[str, Dict[str, float]]
        For each surface, under the name it was requested by and in the requested order, a
        dictionary with keys ``outgoing``, ``incoming``, and ``total`` (their sum, the response
        carried across the surface). Sum the ``total`` values to combine surfaces.

    Raises
    ------
    ValueError
        If a data set or surface is unknown, a surface is requested more than once, a required tag
        is missing from the adjoint data or recorded there as a different kind of surface, or the
        data sets have incompatible quadratures, groupsets, adjoint flags, or face keys.
    RuntimeError
        If the forward and adjoint data do not cover the same faces.
    )",
    py::arg("fwd_data_name"),
    py::arg("adj_data_name"),
    py::arg("surfaces") = std::vector<std::string>{}
  );
  res_eval.def(
    "SetOptions",
    [](ResponseEvaluator& self, py::kwargs& params)
    {
      InputParameters input = ResponseEvaluator::GetOptionsBlock();
      input.AssignParameters(kwargs_to_param_block(params));
      self.SetOptions(input);
    },
    R"(
    Set options for the response evaluator for adding data sets and defining forward sources.

    This call is collective. Every rank must give the same options, because adding data sets and
    material sources communicates over all ranks.

    Parameters
    ----------
    data: List[Dict], default=[]
        A list of dictionaries containing data set specifications, each as accepted by
        :py:meth:`SetDataOptions`.
    clear_sources: bool, default=False
        A flag to clear existing sources.
    sources: Dict, default={}
        Dictionary describing forward sources. Supported keys:
          - material: List[Dict], default=[]
              Each dictionary supports:
                - block_id: int (required)
                    Block id for the material source.
                - strength: List[float] (required)
                    Group-wise source strength (length must match number of groups).
          - point: List[pyopensn.source.PointSource], default=[]
              Point source handles.
          - volumetric: List[pyopensn.source.VolumetricSource], default=[]
              Volumetric source handles.
          - boundary: List[Dict], default=[]
              Boundary source dictionaries. Each dictionary supports:
                - name: str (required)
                    Boundary name that identifies the specific boundary.
                - type: {'isotropic'} (required)
                    Boundary type. Only isotropic boundary sources are supported.
                - group_strength: List[float] (required)
                    Isotropic incident angular flux per group.

                A boundary may have only one boundary source.
    )"
    );
  res_eval.def(
    "ClearForwardSources",
    &ResponseEvaluator::ClearForwardSources,
    "Clear the existing forward sources from the response evaluator."
  );
  res_eval.def(
    "SetDataOptions",
    [](ResponseEvaluator& self, py::kwargs& params)
    {
      InputParameters input = ResponseEvaluator::GetDataOptionsBlock();
      input.AssignParameters(kwargs_to_param_block(params));
      self.SetDataOptions(input);
    },
    R"(
    Add a named data set to the response evaluator. This call is collective.

    Parameters
    ----------
    name: str (required)
        Data set name used by :py:meth:`EvaluateResponse` and :py:meth:`EvaluateSurfaceResponse`.
        It must not already be in use.
    file_prefixes: Dict (required)
        Prefix map with optional keys:
          - flux_moments: str
              Prefix for the adjoint flux-moment files that :py:meth:`EvaluateResponse` folds
              against the forward sources.
          - angular_fluxes: str
              Prefix for the adjoint angular-flux files needed for boundary sources.

              Like the surface files, flux-moment and angular-flux files that record their number
              of files (``num_partitions``) may have been written by any number of ranks with any
              partitioning of the same mesh. Sets written before that number was recorded must
              be read with the rank count that wrote them. Each rank of this run receives the
              values of its own cells and evaluates its part of the response.
          - surface_angular_fluxes: str
              Prefix for the files written by ``WriteSurfaceAngularFluxes``, used by
              :py:meth:`EvaluateSurfaceResponse`. All files of the prefix are read, whatever
              number of ranks wrote them, and their faces are distributed over the current ranks.

        For all three prefixes, a rank may read files that other ranks wrote, possibly on other
        nodes, so the files must be on a file system that every rank can access, or each file
        staged where the rank that reads it can open it; see
        :ref:`userguide_transport_state_files`.
        Flux-moment and angular-flux files must also match the problem's quadrature and groups.
        Adjoint data must be in physical orientation, as written after its solver finished.
        Forward data is also accepted.
    surfaces: List[str], default=[]
        Surfaces to read. Required with ``surface_angular_fluxes``, and rejected without it. Each
        entry is a boundary name or an interior surface name, which reads both stored sides
        ``<name>_u`` and ``<name>_d``. A single side's tag is rejected unless its other side is
        also requested, because a surface response needs both sides.

    Raises
    ------
    ValueError
        If the name is already used, or ``surfaces`` and ``surface_angular_fluxes`` are not given
        together.
    RuntimeError
        On every rank, if a file cannot be read, does not match the problem, or holds adjoint data
        in solver orientation, if the files of a set record different write identifiers or
        solution provenance (roles, adjoint orientations, or whether they record them), or if a
        local cell is in no file.
    )"
  );
  res_eval.def(
    "SetSourceOptions",
    [](ResponseEvaluator& self, py::kwargs& params)
    {
      InputParameters input = ResponseEvaluator::GetSourceOptionsBlock();
      input.AssignParameters(kwargs_to_param_block(params));
      self.SetSourceOptions(input);
    },
    R"(
    Add forward sources from the options block to the response evaluator.

    This call is collective. Every rank must add the same sources in the same order, because a
    material source counts its cells over all ranks.

    Parameters
    ----------
    material: List[Dict], default=[]
        Each dictionary supports:
          - block_id: int (required)
              Block id for the material source.
          - strength: List[float] (required)
              Group-wise source strength (length must match number of groups).
    point: List[pyopensn.source.PointSource], default=[]
        Point source handles.
    volumetric: List[pyopensn.source.VolumetricSource], default=[]
        Volumetric source handles.
    boundary: List[Dict], default=[]
        Boundary source dictionaries. Each dictionary supports:
          - name: str (required)
              Boundary name that identifies the specific boundary.
          - type: {'isotropic'} (required)
              Boundary type. Only isotropic boundary sources are supported.
          - group_strength: List[float] (required)
              Isotropic incident angular flux per group.

          A boundary may have only one boundary source.
    )"
  );
  // clang-format on
}

// Wrap the response components of OpenSn
void
py_response(py::module& pyopensn)
{
  py::module response = pyopensn.def_submodule("response", "Response module.");
  WrapResEval(response);
}

} // namespace opensn
