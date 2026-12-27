// SPDX-FileCopyrightText: 2025 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "python/lib/py_wrappers.h"
#include <pybind11/functional.h>
#include "framework/logging/log.h"
#include <pybind11/stl.h>
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include "framework/utils/collective_error.h"
#include "framework/field_functions/field_function_grid_based.h"
#include "framework/math/spatial_weight_function.h"
#include "framework/mesh/logical_volume/logical_volume.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/discrete_ordinates_keigen_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/cmfd_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/scdsa_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/acceleration/smm_acceleration.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_curvilinear_problem/discrete_ordinates_curvilinear_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/uncollided_problem/uncollided_problem.h"
#include "modules/linear_boltzmann_solvers/uncollided_problem/uncollided_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/transient_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/steady_state_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/nl_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/solvers/pi_keigen_solver.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/io/lbs_problem_io.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/lbs_problem.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/compute/lbs_compute.h"
#include "modules/solver.h"
#include <pybind11/numpy.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <string>
#include <span>
#include <utility>
#include <vector>

namespace opensn
{

namespace
{

/// Converts a balance table to the dictionary returned by ComputeBalanceTable.
py::dict
BalanceTableToDict(const BalanceTable& table)
{
  py::dict values;
  values["absorption_rate"] = table.absorption_rate;
  if (table.inactive_transfer_rate.has_value())
    values["inactive_transfer_rate"] = table.inactive_transfer_rate.value();
  values["production_rate"] = table.production_rate;
  values["inflow_rate"] = table.inflow_rate;
  values["outflow_rate"] = table.outflow_rate;
  // The standard balance omits CSDA deposition, so it is misleading for CSDA runs.
  if (not table.csda_particle_balance.has_value())
    values["balance"] = table.balance;
  if (table.csda_particle_deposition_rate.has_value())
    values["csda_particle_deposition_rate"] = table.csda_particle_deposition_rate.value();
  if (table.csda_particle_balance.has_value())
    values["csda_particle_balance"] = table.csda_particle_balance.value();
  if (table.csda_energy_production_rate.has_value())
    values["csda_energy_production_rate"] = table.csda_energy_production_rate.value();
  if (table.csda_energy_inflow_rate.has_value())
    values["csda_energy_inflow_rate"] = table.csda_energy_inflow_rate.value();
  if (table.csda_energy_outflow_rate.has_value())
    values["csda_energy_outflow_rate"] = table.csda_energy_outflow_rate.value();
  if (table.csda_energy_balance.has_value())
    values["csda_energy_balance"] = table.csda_energy_balance.value();
  if (table.initial_inventory.has_value())
    values["initial_inventory"] = table.initial_inventory.value();
  if (table.final_inventory.has_value())
    values["final_inventory"] = table.final_inventory.value();
  if (table.predicted_inventory_change.has_value())
    values["predicted_inventory_change"] = table.predicted_inventory_change.value();
  if (table.actual_inventory_change.has_value())
    values["actual_inventory_change"] = table.actual_inventory_change.value();
  if (table.inventory_residual.has_value())
    values["inventory_residual"] = table.inventory_residual.value();
  if (table.uncollided_outflow_rate.has_value())
    values["uncollided_outflow_rate"] = table.uncollided_outflow_rate.value();
  return values;
}

/**
 * Returns a read-only view of the local flux-moment vector `phi` in [node][moment][group] order.
 * With one groupset that is the storage order and the view aliases `phi`; otherwise the view owns a
 * reordered copy.
 */
py::memoryview
FluxMomentsView(const LBSProblem& problem, std::span<const double> phi)
{
  const auto& layout = problem.GetFluxMomentLayout();
  if (layout.IsNodeMomentGroupOrder())
    return make_readonly_memoryview(phi.data(), phi.size());
  const auto ordered = layout.ToNodeMomentGroupOrder(phi);
  py::array_t<double> array(static_cast<py::ssize_t>(ordered.size()), ordered.data());
  array.attr("setflags")(py::arg("write") = false);
  return {array};
}

/// The dictionary of one surface angular-flux entry, with its `mapping` and `data` dictionaries.
py::dict
SurfaceFluxEntry(const DiscreteOrdinatesProblemIO::SurfaceAngularFlux& surface_flux,
                 py::object mapping,
                 py::dict data)
{
  py::dict entry;
  entry["groupset_id"] = surface_flux.groupset_id;
  entry["adjoint"] = surface_flux.adjoint;
  entry["num_partitions"] = surface_flux.num_partitions;
  entry["num_directions"] = surface_flux.num_directions;
  entry["num_groups"] = surface_flux.num_groups;
  entry["first_group"] = surface_flux.first_group;
  entry["file_set_id"] = surface_flux.file_set_id;
  entry["interior"] = surface_flux.interior;
  entry["surface_name"] = surface_flux.surface_name;
  entry["mapping"] = std::move(mapping);
  entry["data"] = std::move(data);
  return entry;
}

/**
 * Convert surface angular fluxes, as returned by ReadSurfaceAngularFluxes or
 * GetSurfaceAngularFluxes, to a list of dictionaries, one per entry.
 */
py::list
SurfaceAngularFluxesToList(
  const std::vector<DiscreteOrdinatesProblemIO::SurfaceAngularFlux>& surface_fluxes)
{
  py::list result;
  for (const auto& surface_flux : surface_fluxes)
  {
    const auto& surface_map = *surface_flux.mapping;
    py::dict mapping;
    mapping["cell_ids"] = surface_map.cell_ids;
    mapping["num_face_nodes"] = surface_map.num_face_nodes;
    mapping["cell_map"] = surface_map.cell_map;
    mapping["centroid_origin"] = surface_map.centroid_origin;
    mapping["centroid_spacing"] = surface_map.centroid_spacing;
    mapping["nodes_x"] = surface_map.nodes_x;
    mapping["nodes_y"] = surface_map.nodes_y;
    mapping["nodes_z"] = surface_map.nodes_z;
    mapping["normals"] = surface_map.normals;
    mapping["fe_shape"] = surface_map.fe_shape;
    mapping["M_ij"] = surface_map.mass_matrix;

    py::dict data;
    data["omega"] = surface_flux.data.omega;
    data["weights"] = surface_flux.data.weights;
    data["psi"] = surface_flux.data.psi;
    data["upwind_psi"] = surface_flux.data.upwind_psi;

    result.append(SurfaceFluxEntry(surface_flux, std::move(mapping), std::move(data)));
  }
  return result;
}

/// A capsule that owns `object` and deletes it when Python frees the capsule.
template <typename X>
py::capsule
OwningCapsule(std::unique_ptr<X> object)
{
  py::capsule capsule(
    object.get(), [](void* pointer) { const std::unique_ptr<X> owned(static_cast<X*>(pointer)); });
  // The capsule owns the object from here.
  [[maybe_unused]] const X* released = object.release();
  return capsule;
}

/// A 1-D NumPy array that takes over the buffer of `values` without copying it.
template <typename T>
py::array_t<T>
MoveToArray(std::vector<T>&& values)
{
  auto holder = std::make_unique<std::vector<T>>(std::move(values));
  const auto size = static_cast<py::ssize_t>(holder->size());
  const T* data = holder->data();
  // The capsule frees the vector with the last array that uses it.
  const auto owner = OwningCapsule(std::move(holder));
  return py::array_t<T>({size}, {static_cast<py::ssize_t>(sizeof(T))}, data, owner);
}

/// A read-only 1-D NumPy view of `size` values at `data`, kept alive by `owner`.
template <typename T>
py::array_t<T>
SharedMapView(const T* data, const std::size_t size, const py::capsule& owner)
{
  py::array_t<T> array(
    {static_cast<py::ssize_t>(size)}, {static_cast<py::ssize_t>(sizeof(T))}, data, owner);
  array.attr("setflags")(py::arg("write") = false);
  return array;
}

/**
 * Convert surface angular fluxes to a list of dictionaries with NumPy arrays, in the layout of
 * SurfaceAngularFluxesToList. The angular-flux data and quadrature become arrays that take over the
 * buffers of `surface_fluxes` without copying them. The mapping arrays are read-only views of the
 * shared surface map, which they keep alive, and the entries of a tag share its arrays and
 * 'cell_map'.
 */
py::list
SurfaceAngularFluxesToArrays(
  std::vector<DiscreteOrdinatesProblemIO::SurfaceAngularFlux> surface_fluxes)
{
  using SurfaceMap = DiscreteOrdinatesProblemIO::SurfaceMap;
  using SharedMap = std::shared_ptr<const SurfaceMap>;

  // The mapping of each surface map, built once and shallow-copied into each entry.
  std::map<const SurfaceMap*, py::dict> mappings;
  py::list result;
  for (auto& surface_flux : surface_fluxes)
  {
    const auto& shared_map = surface_flux.mapping;
    auto found = mappings.find(shared_map.get());
    if (found == mappings.end())
    {
      const auto owner = OwningCapsule(std::make_unique<SharedMap>(shared_map));
      const auto View = [&owner](const auto& values)
      { return SharedMapView(values.data(), values.size(), owner); };
      const auto& surface_map = *shared_map;
      py::dict mapping;
      mapping["cell_ids"] = View(surface_map.cell_ids);
      mapping["num_face_nodes"] = View(surface_map.num_face_nodes);
      mapping["cell_map"] = surface_map.cell_map;
      mapping["centroid_origin"] = View(surface_map.centroid_origin);
      mapping["centroid_spacing"] = surface_map.centroid_spacing;
      mapping["nodes_x"] = View(surface_map.nodes_x);
      mapping["nodes_y"] = View(surface_map.nodes_y);
      mapping["nodes_z"] = View(surface_map.nodes_z);
      mapping["normals"] = View(surface_map.normals);
      mapping["fe_shape"] = View(surface_map.fe_shape);
      mapping["M_ij"] = View(surface_map.mass_matrix);
      found = mappings.emplace(shared_map.get(), std::move(mapping)).first;
    }

    py::dict data;
    data["omega"] = MoveToArray(std::move(surface_flux.data.omega));
    data["weights"] = MoveToArray(std::move(surface_flux.data.weights));
    data["psi"] = MoveToArray(std::move(surface_flux.data.psi));
    data["upwind_psi"] = MoveToArray(std::move(surface_flux.data.upwind_psi));

    result.append(SurfaceFluxEntry(surface_flux, found->second.attr("copy")(), std::move(data)));
  }
  return result;
}

/// Convert surface angular fluxes to Python lists, or to NumPy arrays when `as_numpy` is true.
py::list
SurfaceAngularFluxesToPython(
  std::vector<DiscreteOrdinatesProblemIO::SurfaceAngularFlux>&& surface_fluxes, const bool as_numpy)
{
  if (as_numpy)
    return SurfaceAngularFluxesToArrays(std::move(surface_fluxes));
  return SurfaceAngularFluxesToList(surface_fluxes);
}

} // namespace

// Wrap problem
void
WrapProblem(py::module& slv)
{
  // clang-format off
  // problem base
  auto problem = py::class_<Problem, std::shared_ptr<Problem>>(
    slv,
    "Problem",
    R"(
    Base class for all problems.

    Wrapper of :cpp:class:`opensn::Problem`.
    )"
  );
  // clang-format on
}

// Wrap solver
void
WrapSolver(py::module& slv)
{
  // clang-format off
  // solver base
  auto solver = py::class_<Solver, std::shared_ptr<Solver> >(
    slv,
    "Solver",
    R"(
    Base class for all solvers.

    Wrapper of :cpp:class:`opensn::Solver`.
    )"
  );
  solver.def(
    "Initialize",
    &Solver::Initialize,
    R"(
    Initialize the solver.

    Solvers check that the problem is in a supported state (for example, steady-state mode
    without external sources for the k-eigenvalue solvers) and raise ``ValueError``
    otherwise. Setup and post-setup validation must both succeed. Calling ``Initialize``
    again clears the previous initialized state first.

    For MPI transport solvers, this is a collective operation and must be called on all ranks.
    )"
  );
  solver.def(
    "Execute",
    &Solver::Execute,
    R"(
    Execute the solver.

    The problem's current state and the solver's requirements are checked first, so changes
    made to the problem after ``Initialize`` (for example a mode switch or ``SetXSMap``) are
    validated before they are used. ``Initialize`` must be called before ``Execute``.

    For MPI transport solvers, this is a collective operation and must be called on all ranks.
    )"
  );
  solver.def(
    "Advance",
    &Solver::Advance,
    R"(
    Advance the solver by one step.

    Changes made to the problem since the last step are checked as in ``Execute``.
    ``Initialize`` must be called first. Solver classes that do not implement stepping
    leave the state unchanged and log that ``Advance`` is unsupported.

    For MPI transport solvers, this is a collective operation and must be called on all ranks.
    )"
  );
  // clang-format on
}

// Wrap LBS solver
void
WrapLBS(py::module& slv)
{
  // clang-format off
  // LBS problem
  auto lbs_problem = py::class_<LBSProblem, std::shared_ptr<LBSProblem>, Problem>(
    slv,
    "LBSProblem",
    R"(
    Base class for all linear Boltzmann problems.

    Wrapper of :cpp:class:`opensn::LBSProblem`.
    )"
  );
  lbs_problem.def(
    "GetScalarFluxFieldFunction",
    [](LBSProblem& self, bool only_scalar_flux)
    {
      py::list field_function_list_per_group;
      for (unsigned int group = 0; group < self.GetNumGroups(); group++)
      {
        if (only_scalar_flux)
        {
          field_function_list_per_group.append(self.CreateScalarFluxFieldFunction(group, 0));
        }
        else
        {
          py::list field_function_list_per_moment;
          for (unsigned int moment = 0; moment < self.GetNumMoments(); moment++)
          {
            field_function_list_per_moment.append(self.CreateScalarFluxFieldFunction(group, moment));
          }
          field_function_list_per_group.append(field_function_list_per_moment);
        }
      }
      return field_function_list_per_group;
    },
    R"(
    Return scalar-flux or flux-moment field functions grouped by energy group.

    Parameters
    ----------
    only_scalar_flux : bool, default=True
        If True, returns only the zeroth moment (scalar flux) field function for each group.
        If False, returns all moment field functions for each group.

    Returns
    -------
    Union[List[pyopensn.fieldfunc.FieldFunctionGridBased], List[List[pyopensn.fieldfunc.FieldFunctionGridBased]]]
        If ``only_scalar_flux=True``:
        ``result[g]`` is the scalar-flux field function for group ``g``.

        If ``only_scalar_flux=False``:
        ``result[g][m]`` is the field function for group ``g`` and moment ``m``.

    Notes
    -----
    Field functions are created on demand from the current solver state.

    The returned field functions are snapshots of the solver state at creation time; they are not
    refreshed automatically if the solver state changes.

    They support ``CanUpdate()`` and ``Update()`` while their owning problem is still alive.
    Calling ``Update()`` explicitly refreshes the same field-function object from the solver's
    latest state.

    Calling ``GetScalarFluxFieldFunction(only_scalar_flux=False)`` creates all requested
    moments from the current ``phi`` iterate at the time of the call.

    In the nested form (``only_scalar_flux=False``), the moment index varies fastest
    within each group (inner index = moment, outer index = group).
    )",
    py::arg("only_scalar_flux") = true
  );
  lbs_problem.def(
    "CreateFieldFunction",
    static_cast<std::shared_ptr<FieldFunctionGridBased> (LBSProblem::*)(
      const std::string&, const std::string&, double)>(&LBSProblem::CreateFieldFunction),
    R"(
    Create a named scalar field function derived from a 1D XS or ``power``.

    Parameters
    ----------
    name : str
        Name to assign to the returned field function.
    xs_name : str
        Built-in 1D XS name, custom XS name, or the special value ``power``.
        CSDA-enabled discrete-ordinates problems also support
        ``csda_energy_deposition``, ``cepxs_energy_deposition``,
        ``csda_charge_deposition``,
        ``csda_charge_deposition_term``, and
        ``csda_charge_deposition_term_cellavg``. When CSDA is enabled,
        ``energy_deposition`` is an alias for the conservative
        ``csda_energy_deposition``. ``cepxs_energy_deposition`` preserves the
        imported CEPXS response plus the CSDA energy-space contribution.
    power_normalization_target : float, default=-1.0
        If positive, scale the derived field function so that the raw power field would
        integrate to this total power. Must be finite.

    Notes
    -----
    The returned field function is created on demand from the current scalar-flux iterate.
    For ordinary XS names this computes ``sum_g xs[g] * phi_g`` at each node.

    The returned field function is a snapshot of the solver state at creation time; it is not
    refreshed automatically if the solver state changes. It supports ``CanUpdate()`` and
    ``Update()`` while its owning problem is still alive. Calling ``Update()`` explicitly
    recomputes the same field function from the solver's latest state.

    If ``xs_name == "power"``, the same power-generation formula used elsewhere by the solver
    is applied on demand.

    CSDA deposition fields are derived from the current scalar flux and terminal
    charged-particle current information. They should normally be created after the
    CSDA solve has converged.

    If ``power_normalization_target > 0``, the returned field function is scaled using the power
    implied by the current scalar flux. This scaling affects only the returned field function;
    it does not mutate the solver's internal ``phi`` vectors.

    The returned field function is a fresh object created for this call. It is not
    automatically updated by later solves or timesteps.
    )",
    py::arg("name"),
    py::arg("xs_name"),
    py::arg("power_normalization_target") = -1.0
  );
  lbs_problem.def(
    "ComputeFieldFunctionPowerScaleFactor",
    &LBSProblem::ComputeFieldFunctionPowerScaleFactor,
    R"(
    Compute the scale factor that would normalize the current scalar flux's total power to a
    target value.

    This is a collective operation and must be called on all MPI ranks.

    Parameters
    ----------
    power_normalization_target : float
        Target total power (must be finite and positive). The returned factor is
        ``power_normalization_target / global_total_power``, where ``global_total_power`` is the
        same MPI-reduced, kappa-weighted total power ``CreateFieldFunction(..., "power", ...)``
        and the ``power`` field function use.

    Notes
    -----
    This does not mutate any solver state. It is the same scale factor
    ``CreateFieldFunction(..., "power", power_normalization_target)`` applies internally, exposed
    directly so callers can apply it to their own derived quantities (e.g. postprocessor output)
    without needing a field function.
    )",
    py::arg("power_normalization_target")
  );
  lbs_problem.def(
    "GetTime",
    &LBSProblem::GetTime,
    R"(
    Get the current simulation time in seconds.
    )"
  );
  lbs_problem.def(
    "GetTimeStep",
    &LBSProblem::GetTimeStep,
    R"(
    Get the current timestep size.
    )"
  );
  lbs_problem.def(
    "ComputeFissionRate",
    [](LBSProblem& self, const std::string& scalar_flux_iterate)
    {
      const GroupsetBlockedVector* phi_ptr = nullptr;
      if (scalar_flux_iterate == "old")
      {
        phi_ptr = &self.GetPhiOldLocal();
      }
      else if (scalar_flux_iterate == "new")
      {
        phi_ptr = &self.GetPhiNewLocal();
      }
      else
      {
        throw std::invalid_argument("Unknown scalar_flux_iterate value: \"" + scalar_flux_iterate + "\".");
      }
      return ComputeFissionRate(self, phi_ptr->ConstBlocks());
    },
    R"(
    Computes the total fission rate.

    Parameters
    ----------
    scalar_flux_iterate : {'old', 'new'}
        Specifies which scalar flux vector to use in the calculation.
            - 'old': Use the previous scalar flux iterate.
            - 'new': Use the current scalar flux iterate.

    Returns
    -------
    float
        The total fission rate, integrated over the physical volume. In RZ and 1D spherical
        geometry the integral covers the full revolution (factors of 2*pi and 4*pi). In adjoint
        mode it is :math:`\sum_g \sigma_{f,g} \phi^\dagger_g` of the adjoint flux.

    Raises
    ------
    ValueError
        If `scalar_flux_iterate` is not 'old' or 'new'.
    )",
    py::arg("scalar_flux_iterate")
  );
  lbs_problem.def(
    "ComputeFissionProduction",
    [](LBSProblem& self, const std::string& scalar_flux_iterate)
    {
      const GroupsetBlockedVector* phi_ptr = nullptr;
      if (scalar_flux_iterate == "old")
      {
        phi_ptr = &self.GetPhiOldLocal();
      }
      else if (scalar_flux_iterate == "new")
      {
        phi_ptr = &self.GetPhiNewLocal();
      }
      else
      {
        throw std::invalid_argument("Unknown scalar_flux_iterate value: \"" + scalar_flux_iterate + "\".");
      }
      return ComputeFissionProduction(self, phi_ptr->ConstBlocks());
    },
    R"(
    Computes the total fission production (nu*fission).

    Parameters
    ----------
    scalar_flux_iterate : {'old', 'new'}
        Specifies which scalar flux vector to use in the calculation.
            - 'old': Use the previous scalar flux iterate.
            - 'new': Use the current scalar flux iterate.

    Returns
    -------
    float
        The total fission production, integrated over the physical volume. In RZ and 1D spherical
        geometry the integral covers the full revolution (factors of 2*pi and 4*pi). In adjoint
        mode the fission operator is transposed, so this is the integral of the adjoint fission
        source, :math:`\sum_g \nu\sigma_{f,g} \sum_{g'} \chi_{g'} \phi^\dagger_{g'}` for a
        fission spectrum.

    Raises
    ------
    ValueError
        If `scalar_flux_iterate` is not 'old' or 'new'.
    )",
    py::arg("scalar_flux_iterate")
  );
  lbs_problem.def(
    "GetPhiOldLocal",
    [](LBSProblem& self)
    {
      return FluxMomentsView(self, std::as_const(self.GetPhiOldLocal()).Data());
    },
    R"(
    Get the previous flux-moment iterate on this rank.

    Returns
    -------
    memoryview
        Read-only view of the local old flux moments: one ``float`` per local node, moment,
        and group, in node-major, then moment, then group order. Local nodes are numbered cell
        by cell in local cell order, so ``numpy.asarray(view).reshape(-1, num_groups)`` gives
        one row per node and moment.

    Notes
    -----
    For a problem with one groupset the view aliases the solver's storage without copying it.
    With several groupsets the solver stores each groupset separately, so the view holds a
    reordered copy taken when this method is called. In both cases, call this method again after
    a solve, or after a call that reconfigures the problem (such as changing boundary options,
    the mode, adjoint mode, or cross sections), instead of reusing an earlier view: such a call
    can move the storage, which leaves an earlier aliasing view invalid.
    )"
  );
  lbs_problem.def(
    "GetPhiNewLocal",
    [](LBSProblem& self)
    {
      return FluxMomentsView(self, std::as_const(self.GetPhiNewLocal()).Data());
    },
    R"(
    Get the current flux-moment iterate on this rank.

    Returns
    -------
    memoryview
        Read-only view of the local new flux moments: one ``float`` per local node, moment,
        and group, in node-major, then moment, then group order. Local nodes are numbered cell
        by cell in local cell order, so ``numpy.asarray(view).reshape(-1, num_groups)`` gives
        one row per node and moment.

    Notes
    -----
    For a problem with one groupset the view aliases the solver's storage without copying it.
    With several groupsets the solver stores each groupset separately, so the view holds a
    reordered copy taken when this method is called. In both cases, call this method again after
    a solve, or after a call that reconfigures the problem (such as changing boundary options,
    the mode, adjoint mode, or cross sections), instead of reusing an earlier view: such a call
    can move the storage, which leaves an earlier aliasing view invalid.
    )"
  );
  lbs_problem.def(
    "GetLocalCellData",
    [](const LBSProblem& self)
    {
      const auto& grid = *self.GetGrid();
      const auto& discretization = self.GetSpatialDiscretization();
      const auto& unit_cell_matrices = self.GetUnitCellMatrices();
      const auto& cells = grid.GetLocalCells();
      const auto num_cells = static_cast<py::ssize_t>(cells.size());
      // The unit cell matrices omit the angular extent of curvilinear cells (2*pi in RZ, 4*pi
      // in 1D spherical geometry); the exported matrices give physical volume integrals.
      const double measure_scale = IntegralMeasureScale(grid.GetCoordinateSystem());

      py::ssize_t num_nodes = 0;
      for (const auto& cell : cells)
        num_nodes += static_cast<py::ssize_t>(discretization.GetCellNumNodes(*cell));

      py::array_t<std::int64_t> global_ids(num_cells);
      py::array_t<std::int64_t> block_ids(num_cells);
      py::array_t<std::int64_t> num_cell_nodes(num_cells);
      py::array_t<double> node_locations({num_nodes, py::ssize_t{3}});
      // One matrix per cell: the cells of a mesh with mixed cell types have different numbers
      // of nodes, so the matrices cannot share one array.
      py::list mass_matrices(num_cells);
      auto ids = global_ids.mutable_unchecked<1>();
      auto blocks = block_ids.mutable_unchecked<1>();
      auto counts = num_cell_nodes.mutable_unchecked<1>();
      auto locations = node_locations.mutable_unchecked<2>();

      py::ssize_t node = 0;
      py::ssize_t c = 0;
      for (const auto& cell : cells)
      {
        ids(c) = static_cast<std::int64_t>(cell->global_id);
        blocks(c) = static_cast<std::int64_t>(cell->block_id);
        const auto& cell_nodes = discretization.GetCellNodeLocations(*cell);
        counts(c) = static_cast<std::int64_t>(cell_nodes.size());
        for (const auto& point : cell_nodes)
        {
          locations(node, 0) = point.x;
          locations(node, 1) = point.y;
          locations(node, 2) = point.z;
          ++node;
        }
        const auto& mass = unit_cell_matrices[cell->local_id].intV_shapeI_shapeJ;
        OpenSnLogicalErrorIf(mass.Rows() != cell_nodes.size() or
                               mass.Columns() != cell_nodes.size(),
                             "GetLocalCellData: mass matrix size differs from the node count.");
        const auto n = static_cast<py::ssize_t>(cell_nodes.size());
        py::array_t<double> cell_mass({n, n});
        auto entries = cell_mass.mutable_unchecked<2>();
        for (py::ssize_t i = 0; i < n; ++i)
          for (py::ssize_t j = 0; j < n; ++j)
            entries(i, j) = measure_scale * mass(i, j);
        mass_matrices[c] = std::move(cell_mass);
        ++c;
      }

      py::dict data;
      data["global_ids"] = global_ids;
      data["block_ids"] = block_ids;
      data["num_cell_nodes"] = num_cell_nodes;
      data["node_locations"] = node_locations;
      data["mass_matrices"] = mass_matrices;
      return data;
    },
    R"(
    Get the cells, node locations, and mass matrices of the spatial discretization on this rank.

    Returns
    -------
    dict
        NumPy arrays (copies) that describe the local cells, in local cell order:

        - ``global_ids``: ``int64`` array, the global id of each local cell.
        - ``block_ids``: ``int64`` array, the block id of each local cell.
        - ``num_cell_nodes``: ``int64`` array, the number of nodes of each local cell.
        - ``node_locations``: ``float64`` array of shape ``(num_local_nodes, 3)``, the
          coordinates of the nodes, cell by cell.
        - ``mass_matrices``: list with one ``float64`` array per local cell, in local cell
          order. Entry :math:`c` is the :math:`n_c \times n_c` mass matrix
          :math:`M_{ij} = \int_K b_i b_j \, dV` of cell :math:`K = c`, where :math:`n_c` is
          ``num_cell_nodes[c]``. :math:`dV` is the physical volume element (see the notes).

    Notes
    -----
    The nodes are numbered as in :py:meth:`GetPhiNewLocal` and
    :py:meth:`pyopensn.solver.DiscreteOrdinatesProblem.GetPsi`: cell by cell in local cell
    order, and within a cell in the order of ``node_locations``. The integral over cell
    :math:`K` of the product of two discrete functions with nodal values :math:`u` and
    :math:`v` is therefore :math:`u^T M_K v`. Ghost cells are not included.

    The matrices are in a list because cells with different numbers of nodes, as on a mesh with
    mixed cell types, have matrices of different sizes.
    ``numpy.split(node_locations, numpy.cumsum(num_cell_nodes)[:-1])`` gives the nodes of each
    cell, and the same split of a nodal vector gives its values on each cell.

    The integrals are physical volume integrals, as in the balance, the response evaluator, and
    :py:class:`pyopensn.fieldfunc.FieldFunctionInterpolationVolume`: :math:`dV = 2\pi r\,dr\,dz`
    in RZ geometry, with :math:`r` the x coordinate of ``node_locations``, and
    :math:`dV = 4\pi r^2\,dr` in 1D spherical geometry, with :math:`r` the z coordinate.
    )"
  );
  lbs_problem.def(
    "WriteFluxMoments",
    [](LBSProblem& self, const std::string& file_base)
    {
      LBSSolverIO::WriteFluxMoments(self, file_base);
    },
    R"(
    Write the current flux-moment iterate (:py:meth:`LBSProblem.GetPhiNewLocal`) to one file per
    rank, ``<file_base><rank>.h5``.

    Each file records the number of files in the set, so the set can be read on any number of
    ranks with any partitioning of the same mesh.

    Parameters
    ----------
    file_base: str
        File basename.

    Notes
    -----
    Every rank writes its own file, so every rank must call this with the same ``file_base``. This
    call is collective.

    Raises
    ------
    RuntimeError
        On every rank, if any rank fails to write its file.
    )",
    py::arg("file_base")
  );
  lbs_problem.def(
    "CreateAndWriteSourceMoments",
    [](LBSProblem& self, const std::string& file_base)
    {
      // The writer is collective, so a rank that fails to make its source moments reports it on
      // every rank before any rank enters the write.
      std::string operation;
      std::vector<double> source_moments;
      const auto error = CaptureError(
        [&]
        {
          operation = "Making source moments for " + file_base;
          source_moments = self.MakeSourceMomentsFromPhi();
        });
      ThrowIfAnyRankFailed(opensn::mpi_comm, error, operation);
      LBSSolverIO::WriteFluxMoments(self, file_base, source_moments);
    },
    R"(
    Write source moments from latest flux iterate to one file per rank, ``<file_base><rank>.h5``.

    The files have the layout of :py:meth:`WriteFluxMoments` and can be read on any number of
    ranks.

    Source moments are in the solver orientation that :py:meth:`LBSProblem.ReadSourceMoments`
    expects: after an adjoint solve, the moments are made from the adjoint flux mapped back from
    its physical orientation.

    A lagged across-groupset source, such as the annihilation photons of a CSDA problem with
    positrons, is included as the latest solve or restart read left it.

    Parameters
    ----------
    file_base: str
        File basename.

    Notes
    -----
    Every rank writes its own file, so every rank must call this with the same ``file_base``. This
    call is collective.

    Raises
    ------
    RuntimeError
        On every rank, if any rank fails to make its source moments or to write its file.
    )",
    py::arg("file_base")
  );
  lbs_problem.def(
    "ReadFluxMomentsAndMakeSourceMoments",
    [](LBSProblem& self, const std::string& file_base, bool single_file_flag)
    {
      // A lagged source is solver state that the flux does not determine, so the source moments
      // of a flux file cannot include it.
      OpenSnLogicalErrorIf(self.HasLaggedAGSSource(),
                           self.GetName() +
                             ": ReadFluxMomentsAndMakeSourceMoments does not support a problem "
                             "with a lagged across-groupset source, such as CSDA positron "
                             "annihilation photons, because a flux file does not determine it.");
      // Source moments are used in the solver orientation, so a physical adjoint flux is mapped
      // back. The file must record the problem's mode.
      std::vector<double> file_phi;
      const auto orientation = LBSSolverIO::ReadFluxMoments(
        self,
        file_base,
        single_file_flag,
        file_phi,
        self.IsAdjoint() ? FluxSolutionRole::ADJOINT : FluxSolutionRole::FORWARD);
      if (orientation == AdjointFluxOrientation::PHYSICAL)
        self.ReverseMomentDirections(file_phi);
      log.Log() << "Making source moments from flux file";
      self.SetExtSrcMomentsFrom(self.MakeSourceMomentsFromPhi(file_phi));
    },
    R"(
    Read flux moments and compute corresponding source moments.

    The file must have been written by :py:meth:`LBSProblem.WriteFluxMoments` from a problem in the
    same forward or adjoint mode as this one. An adjoint flux written after its solve, in physical
    orientation, is mapped to the solver orientation that source moments use. This call is
    collective.

    Parameters
    ----------
    file_base: str
        File basename.
    single_file_flag: bool
        True to read the single file ``<file_base>.h5`` instead of the file set
        ``<file_base><k>.h5``. A single file is read on rank 0 and its cells sent to the ranks
        that own them, so it can be read on any number of ranks; it must not record a set of more
        than one file.

    Notes
    -----
    The files may have been written by any number of ranks with any partitioning of the same mesh.
    Numbered files written before the number of files was recorded must be read on the rank count
    that wrote them. A rank may read files that other ranks wrote; see
    :ref:`userguide_transport_state_files` for how a set is distributed over the ranks and where
    its files must be. This call is collective.

    Raises
    ------
    RuntimeError
        If the problem has a lagged across-groupset source, such as the annihilation photons of
        a CSDA problem with positrons. That source depends on the energy slope of the positron
        flux, which a flux file does not hold. Also on every rank, if a file is missing,
        malformed, or does not match the problem, if the files of the set record different write
        identifiers, solution provenance (roles, adjoint orientations, or whether they record
        them), or moment labels (or whether they record them), or if a local cell is in no file.
    )",
    py::arg("file_base"),
    py::arg("single_file_flag")
  );
  lbs_problem.def(
    "ReadSourceMoments",
    [](LBSProblem& self, const std::string& file_base, bool single_file_flag)
    {
      // ReadFluxMoments replaces the whole vector, so it starts empty.
      std::vector<double> ext_src_moments;
      LBSSolverIO::ReadFluxMoments(self, file_base, single_file_flag, ext_src_moments);
      self.SetExtSrcMomentsFrom(std::move(ext_src_moments));
    },
    R"(
    Read source moments from file.

    In adjoint mode, source moments are in the solver orientation: a moment of odd degree describes
    the adjoint source for the opposite direction. :py:meth:`LBSProblem.CreateAndWriteSourceMoments`
    writes them that way.

    Parameters
    ----------
    file_base: str
        File basename.
    single_file_flag: bool
        True to read the single file ``<file_base>.h5`` instead of the file set
        ``<file_base><k>.h5``. A single file is read on rank 0 and its cells sent to the ranks
        that own them, so it can be read on any number of ranks; it must not record a set of more
        than one file.

    Notes
    -----
    The files may have been written by any number of ranks with any partitioning of the same mesh.
    Numbered files written before the number of files was recorded must be read on the rank count
    that wrote them. A rank may read files that other ranks wrote; see
    :ref:`userguide_transport_state_files` for how a set is distributed over the ranks and where
    its files must be. This call is collective.

    Raises
    ------
    RuntimeError
        On every rank, if a file is missing, malformed, or does not match the problem, if the
        files of the set record different write identifiers, solution provenance (roles, adjoint
        orientations, or whether they record them), or moment labels (or whether they record
        them), or if a local cell is in no file.
    )",
    py::arg("file_base"),
    py::arg("single_file_flag")
  );
  lbs_problem.def(
    "ReadFluxMoments",
    [](LBSProblem& self, const std::string& file_base, bool single_file_flag)
    {
      LBSSolverIO::ReadFluxMoments(self, file_base, single_file_flag);
    },
    R"(
    Read flux moments into the previous iterate (:py:meth:`LBSProblem.GetPhiOldLocal`).

    In a forward problem, the current iterate used by
    :py:meth:`LBSProblem.GetScalarFluxFieldFunction` and :py:meth:`LBSProblem.WriteFluxMoments`
    stays unchanged. Use :py:meth:`LBSProblem.ReadFluxMomentsAndMakeSourceMoments` to build
    source moments from the file.

    Parameters
    ----------
    file_base: str
        File basename.
    single_file_flag: bool
        True to read the single file ``<file_base>.h5`` instead of the file set
        ``<file_base><k>.h5``. A single file is read on rank 0 and its cells sent to the ranks
        that own them, so it can be read on any number of ranks; it must not record a set of more
        than one file.

    Notes
    -----
    The files may have been written by any number of ranks with any partitioning of the same mesh.
    Numbered files written before the number of files was recorded must be read on the rank count
    that wrote them. A rank may read files that other ranks wrote; see
    :ref:`userguide_transport_state_files` for how a set is distributed over the ranks and where
    its files must be. This call is collective.

    Raises
    ------
    RuntimeError
        On every rank, if a file is missing, malformed, or does not match the problem, if the
        files of the set record different write identifiers, solution provenance (roles, adjoint
        orientations, or whether they record them), or moment labels (or whether they record
        them), or if a local cell is in no file.
    )",
    py::arg("file_base"),
    py::arg("single_file_flag")
  );
  lbs_problem.def(
    "WriteAngularFluxes",
    [](DiscreteOrdinatesProblem& self, const std::string& file_base)
    {
      DiscreteOrdinatesProblemIO::WriteAngularFluxes(self, file_base);
    },
    R"(
    Write angular flux data to one file per rank, ``<file_base><rank>.h5``.

    Each file records the number of files in the set and the quadrature of each groupset, so the
    set can be read on any number of ranks with any partitioning of the same mesh.

    Parameters
    ----------
    file_base: str
        File basename.

    Notes
    -----
    Requires the problem to hold its angular flux, as with ``options.save_angular_flux=True``.
    Every rank writes its own file, so every rank must call this with the same ``file_base``. This
    call is collective.

    Raises
    ------
    ValueError
        If the problem has an uncollided flux, whose stored angular flux holds only the collided
        part. On every rank, before any file is written, if a rank's stored angular flux does not
        match the problem, as when the problem does not store angular fluxes. Enable
        ``options.save_angular_flux`` before the solve to retain them.
    RuntimeError
        On every rank, if any rank fails to write its file.
    )",
    py::arg("file_base")
  );
  lbs_problem.def(
    "ReadAngularFluxes",
    [](DiscreteOrdinatesProblem& self, const std::string& file_base)
    {
      DiscreteOrdinatesProblemIO::ReadAngularFluxes(self, file_base);
    },
    R"(
    Read angular fluxes from the file set ``<file_base><k>.h5`` written by
    :py:meth:`WriteAngularFluxes`.

    Parameters
    ----------
    file_base: str
        File basename.

    Notes
    -----
    The files may have been written by any number of ranks with any partitioning of the same mesh.
    Files written before the number of files was recorded must be read on the rank count that wrote
    them. A rank may read files that other ranks wrote; see
    :ref:`userguide_transport_state_files` for how a set is distributed over the ranks and where
    its files must be. The quadrature must match the problem's; files that record the number of
    files must also record their quadrature. This call is collective.

    Raises
    ------
    RuntimeError
        On every rank, if a file is missing, malformed, or does not match the problem, if the
        files of the set record different write identifiers or solution provenance
        (roles, adjoint orientations, or whether they record them), or if a local cell is in no
        file.
    )",
    py::arg("file_base")
  );
  lbs_problem.def(
    "WriteSurfaceAngularFluxes",
    [](DiscreteOrdinatesProblem& self,
       const std::string& file_base,
       const std::vector<std::string>& boundary_surfaces,
       const std::map<std::string, std::pair<std::string, double>>& planar_surfaces,
       const std::map<std::string, std::shared_ptr<LogicalVolume>>& logvol_surfaces,
       const std::vector<std::string>& group_surfaces)
    {
      DiscreteOrdinatesProblemIO::WriteSurfaceAngularFluxes(self,
                                                            file_base,
                                                            boundary_surfaces,
                                                            planar_surfaces,
                                                            logvol_surfaces,
                                                            group_surfaces);
    },
    R"(
    Write surface angular flux data to file.

    Parameters
    ----------
    file_base: str
        File basename.
    boundary_surfaces: list[str], default=[]
        Boundary names to export.
    planar_surfaces: dict[str, tuple[str, float]], default={}
        Planar surfaces in the form {'name': ('axis', value)}, where axis is 'x', 'y', or 'z'.
        Each planar surface is written under two tags: '<name>_u' for faces whose outward normal
        aligns with the positive axis and '<name>_d' for faces with the opposite orientation.
        A planar surface must lie inside the mesh, on cell faces (it may not cut through a cell),
        must match at least one cell face, and may not share a plane with another planar surface.
        Use a nonempty name. Neither the name nor its generated tags may equal a requested boundary
        or surface name or a generated tag of another surface; logical-volume and group surfaces
        follow the same rule. A planar surface may not coincide with an exterior boundary. Export
        that boundary by name using boundary_surfaces instead.
    logvol_surfaces: dict[str, pyopensn.logvol.LogicalVolume], default={}
        Surfaces in the form {'name': logical_volume}. Each surface is the set of cell faces
        between the cells whose centroids lie inside the logical volume and the cells whose
        centroids do not, the same cell test as ``SetBlockIDFromLogicalVolume``. A volume that
        cuts through cells therefore selects the cell faces enclosing the selected cells. Each
        face is written twice: under '<name>_u' from the inside cell, whose normal points out of
        the volume, and under '<name>_d' from the outside cell, whose normal points into it.
        The test depends only on the volume, so the cells of a volume nested inside it count as
        inside. A volume with a hole, such as a ``BooleanLogicalVolume`` that removes an inner
        volume, gives a surface with an outer and an inner part under one name, evaluated
        together. Where the volume reaches an exterior boundary, the boundary faces of inside
        cells are not written, so the surface is open there, and a warning gives the number of
        omitted faces. A surface response along it omits the boundary part, which contributes
        nothing where the boundary is vacuum, or reflecting, in both the forward and adjoint
        problems, but can be nonzero where a boundary source prescribes an incoming flux. Each
        surface must match at least one interior cell face and may not share a face with another
        logical-volume, group, or planar surface. The name follows the naming rule of planar
        surfaces.
    group_surfaces: list[str], default=[]
        Names of physical groups of the mesh file, of dimension one less than the mesh (for
        example gmsh curve groups in a 2D mesh), whose faces inside the mesh are exported. The
        group need not be closed. Each face is written twice: under '<name>_u' from the cell whose
        outward normal points along the face's reference normal, and under '<name>_d' from the
        other cell. The reference normal follows the vertex order of the mesh-file element: in 2D
        it is the tangent from the first to the second vertex rotated clockwise, so it points out
        of a loop traversed counterclockwise; in 3D it is the right-hand normal. Reverse elements
        in the mesh generator, such as with ``gmsh.model.mesh.reverse``, to choose it. A group must
        have at least one face inside the mesh (export faces on the exterior boundary with
        boundary_surfaces), may not share a face with another requested surface, and follows the
        naming rule of planar surfaces. A face can belong to several groups, in MSH 2.2 and 4.1
        files alike, and groups that share faces are written in separate calls. Only meshes set up
        by a mesh generator's ``Execute`` from a file keep these groups, but
        ``DistributedMeshGenerator`` and ``SplitFileMeshGenerator`` do not.

    Notes
    -----
    Requires ``options.save_angular_flux=True``. Collective over all ranks. Boundary and planar
    surface requests may differ by rank, but each file contains only its rank's tags, and
    :py:class:`pyopensn.response.ResponseEvaluator` requires every requested tag in every file of a
    set, so request the same surfaces on every rank for data that a ResponseEvaluator will read.
    Logical-volume and group surface requests must be the same on every rank, as they are when every
    rank runs the same input; this is not checked. Each rank writes ``<file_base><rank>.h5``. The
    file records whether the problem is in adjoint mode, and for each tag whether it is one side of
    an interior surface or a boundary, so boundary names may end in ``_u`` or ``_d``. An adjoint
    problem must have completed an adjoint steady-state or k-eigenvalue solve, which leaves the
    stored angular flux as the adjoint flux for the listed direction, so forward and adjoint data
    with the same indices refer to the same direction.
    Restart data are loaded in the internal sweep orientation, so execute an adjoint solver after
    a restart read before writing. For boundary tags the file also holds the boundary-condition
    values of the directions entering the domain. They are those the solve that produced the
    angular flux used, which the solver records when it finishes, so boundary conditions changed
    after the solve do not affect the file. An angular flux that has not come from a completed
    solve, because it was zeroed, read from a file, loaded from restart data, or reset by a mode
    change, has no such record and cannot be written. Neither can an angular flux that a failed
    time step left mixing two time levels, even though it keeps the record of an earlier step.
    After a time step with ``theta < 1`` the angular flux is at the end of the step, but the
    sweeps used the boundary values at ``t + theta * dt``, so a boundary tag is accepted only for
    a boundary that was a vacuum boundary in that step, whose entering values are zero at every
    time. Boundary options changed after the step do not change this. Steady-state solves and
    steps with ``theta = 1`` have no such restriction. Use :py:meth:`GetSurfaceAngularFluxes` to
    get the same data without writing; both reuse the surface selection the problem keeps for the
    same arguments.

    Raises
    ------
    ValueError
        If ``options.save_angular_flux`` is false; if the stored angular flux has not come from a
        completed solve or, on any rank, mixes two time levels after a failed time step; if the
        problem is in adjoint mode and its solution is not in the physical orientation left by an
        adjoint solve; if a boundary name is empty or ``.``, is unknown, or is not on the mesh; if
        the angular flux comes from a time step with ``theta < 1`` and a requested boundary was not
        a vacuum boundary in that step. A planar surface is also rejected if it has an empty name
        or an invalid axis, lies outside the mesh, cuts through a cell, shares a plane with another
        planar surface, coincides with an exterior boundary, matches no mesh faces, or has a name or
        generated tag equal to another requested surface's name or tag. Also raised if a
        logical-volume surface has an empty name or no logical volume, matches no interior mesh
        faces, shares a face with another surface, or has a name or generated tag equal to another
        requested surface's name or tag, or if a group surface is not a physical group of the mesh,
        has no faces inside the mesh, shares a face with another surface, or has a name or generated
        tag equal to another requested surface's name or tag.
        A problem with an uncollided flux is also rejected, because its stored angular flux holds
        only the collided part.
    RuntimeError
        If no rank requests a surface, or if the file cannot be written.
    )",
    py::arg("file_base"),
    py::arg("boundary_surfaces") = std::vector<std::string>{},
    py::arg("planar_surfaces") = std::map<std::string, std::pair<std::string, double>>{},
    py::arg("logvol_surfaces") = std::map<std::string, std::shared_ptr<LogicalVolume>>{},
    py::arg("group_surfaces") = std::vector<std::string>{}
  );
  lbs_problem.def(
    "ReadSurfaceAngularFluxes",
    [](DiscreteOrdinatesProblem& /*self*/,
       const std::string& file_base,
       py::list surfaces,
       const std::optional<std::int64_t> partition,
       const bool as_numpy)
    {
      std::vector<std::string> surface_ids;
      for (py::handle surface : surfaces)
        surface_ids.push_back(surface.cast<std::string>());

      if (partition.has_value() and *partition < 0)
        throw std::invalid_argument("ReadSurfaceAngularFluxes: partition must be non-negative.");
      const auto file_id = partition.has_value() ? static_cast<uint64_t>(*partition)
                                                 : static_cast<uint64_t>(opensn::mpi_comm.rank());
      return SurfaceAngularFluxesToPython(
        DiscreteOrdinatesProblemIO::ReadSurfaceAngularFluxes(file_base, file_id, surface_ids),
        as_numpy);
    },
    R"(
    Read surface angular fluxes from file.

    Parameters
    ----------
    file_base: str
        File basename.
    surfaces: list[str]
        Surface names to read. Use the boundary name for an exterior boundary. An interior surface
        named '<name>' is stored as '<name>_u' and '<name>_d'. '<name>_u' holds the faces whose
        outward normal is the positive axis of a planar surface, points out of the volume of a
        logical-volume surface, or points along the reference normal of the mesh-file elements of
        a group surface; '<name>_d' holds the opposite side. Pass '<name>' to read both, '_u'
        first, or one of the tags to read that side only. A name that is itself a
        stored tag reads that tag; a bare name reads two tags only if both are recorded as sides
        of an interior surface.
    partition: int, optional
        Index of the file to read, ``<file_base><partition>.h5``. Defaults to this rank.
    as_numpy: bool, default=False
        Return the arrays as 1-D NumPy arrays instead of lists: float64, and uint64 for
        'cell_ids' and 'num_face_nodes'. The 'data' arrays take over the read values without a
        copy. The 'mapping' arrays are read-only and shared by the entries of a tag, as is its
        'cell_map', which stays a dict.

    Returns
    -------
    List[dict]
        Surface mapping and angular-flux data for each groupset and read tag, ordered by groupset
        and then by tag; 'surface_name' is the tag. Each entry has keys 'groupset_id', 'adjoint',
        'num_partitions', 'file_set_id', 'num_directions', 'num_groups', 'first_group',
        'surface_name', 'interior', 'mapping', and 'data'. 'adjoint' is True when the file was
        written from an adjoint problem. 'file_set_id' is shared by the files written by one
        WriteSurfaceAngularFluxes call. 'interior' is True when the tag is one side of an interior
        surface and False for a boundary. 'num_partitions' is the number of files in the set, one
        per writing rank. 'num_directions' (D) and 'num_groups' (G) are the counts of the entry's
        groupset, and 'first_group' its first group.

        'mapping' holds the face geometry, the same for every groupset of a tag. Faces are listed in
        file order with 'cell_ids' and 'num_face_nodes'; 'nodes_x', 'nodes_y', 'nodes_z', and
        'fe_shape' (the face integral of each node's shape function) list the nodes of each face in
        turn; 'normals' holds the outward normal of each face's cell, three components per face; and
        'M_ij' the face mass matrix of each face in turn, row-major by face node. Face integrals
        include the angular extent of curvilinear coordinates. The 'cell_map' maps face centroids,
        with 'centroid_origin' subtracted before each coordinate is divided by 'centroid_spacing'
        (1e-9 times the global mesh extent) and rounded to an integer, to the face index. The same
        face has the same key from either side of an interior surface and in every file for the same
        mesh.

        'data' holds the groupset's directions 'omega' (three components per direction) and
        quadrature 'weights', and the angular flux 'psi' of the face's cell: the value at node k
        (counted over the faces in turn), direction d, and group g is ``psi[(k * D + d) * G + g]``.
        The cosine of direction d with face f is the dot product of 'omega' d and 'normals' f. For a
        boundary tag, 'upwind_psi' (empty for an interior tag), laid out like 'psi', holds the face
        value upwind of each direction along the direction the data transport in (Omega for forward
        data, -Omega for adjoint data): 'psi' for a direction leaving the domain, and the
        boundary-condition value the solve used for one entering it (for a reflecting boundary,
        the reflected angular flux of the final iterate).

    Notes
    -----
    Not collective: each call reads one file. The data are checked for internal consistency but
    not against this problem, so a file set written by any number of ranks, with any
    partitioning, can be read. When fewer ranks read a set than wrote it, the files from the
    reading rank count up to ``num_partitions - 1`` are read only when requested with
    ``partition``. The ``surface_angular_fluxes`` data option of
    :py:class:`pyopensn.response.ResponseEvaluator` reads a whole file set and distributes it over
    the ranks automatically.

    Raises
    ------
    ValueError
        If ``surfaces`` is empty or ``partition`` is negative.
    RuntimeError
        If the file is missing, malformed, contains non-finite values, was written by an
        unsupported version of OpenSn, or records a set of at most ``partition`` files.
        Files of another set written to the same prefix are not detected by a single read;
        compare their ``file_set_id`` with that of partition 0.
    )",
    py::arg("file_base"),
    py::arg("surfaces"),
    py::arg("partition") = py::none(),
    py::arg("as_numpy") = false
  );
  lbs_problem.def(
    "GetSurfaceAngularFluxes",
    [](DiscreteOrdinatesProblem& self,
       const std::vector<std::string>& boundary_surfaces,
       const std::map<std::string, std::pair<std::string, double>>& planar_surfaces,
       const std::map<std::string, std::shared_ptr<LogicalVolume>>& logvol_surfaces,
       const std::vector<std::string>& group_surfaces,
       const bool as_numpy)
    {
      const SurfaceRequest request{
        boundary_surfaces, planar_surfaces, logvol_surfaces, group_surfaces};
      return SurfaceAngularFluxesToPython(
        DiscreteOrdinatesProblemIO::GetSurfaceAngularFluxes(self, request), as_numpy);
    },
    R"(
    Get this rank's surface angular fluxes of the stored solution without writing a file.

    The surfaces are given as for :py:meth:`WriteSurfaceAngularFluxes`, with the same rules and
    tags. The result is what :py:meth:`ReadSurfaceAngularFluxes` returns for the file this rank
    would write with the same surface.

    Parameters
    ----------
    boundary_surfaces: list[str], default=[]
        Boundary names.
    planar_surfaces: dict[str, tuple[str, float]], default={}
        Planar surfaces in the form {'name': ('axis', value)}, tagged '<name>_u' and '<name>_d'.
    logvol_surfaces: dict[str, pyopensn.logvol.LogicalVolume], default={}
        Logical-volume surfaces in the form {'name': logical_volume}, tagged '<name>_u' and
        '<name>_d'.
    group_surfaces: list[str], default=[]
        Names of physical groups of the mesh file, tagged '<name>_u' and '<name>_d'.
    as_numpy: bool, default=False
        Return the arrays as 1-D NumPy arrays instead of lists, as for
        :py:meth:`ReadSurfaceAngularFluxes`. The 'data' arrays take over the extracted values
        without a copy. The 'mapping' arrays are read-only views of the problem's cached surface
        geometry, which they keep alive after the cache is cleared.

    Returns
    -------
    List[dict]
        One entry per groupset and tag, ordered by groupset and then by tag, with every tag of the
        request in sorted order, including tags without faces on this rank. The keys and layout
        are those of :py:meth:`ReadSurfaceAngularFluxes`. 'num_partitions' is the number of ranks
        and 'file_set_id' is 0. Only the faces of this rank's cells are included.

    Notes
    -----
    Requires ``options.save_angular_flux=True`` and the same solution state as
    :py:meth:`WriteSurfaceAngularFluxes`. Collective over all ranks. The first call for a set of
    surfaces checks them against the mesh and selects their faces. The problem keeps that
    selection, with its geometry, and later calls with the same arguments (the same logical-volume
    objects) skip the checks and the selection. Each call still builds a new result: it copies the
    current angular flux and the quadrature, builds the 'cell_map' dict again, and lists also
    convert the geometry to Python values again, while NumPy geometry arrays view the kept
    buffers. :py:meth:`WriteSurfaceAngularFluxes`
    uses the same selections. Selections are discarded when the problem rebuilds its runtime
    objects, as setters such as ``SetXSMap`` and a change of adjoint mode do, and at most 16 are
    kept. The problem takes the mesh's boundary IDs when it is created, so after relabeling the
    mesh's boundaries, for example with ``SetUniformBoundaryID``, create a new problem to export
    them. Lists take about 32 bytes per value, four times the
    memory of the C++ data, and are built value by value; for large surfaces or repeated calls,
    use ``as_numpy=True``, which takes 8 bytes per value.

    Raises
    ------
    ValueError
        Under the conditions of :py:meth:`WriteSurfaceAngularFluxes`.
    RuntimeError
        If no rank requests a surface.
    )",
    py::arg("boundary_surfaces") = std::vector<std::string>{},
    py::arg("planar_surfaces") = std::map<std::string, std::pair<std::string, double>>{},
    py::arg("logvol_surfaces") = std::map<std::string, std::shared_ptr<LogicalVolume>>{},
    py::arg("group_surfaces") = std::vector<std::string>{},
    py::arg("as_numpy") = false
  );
  lbs_problem.def(
    "SetPointSources",
    [](LBSProblem& self, py::kwargs& params)
    {
      // Collect the arguments first so that keyword order does not matter. The problem replaces
      // or extends its sources in one validated step.
      bool clear = false;
      std::vector<std::shared_ptr<PointSource>> sources;
      for (auto [key, value] : params)
      {
        auto c_key = key.cast<std::string>();
        if (c_key == "clear_point_sources")
          clear = value.cast<bool>();
        else if (c_key == "point_sources")
        {
          for (auto source : value.cast<py::list>())
            sources.push_back(source.cast<std::shared_ptr<PointSource>>());
        }
        else
          throw std::invalid_argument("SetPointSources: unknown argument '" + c_key +
                                      "'; expected 'point_sources' or 'clear_point_sources'.");
      }
      self.SetPointSources(sources, clear);
    },
    R"(
    Set or clear point sources.

    Parameters
    ----------
    clear_point_sources: bool, default=False
        If true, all current the point sources of the problem are deleted.
    point_sources: List[pyopensn.source.PointSource]
        List of new point sources to be added to the problem. When both arguments are given,
        the current sources are cleared before the new ones are added, regardless of keyword
        order. The new list is validated as a whole: a rejected call leaves the problem's
        sources unchanged. Null entries are rejected.

    Notes
    -----
    This is collective. A source caches mesh data when added. Prefer a separate source object for
    each problem. Share one only when both problems use the same mesh and spatial layout.
    )"
  );
  lbs_problem.def(
    "SetVolumetricSources",
    [](LBSProblem& self, py::kwargs& params)
    {
      // Collect the arguments first so that keyword order does not matter. The problem replaces
      // or extends its sources in one validated step.
      bool clear = false;
      std::vector<std::shared_ptr<VolumetricSource>> sources;
      for (auto [key, value] : params)
      {
        auto c_key = key.cast<std::string>();
        if (c_key == "clear_volumetric_sources")
          clear = value.cast<bool>();
        else if (c_key == "volumetric_sources")
        {
          for (auto source : value.cast<py::list>())
            sources.push_back(source.cast<std::shared_ptr<VolumetricSource>>());
        }
        else
          throw std::invalid_argument("SetVolumetricSources: unknown argument '" + c_key +
                                      "'; expected 'volumetric_sources' or "
                                      "'clear_volumetric_sources'.");
      }
      self.SetVolumetricSources(sources, clear);
    },
    R"(
    Set or clear volumetric sources.

    Parameters
    ----------
    clear_volumetric_sources: bool, default=False
        If true, all current the volumetric sources of the problem are deleted.
    volumetric_sources: List[pyopensn.source.VolumetricSource]
        List of new volumetric sources to be added to the problem. When both arguments are given,
        the current sources are cleared before the new ones are added, regardless of keyword
        order. The new list is validated as a whole: a rejected call leaves the problem's
        sources unchanged. Null entries are rejected.

    Notes
    -----
    This is collective. A source caches mesh data when added. Prefer a separate source object for
    each problem. Share one only when both problems use the same mesh and spatial layout.
    )"
  );
  lbs_problem.def(
    "SetXSMap",
    [](LBSProblem& self, py::kwargs& params)
    {
      BlockID2XSMap xs_map;
      for (auto [key, value] : params)
      {
        auto c_key = key.cast<std::string>();
        if (c_key == "xs_map")
        {
          auto xs_entries = value.cast<py::list>();
          for (std::size_t i = 0; i < xs_entries.size(); ++i)
          {
            InputParameters xs_entry_pars = LBSProblem::GetXSMapEntryBlock();
            xs_entry_pars.AssignParameters(pyobj_to_param_block(
              "", xs_entries[i].cast<py::dict>(), "xs_map[" + std::to_string(i) + "]"));
            const auto& block_ids =
              xs_entry_pars.GetParam("block_ids").GetVectorValue<unsigned int>();
            auto xs = xs_entry_pars.GetSharedPtrParam<MultiGroupXS>("xs");
            for (const auto& block_id : block_ids)
              xs_map[block_id] = xs;
          }
        }
        else
          throw std::invalid_argument("SetXSMap: unknown argument '" + c_key +
                                      "'; expected 'xs_map'.");
      }
      self.SetBlockID2XSMap(xs_map);
    },
    R"(
    Replace the block-id to cross-section map.

    Parameters
    ----------
    xs_map: List[Dict]
        A list of block-id to cross-section mapping dictionaries. Each dictionary supports:
          - block_ids: List[int] (required)
              Mesh block ids to associate with the cross section.
          - xs: pyopensn.xs.MultiGroupXS (required)
              Cross section object.

    Raises
    ------
    ValueError
        If the problem was constructed with an ``uncollided_flux`` file, or if
        ``options.csda_enabled=True`` and the new cross sections split a
        charged-particle group block across groupsets, contain more than two
        charged-particle group ranges, have negative or non-finite stopping powers or
        non-positive energy-group widths, or have stopping power or energy
        bounds that do not match the problem's group count. CSDA also rejects
        conflicting supplied energy structures, unknown or conflicting charged-particle
        species, or a map with no energy structure.
        Individual materials may omit bounds and use the shared structure.

    Notes
    -----
    This is collective.

    The problem is refreshed immediately after replacing the map. Material metadata,
    precursor storage, GPU carriers, and derived solver state owned by the concrete
    problem are rebuilt for the new cross sections.

    If ``options.use_precursors=True`` was given, this flag remains active across XS-map
    changes even when the current map has no precursor-bearing material. In that
    case delayed-neutron source terms are simply inactive until a later map provides
    precursor data again. If it was not given, it is re-evaluated for the new map: it is
    true when the map has a fissionable material.

    Existing precursor concentrations are remapped by local cell and precursor-family
    index. When the new material for a cell has fewer precursor families, extra old
    families are dropped. When it has more families, newly introduced families are
    initialized to zero. If a cell changes through a material with zero precursors,
    the precursor history for that cell is discarded and any later reintroduced
    precursor families start from zero.

    If any fissionable material in the new map contains delayed-neutron precursor
    data and ``options.use_precursors=True``, all fissionable materials in the map
    must contain precursor data. Non-fissionable materials may have zero precursors.

    The new map is validated before it is committed. A validation error leaves the map unchanged.
    A later rebuild failure may leave partial changes. In time-dependent mode, every cross section
    must provide ``VELOCITY`` or ``INV_VELOCITY`` data.

    Forward/adjoint mode toggles via :meth:`LBSProblem.SetAdjoint` do not change this map.
    The ``MultiGroupXS`` objects themselves are mutable and shared by pointer, so a change to
    one, such as ``Scale``, is seen by every problem that uses it. The transport mode belongs
    to each problem: problems that share a ``MultiGroupXS`` handle can run in different modes.
    )"
  );
  lbs_problem.def(
    "ZeroPhi",
    [](LBSProblem& self)
    {
      self.ZeroPhi();
    },
    R"(
    Zero the scalar-flux vectors (``phi_old`` and ``phi_new``) in-place.
    )"
  );
  lbs_problem.def(
    "SetAdjoint",
    [](LBSProblem& self, bool adjoint)
    {
      self.SetAdjoint(adjoint);
    },
    py::arg("adjoint") = true,
    R"(
    Set forward/adjoint transport mode.

    Parameters
    ----------
    adjoint: bool, default=True
        ``True`` enables adjoint mode and ``False`` enables forward mode. Adjoint mode is
        supported only for Cartesian geometries with standard quadrature operators
        (``operator_method='standard'``) and in steady-state mode. A problem constructed with
        an ``uncollided_flux`` file keeps the mode the file was generated in. An unsupported
        request raises ``ValueError`` before any state changes.

    Raises
    ------
    ValueError
        If ``adjoint=True`` and the problem is time-dependent or has
        ``options.csda_enabled=True``, or if the problem was constructed with an
        ``uncollided_flux`` file and the mode would change. The problem is left
        unchanged.

    Notes
    -----
    This is one of two supported mode-setting paths in Python:
      1. ``options={'adjoint': ...}`` in the problem constructor.
      2. ``SetAdjoint(...)`` (this method).

    .. warning::

       Changing the mode clears **all point and volumetric sources**, **all source moments**,
       and **all boundary sources** (isotropic and arbitrary boundaries, which become vacuum).
       Apply the sources for the new mode before solving. Otherwise the solve silently uses no
       sources, or, with ``use_source_moments=True``, raises ``ValueError`` until new source
       moments are read. Vacuum and reflecting boundaries are kept. A warning is logged on every
       mode change.

    If this changes mode, OpenSn performs a full mode-transition reset:
      - Materials are reinitialized in the selected mode.
      - Point and volumetric sources and source moments are cleared.
      - Isotropic and arbitrary boundaries are cleared and become vacuum.
      - Vacuum and reflecting boundaries are kept.
      - Scalar and angular flux vectors are zeroed.
      - A warning listing what must be reapplied is logged on rank 0.

    If this is called with the same mode as the current setting, no reset is performed.

    The block-id to cross-section map is preserved across the transition.
    The mode change applies to this problem only. Other problems that share the mapped
    ``MultiGroupXS`` objects keep their own mode.

    After a mode change, apply the driving terms of the new mode before solving, typically:
      - :meth:`LBSProblem.SetPointSources`
      - :meth:`LBSProblem.SetVolumetricSources`
      - :meth:`DiscreteOrdinatesProblem.SetBoundaryOptions` for boundary sources
      - :meth:`LBSProblem.ReadSourceMoments` with ``use_source_moments=True``

    Sources are cleared because a forward source is not an adjoint source, and keeping them would
    silently couple the forward and adjoint setups.

    This is a collective operation and must be called on all ranks.
    )"
  );
  lbs_problem.def(
    "SetForward",
    &LBSProblem::SetForward,
    R"(
    Set forward transport mode.

    Equivalent to ``SetAdjoint(False)``, including its mode-transition reset. Changing the mode
    clears all point and volumetric sources, all source moments, and all isotropic and arbitrary
    boundary sources, which become vacuum. Vacuum and reflecting boundaries are kept.
    )"
  );
  lbs_problem.def(
    "IsAdjoint",
    &LBSProblem::IsAdjoint,
    R"(
    Return ``True`` if the problem is in adjoint mode, otherwise ``False``.
    )"
  );
  lbs_problem.def(
    "IsTimeDependent",
    &LBSProblem::IsTimeDependent,
    R"(
    Return ``True`` if the problem is in time-dependent mode, otherwise ``False``.
    )"
  );

  auto unc_problem =
    py::class_<UncollidedProblem, std::shared_ptr<UncollidedProblem>, LBSProblem>(
      slv,
      "UncollidedProblem",
      R"(
    Define an uncollided transport problem for a first-collision calculation.

    The problem stores the mesh, materials, point and volumetric sources,
    boundaries, and near-source regions used by :class:`UncollidedSolver`.
    Its near-source ray-tracing and conservation treatment follow
    C. Woodsford, J. C. Ragusa,
    and J. E. Morel, "Sweep-based uncollided-flux treatment on unstructured
    grids," Progress in Nuclear Energy, vol. 200, 106524, 2026,
    https://doi.org/10.1016/j.pnucene.2026.106524.

    Wrapper of :cpp:class:`opensn::UncollidedProblem`.
    )");
  unc_problem.def(
    py::init(
      [](py::kwargs& params)
      {
        return UncollidedProblem::Create(kwargs_to_param_block(params));
      }),
    R"(
    Construct an uncollided transport problem.

    Parameters
    ----------
    mesh : Mesh
        Cartesian three-dimensional spatial mesh.
    num_groups : int
        Number of energy groups.
    groupsets : List[Dict], default=[]
        Groupset definitions required by the common LBS problem interface.
        The uncollided calculation does not require a groupset angular
        quadrature. For volumetric sources, ``volumetric_source_directions``
        sets the angular quadrature for the rays independently of the
        groupset quadrature used in the collided solve.
    xs_map : List[Dict], default=[]
        Block-to-cross-section mappings. Total cross sections are used for
        attenuation and are recorded in the output file for compatibility
        checking by the collided problem.
    boundary_conditions : List[Dict], default=[]
        Vacuum or reflecting boundary conditions, using the same ``name`` and
        ``type`` entries as ``DiscreteOrdinatesProblem``. Reflecting boundaries
        are represented with directly projected image sources and must be
        planar, mutually orthogonal symmetry planes without an opposing
        reflecting plane. No image is made across a reflecting plane that
        contains a source.
    point_sources : List[pyopensn.source.PointSource], default=[]
        Explicit point sources, each given by ``strength``, without a
        ``strength_function`` or a start or end time: generation is steady.
        At least one point or volumetric source is required. Inside
        the domain a source must belong to a single cell; sources exactly on
        faces, edges, or vertices shared by more than one cell are rejected.
        A source on the domain boundary may be shared by several cells, for
        example at a corner of the domain. It emits into each of its cells only
        the fraction of its strength in the solid angle that the cell subtends.
        On a vacuum boundary the rest is counted as outflow. A source on
        :math:`k` reflecting boundaries has the strength of the whole source,
        whose image across those planes coincides with it: the uncollided flux
        is that of the whole strength, and the fraction :math:`2^{-k}` of it
        emitted into the domain is the production rate. At the corner of three
        reflecting planes, give the strength of the whole source; the
        production rate is one eighth of it. A source within :math:`10^{-6}` of
        a reflecting boundary but not on it is rejected.
    volumetric_sources : List[pyopensn.source.VolumetricSource], default=[]
        Volumetric sources, given by ``block_ids`` and ``group_strength`` only
        (no logical volume, no function, and no ``start_time`` or ``end_time``):
        a constant emission rate per unit
        volume in each group, in every cell of the listed blocks. They require
        ``method='ray_trace'`` and ``ray_tracer='material_hull'``. At every
        volume quadrature point, rays are traced towards the sources over an
        angular quadrature (see ``volumetric_source_directions``), folded at
        the reflecting boundaries, and the emission along each ray is
        integrated exactly, piece by piece between hull crossings; the
        scalar flux and the moments follow from the angular quadrature. The
        flux inside a source is then as accurate as outside, unlike point
        sources placed at quadrature points of the source. The flux of the
        volumetric sources is not corrected for conservation, whatever
        ``conservation_correction``. The balance table includes this flux as
        projected, so closure to round-off is not guaranteed.
    volumetric_source_directions : List[int], default=[32, 64, 16, 32]
        Angular quadrature of the volumetric sources: the numbers of polar
        (Gauss-Legendre) and azimuthal (uniform) directions over the whole
        sphere at points within 1.25 radii of the centre of the sphere that
        bounds the emitting cells and their images across the reflecting
        boundaries, then the numbers over the cone that holds that sphere at
        points farther away: exactly four numbers, [polar, azimuthal, polar,
        azimuthal], the polar numbers between 1 and 1024, a cap that bounds
        the cost of finding the Gauss-Legendre roots, and the azimuthal
        numbers between 1 and 4096. The cost of the volumetric sources is
        proportional to the number of directions; the error is that of the
        angular quadrature of a flux with the edges of the sources in it.
    near_source : List[pyopensn.logvol.LogicalVolume]
        Near-source ray-traced region for each point source, in the same order
        as ``point_sources``. With ``method='sweep'`` this list is required
        whenever point sources are provided. Its length must equal the number
        of point sources, and every point source must lie in its corresponding
        region. With ``method='ray_trace'`` it must be omitted.
    scattering_order : int, default=0
        Maximum spherical-harmonic order written to the HDF5 file. It must be
        at least the scattering order of the collided problem that consumes
        the file.
    exact_near_source_leakage : bool, default=False
        Integrate the face leakages and volume integrals of the near-source
        cells that share a vertex with a point source's cell exactly over
        direction, instead of with spatial quadrature. Without it, a source
        close to an edge or vertex of its cell can produce errors of tens of
        percent throughout the domain; with it, the result is much less
        sensitive to where the source lies in its cell. Each treated cell costs
        additional ray tracing. Non-convex cells keep the quadrature
        treatment.
    method : {'sweep', 'ray_trace'}, default='sweep'
        Treatment of the cells outside the near-source regions. ``'sweep'``
        solves the advection-removal equation of the uncollided flux in them
        with a sweep from the source outward. ``'ray_trace'`` ray traces every
        cell and applies the conservation correction of the near-source cells
        to all of them, from the source outward; there is then no sweep and no
        near-source region. Its cost is that of tracing every volume and face
        quadrature point of the mesh for every source, which
        ``ray_tracer='material_hull'`` keeps independent of the number of cells
        along each path.
    conservation_correction : bool, default=True
        Scale the flux and the outgoing leakage of each ray-traced cell by one
        factor per group so that the cell balances what enters it, from the
        source outward (Woodsford et al., 2026, Eqs. 24-25). ``False``
        requires ``method='ray_trace'`` and keeps in every cell the flux
        projected from its ray-traced values. The balance is then enforced in
        no cell, and the balance table, made of the removal of the projected
        flux and of the ray-traced leakage through the boundary, does not
        close. In return the flux of a cell depends on that cell alone: a
        cell with a poor outgoing leakage, for instance one cut by the edge of
        a beam, no longer changes the cells downwind of it, and the
        correction's pass over all cells is not made.
    ray_tracer : {'cell_walk', 'material_hull'}, default='cell_walk'
        How the optical depth between a point and a source is computed.
        ``'cell_walk'`` follows the path from cell to cell, at a cost
        proportional to the number of cells along it. ``'material_hull'``
        intersects the path only with the faces across which the block id
        changes and with the domain boundary, so its cost does not grow with
        the number of cells along the path. Both use the same quadrature
        points and give the same optical depth to round-off. With
        ``'material_hull'``, a point source must not lie on a face between two
        block ids.
    hull_tracer_backend : {'bvh', 'brute_force'}, default='bvh'
        Implementation of the ``'material_hull'`` ray tracer. ``'bvh'`` uses a
        bounding volume hierarchy. ``'brute_force'`` tests every triangle of
        the hull and is meant for verification. Ignored with ``'cell_walk'``.
    hull_tracer_leaf_size : int, default=4
        Largest number of triangles in a leaf of the hierarchy of
        ``hull_tracer_backend='bvh'``, between 1 and 64. Smaller leaves trade
        segment-triangle tests for segment-box tests.
    hull_tracer_search : {'auto', 'segment', 'cell_shaft', 'source_directions'}, default='auto'
        How the ``'material_hull'`` ray tracer finds the triangles a path can
        cross. The three searches give the same crossings, and so the same
        result to the last bit, except with reflecting boundaries and several
        point sources, where ``'source_directions'`` adds the images one source
        at a time and the results agree to round-off; they differ in cost and
        memory.

        ``'auto'`` is ``'source_directions'`` with ``method='ray_trace'`` and
        ``'segment'`` with ``method='sweep'``, except for the paths to image
        sources, which are traced from every cell with either method and use
        ``'source_directions'``.

        ``'segment'`` searches the hull for every path.

        ``'cell_shaft'`` searches it once for all the paths from a cell to a
        source, with the convex hull of the cell's bounding box and the
        source, and tests each of these paths against every triangle found.
        It pays off only when few triangles lie between the cell and the
        source.

        ``'source_directions'`` bins the triangles by direction seen from
        each source, and a path tests the triangles of its direction that are
        not farther from the source than its start point. There is no search,
        and the number of triangle tests per path does not grow with the size
        of the hull. Each rank holds one table per source at a time, whose
        size grows with ``hull_tracer_direction_bins``, and building it takes
        about as long as tracing a few thousand paths. It does not pay off
        for a small mesh on many ranks, or for the few near-source cells of
        ``method='sweep'`` with many sources.

        With reflecting boundaries, the paths to the images of a source are
        traced as straight paths to the source in the hull mirrored across the
        reflecting planes; ``'source_directions'`` then builds a second table
        for the source in that hull, and ``'cell_shaft'`` uses ``'segment'``
        for them.
    hull_tracer_direction_bins : int, default=128
        Number of bins along each side of the six faces of the cube of
        directions of ``hull_tracer_search='source_directions'``, between 1
        and 4096. More bins shorten the list a path goes through and lengthen
        the table, which every rank holds; its memory grows with the square of
        the number of bins. A table that would need more than 2 GiB while it
        is built is not built, and its source uses ``'segment'``, with a
        warning.
    hull_tracer_statistics : bool, default=False
        Report the work of the ``'material_hull'`` ray tracer at the end of
        :meth:`UncollidedSolver.Execute`, summed over the ranks and threads:
        the number of paths; of segments, a ray of a volumetric source folded
        at reflecting boundaries having several; of tests of a segment against a bound of
        triangles, which is a box of the hierarchy or the rectangle of a
        triangle in the table of directions; of segment-triangle tests; of
        crossings; of candidate sets, one per cell and source with
        ``'cell_shaft'`` and one per source and rank with
        ``'source_directions'``, two with reflecting boundaries; of box tests made to collect them and of
        triangles in them; the time spent finding the crossings; and the part
        of it spent building the candidate sets. The counts do not depend on
        the machine. The timing adds two clock readings per path. The same
        numbers are written to the diagnostics file, as attributes for the
        totals and as datasets for each cell. Ignored with ``'cell_walk'``,
        which writes none of them.

    Notes
    -----
    Point sources and volumetric sources given by blocks are supported by the
    uncollided generator. Uncollided generation must run on a Cartesian three-dimensional mesh. It
    requires exactly one MPI rank, except with ``method='ray_trace'`` and
    ``ray_tracer='material_hull'``, which run on any number of ranks and give
    a result that does not depend on the partitioning.

    Point-source placement affects spatial accuracy. The cell containing a
    source is represented by its exact cell average, but a source close to an
    edge or vertex of that cell is also close to its neighbors, whose flux is
    then poorly resolved by spatial quadrature unless
    ``exact_near_source_leakage`` is enabled. Exact balance after the
    near-source correction does not guarantee that the local flux shape is
    resolved; monitor the reported correction and verify mesh convergence.

    A volumetric source may also be approximated by weighted point sources, as
    in the Kobayashi benchmark example, with any method. Choose the source
    quadrature and mesh together so that those points lie well inside their
    cells, and verify convergence with respect to both discretizations; the
    flux inside the source converges slowly that way, because each point
    source is singular. ``volumetric_sources`` avoids that error.

    With ``options={'adjoint': True}`` the point sources are adjoint sources (for
    example, point detectors) and the file holds their adjoint uncollided flux for an
    adjoint collided problem. The file records the mode, and a collided problem in
    the other mode rejects it. ``SetAdjoint`` clears the point sources, as for any
    problem. The other ``options`` and ``use_gpus`` are inherited from the base class
    interface but have no effect on uncollided generation and should be omitted.

    The uncollided file generated by :class:`UncollidedSolver` is
    partition-independent and may be consumed by a serial or parallel collided
    calculation on the same mesh. The collided problem must use the same
    reflecting boundaries recorded in the file.
    Each reflected image source is ray traced to every finite-element volume
    quadrature point and projected directly into the spatial discretization.
    )");

  // discrete ordinate solver
  auto do_problem = py::class_<DiscreteOrdinatesProblem, std::shared_ptr<DiscreteOrdinatesProblem>,
                               LBSProblem>(
    slv,
    "DiscreteOrdinatesProblem",
    R"(
    Base class for discrete ordinates problems in Cartesian geometry.

    This class implements the algorithms necessary to solve a problem using the discrete ordinates method.
    When paired with a solver base, the result is a solver instance configured for a specific problem type
    (steady-state, transient, adjoint, k-eigenvalue, etc.).

    Wrapper of :cpp:class:`opensn::DiscreteOrdinatesProblem`.
    )"
  );
  do_problem.def(
    py::init(
      [](py::kwargs& params)
      {
        return DiscreteOrdinatesProblem::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    Construct a discrete ordinates problem with Cartesian geometry.

    Parameters
    ----------
    mesh : Mesh
        The spatial mesh.
    num_groups : int
        The number of energy groups to transport. Materials can have more groups, provided that
        no group beyond ``num_groups`` scatters or produces particles into a transported group.
    groupsets : List[Dict]
        A list of input parameter blocks, each block provides the iterative properties for a
        groupset. The inclusive ranges must partition all groups in order, starting at group 0
        and ending at ``num_groups - 1``, without gaps or overlaps. Each dictionary supports:

          - groups_from_to: List[int] (required)
              Two-entry list with the first and last group id for the groupset, e.g. ``[0, 3]``.
          - angular_quadrature: pyopensn.aquad.AngularQuadrature (required)
              Set an angular quadrature for every groupset. Its dimension must match the mesh.
              Its scattering order and ordered spherical harmonics must match groupset 0.
          - angle_aggregation_type: str, default='single'
              Angle aggregation method to use during sweeping: ``'polar'``, ``'single'``,
              ``'azimuthal'``, ``'quadrant'``, or ``'octant'``. ``'quadrant'`` (2D) and
              ``'octant'`` (3D) put all directions in the same quadrant or octant in one angle
              set. They require a Cartesian orthogonal mesh and a quadrature in which every
              direction has nonzero ``Omega_x`` and ``Omega_y`` (and, for ``'octant'``,
              ``Omega_z``), so each direction lies strictly inside one quadrant or octant.
          - inner_linear_method: str, default='petsc_richardson'
              Iterative method used for inner linear solves: ``'classic_richardson'``,
              ``'petsc_richardson'``, ``'petsc_gmres'``, ``'petsc_fgmres'``, or
              ``'petsc_bicgstab'``. ``'petsc_fgmres'`` is flexible GMRES with right
              preconditioning. It remains exact when the WGDSA or TGDSA preconditioner solves
              its diffusion system only approximately.
          - l_abs_tol: float, default=1.0e-6
              Inner linear solver absolute residual tolerance.
          - l_max_its: int, default=200
              Inner linear solver maximum iterations.
          - gmres_restart_interval: int, default=30
              GMRES restart interval, if GMRES is used.
          - allow_cycles: bool, default=True
              Whether cyclic dependencies are allowed in sweeps. AAH and CBC break them on
              CPUs and GPUs. With False, CBC rejects a cell cycle during setup.
              Groupsets that share a quadrature object must use the same value.
          - apply_wgdsa: bool, default=False
              Enable within-group DSA for this groupset. After each groupset iteration, one
              diffusion solve corrects the scalar flux of every group of the groupset. The
              system is block diagonal in energy: the source of group g is the change of its
              within-group scattering source, and the groups are not coupled, unless
              ``wgdsa_energy_coupling`` is set. With ``csda_enabled`` and charged-particle groups
              in the groupset, each group's diffusion operator also removes the CSDA
              slowing-down rate ``S_g / dE_g``, and the groups are solved one at a time in energy
              order, coupled by in-groupset scattering and slowing-down. See
              :ref:`theory_csda_wgdsa`.
          - wgdsa_energy_coupling: bool, default=False
              Couple the WGDSA corrections of the groupset in energy. The source of group g is
              the change of the scattering into g from every groupset group, and the groups are
              solved one at a time from the highest energy, each also receiving the in-groupset
              downscatter of the corrections of the groups above it. Upscatter of the
              corrections is not included, so groupsets dominated by upscatter gain less. Each
              group has its own diffusion solver, and ``wgdsa_direct_solve_threshold`` counts the
              unknowns of one group, so a run on one MPI process can factor every group directly.
              In 3D, that can cost more than ``wgdsa_solver_policy='iterative'``. Requires
              ``apply_wgdsa``. See :ref:`theory_wgdsa_energy_coupling`.
          - wgdsa_l_abs_tol: float, default=1.0e-4
              Residual tolerance of the WGDSA diffusion solve, relative to the norm of its
              right-hand side (the name is historical).
          - wgdsa_l_max_its: int, default=30
              WGDSA maximum iterations.
          - wgdsa_verbose: bool, default=False
              Verbose WGDSA output.
          - wgdsa_petsc_options: str, default=''
              PETSc options for the WGDSA solver of this groupset, without the options prefix,
              for example ``'-ksp_type gmres'``. With ``wgdsa_energy_coupling``, or with
              ``csda_enabled`` and charged-particle groups in the groupset, the groupset has one
              solver per group, and the options apply to each. The options reach only the
              solvers of this groupset. The options prefix of the solver is
              ``<problem name>_gs<groupset index>_wgdsa_``, or
              ``<problem name>_gs<groupset index>_wgdsa_g<group index>_`` with one solver per
              group. ``-ksp_rtol`` and ``-ksp_max_it`` replace ``wgdsa_l_abs_tol`` and
              ``wgdsa_l_max_its``.
          - wgdsa_solver_policy: {'auto', 'direct', 'iterative', 'petsc_options'}, default='auto'
              WGDSA diffusion solver policy. ``auto`` uses a direct PETSc LU solve on one MPI
              process at or below ``wgdsa_direct_solve_threshold`` global unknowns, and
              conjugate gradients preconditioned by BoomerAMG otherwise. ``petsc_options`` lets
              ``wgdsa_petsc_options`` control the PETSc KSP/PC setup.
          - wgdsa_direct_solve_threshold: int, default=20000
              Maximum global WGDSA diffusion unknown count for the automatic direct solve, the
              number of spatial nodes times the number of groups in the groupset. With
              ``wgdsa_energy_coupling`` or CSDA, the groups are solved one at a time, so the count
              is that of one group.
          - wgdsa_boundary_closure: {'closure_r', 'marshak', 'dirichlet'}, default='closure_r'
              Boundary condition of the WGDSA diffusion correction on vacuum, isotropic and
              arbitrary boundaries. ``closure_r`` blends the Marshak form written with the
              quadrature's partial current (face mass coefficient 2 beta_f, beta_f the
              quadrature's half-range moment, against the analytic 1/2) on thin boundary
              cells with the half-range transport form on thick ones, uses beta_f as the
              floor of the interior penalty, and is faster than ``marshak`` when boundary
              cells are many mean free paths thick; ``marshak`` imposes the natural Marshak
              condition, a face mass term with coefficient 1/2; ``dirichlet`` (OpenSn's
              original) imposes a zero correction weakly (interior-penalty term). Reflecting
              boundaries are zero-current, except that on a reflecting boundary that lags
              its incoming flux, WGDSA imposes the inward partial current of the change of
              the lagged flux.
          - apply_tgdsa: bool, default=False
              Enable two-grid DSA for this groupset. After each groupset iteration (after
              WGDSA), one energy-collapsed diffusion solve corrects the error mode that the
              scattering between the groups of the groupset couples. Requires at least two
              groups in the groupset.
          - tgdsa_l_abs_tol: float, default=1.0e-4
              Residual tolerance of the TGDSA diffusion solve, relative to the norm of its
              right-hand side (the name is historical).
          - tgdsa_l_max_its: int, default=30
              TGDSA maximum iterations.
          - tgdsa_verbose: bool, default=False
              Verbose TGDSA output.
          - tgdsa_petsc_options: str, default=''
              PETSc options for the TGDSA solver of this groupset, without the options prefix,
              for example ``'-ksp_type gmres'``. The options reach only this solver. Its
              options prefix is ``<problem name>_gs<groupset index>_tgdsa_``. ``-ksp_rtol``
              and ``-ksp_max_it`` replace ``tgdsa_l_abs_tol`` and ``tgdsa_l_max_its``.
          - tgdsa_solver_policy: {'auto', 'direct', 'iterative', 'petsc_options'}, default='auto'
              TGDSA diffusion solver policy. ``auto`` uses a direct PETSc LU solve on one MPI
              process at or below ``tgdsa_direct_solve_threshold`` global unknowns, and
              conjugate gradients preconditioned by BoomerAMG otherwise. ``petsc_options`` lets
              ``tgdsa_petsc_options`` control the PETSc KSP/PC setup.
          - tgdsa_direct_solve_threshold: int, default=20000
              Maximum global TGDSA diffusion unknown count for the automatic direct solve, the
              number of spatial nodes.
          - tgdsa_boundary_closure: {'closure_r', 'marshak', 'dirichlet'}, default='closure_r'
              Boundary condition of the TGDSA diffusion correction, with the same choices
              and boundaries as ``wgdsa_boundary_closure``.
          - wgdsa_h_perp_convention: {'face_side', 'cell'}, default='face_side'
              Penalty length of the WGDSA MIP operator. ``face_side`` uses the face-dependent
              orthogonal length (3V/A_f tet, V/A_f hex and quad, 2V/A_f triangle) capped by four
              times the smallest height of the face's PWLD side simplices, with an extra factor 2
              on polygons and polyhedra; the cap keeps the operator positive definite on strongly
              distorted cells and is inactive on regular ones. ``cell`` (OpenSn's original) uses
              the cell-wide lengths 3V/S (tet) and V/S (hex) with the extra factor 2, and on
              polygons the face-dependent lengths without the cap or the factor 2. On polyhedra
              its penalty is larger (six times on cubes), which slows DSA on cells a few mean free
              paths thick; on polygons it is half the ``face_side`` penalty and can make the
              operator indefinite on strongly distorted cells.
          - tgdsa_h_perp_convention: {'face_side', 'cell'}, default='face_side'
              Penalty length of the TGDSA MIP operator, as ``wgdsa_h_perp_convention``.
    xs_map : List[Dict]
        A list of mappings from block ids to cross-section definitions. Each dictionary supports:
          - block_ids: List[int] (required)
              Mesh block IDs to associate with the cross section.
          - xs: pyopensn.xs.MultiGroupXS (required)
              Cross-section object to assign to the specified blocks.
    boundary_conditions: List[Dict], default=[]
        A list containing tables for each boundary specification. Each dictionary supports:
          - name: str (required)
              Boundary name that identifies the specific boundary.
          - type: {'vacuum', 'isotropic', 'reflecting', 'arbitrary'} (required)
              Boundary type specification.
          - group_strength: List[float], optional
              Required when ``type='isotropic'``. Isotropic strength per group.
          - start_time: float, optional
              Active start time for isotropic boundaries only. Defaults to -infinity.
          - end_time: float, optional
              Active end time for isotropic boundaries only. Defaults to infinity.
          - function: AngularFluxFunction, optional
              Required when ``type='arbitrary'`` unless ``time_function`` is supplied. Callable
              that returns incoming angular flux from group and direction.
          - time_function: AngularFluxTimeFunction, optional
              Required when ``type='arbitrary'`` unless ``function`` is supplied. Callable that
              returns incoming angular flux from group, direction, and time.

        Isotropic boundaries may use ``start_time``/``end_time`` for simple on/off behavior.
        Arbitrary boundaries must specify exactly one of ``function`` or ``time_function``; use
        ``time_function`` for time-dependent arbitrary inflow and handle any active window inside
        that callback.
    point_sources: List[pyopensn.source.PointSource], default=[]
        A list of point sources.
    volumetric_sources: List[pyopensn.source.VolumetricSource], default=[]
        A list of volumetric sources.
    options : Dict, default={}
        A block of optional configuration parameters, including:
          - max_mpi_message_size: int, default=4194304
              Maximum size in bytes of one sweep MPI message. Larger angular-flux transfers
              are split into messages of at most this size.
              The minimum is 1024 bytes, including the OpenSn message header where present.
              All ranks must use the same limit. GPU CBC applies it separately to each
              control message and each payload chunk.
          - max_mpi_outstanding_sends: int, default=0
              Maximum number of sweep MPI sends that each rank may have posted and not yet
              completed. Further messages wait until earlier ones complete, and an angle set
              whose messages exceed the limit sends them in turn. With CSDA, a psi message and
              its psiE partner count as 2 sends and are posted together when no other send is
              outstanding, so a limit of 1 allows 2 posted sends. Set it below the network
              transmit queue size when MPI runs out of transmit resources, for example below
              ``FI_CXI_DEFAULT_TX_SIZE`` on Slingshot when MPICH warns about rendezvous message
              resource exhaustion. The solution does not depend on it. 0 means no limit. Must
              be at least 0. Requires ``use_gpus=False`` when positive. Ordinary and delayed
              host CBC sends share one limit per rank and groupset.
          - restart_writes_enabled: bool, default=False
              Enable restart dump writes for solvers that support restart output.
          - write_delayed_psi_to_restart: bool, default=True
              Include delayed sweep angular-flux buffers in steady-state restart dumps. These
              buffers are optional when a steady-state restart is used only as a transient
              initial condition because the transient initialization can reconstruct angular
              state from the flux moments. Time-dependent restart dumps always include them,
              regardless of this option, because continuing a transient requires them whenever
              the problem has delayed sweep angular state, including partitioned parallel,
              reflected-boundary, and cyclic-sweep cases.
          - write_angular_flux_to_restart: bool, default=True
              Include stored angular fluxes in steady-state restart dumps when
              ``save_angular_flux=True``. They are optional when a steady-state restart is used
              only as a transient initial condition. Time-dependent restart dumps always
              include them, regardless of this option, because continuing a transient requires
              them.
          - read_restart_path: str, default=''
              File stem for reading a full restart. Scalar flux and precursor data can be
              remapped when the MPI rank count or mesh partition changes. Full transient
              continuation still requires the original partitioned angular state layout.
          - read_initial_condition_path: str, default=''
              File stem for reading restart data as an initial condition. Cannot be combined
              with ``read_restart_path``. A steady-state restart may be used by
              ``TransientSolver`` through this option. The first ``TransientSolver.Initialize()``
              loads it once; later initializations continue from the problem's current state.
          - write_restart_path: str, default=''
              File stem for restart dump writes. OpenSn appends the MPI rank and
              ``.restart.h5`` to this stem.
          - write_restart_time_interval: int, default=0
            (must be 0 or >=30)
          - use_precursors: bool, default=True if a material is fissionable
            Enable delayed neutrons. With ``False`` every solve (steady-state, k-eigenvalue and
            transient) uses prompt neutrons only, even if the cross sections have delayed-neutron
            data; a k-eigenvalue solve then gives the prompt eigenvalue. When it is not given, it
            is ``True`` exactly when the active cross-section map has a fissionable material, and
            it is re-evaluated by later ``SetXSMap`` calls. A given value is treated as user intent
            and remains active across later ``SetXSMap`` calls, even if the current XS map
            temporarily contains no precursor-bearing material. When XS maps are swapped, existing
            precursor concentrations are remapped by cell and precursor-family index; new families
            start at zero and removed families are discarded. If any fissionable material in the
            active map has precursor data and ``use_precursors=True``, all fissionable materials in
            that map must have precursor data. Non-fissionable materials may have zero precursors.
          - delayed_neutrons: bool, default=True if a material is fissionable
            Alias of ``use_precursors``. Give at most one of the two names.
          - use_source_moments: bool, default=False
            Use the problem's source moments in place of volumetric, point and prescribed
            incident sources. Reflecting boundaries remain active. Provide the moments
            (e.g. with ``ReadSourceMoments``) after creating the problem and before solving.
            A solve without them raises ``ValueError``. They are an external source, so the
            k-eigenvalue solvers reject a problem with this option.
          - save_angular_flux: bool, default=False
            Store angular flux state (`psi`) for transient mode, angular-flux
            field functions, and angular-flux I/O.
          - deterministic_sweeps: bool, default=False
            Make every sweep bitwise reproducible from run to run: the scalar flux moments and
            face outflows are summed on the host from stored angular fluxes in a fixed angle order
            instead of in the order that MPI messages and GPU threads complete. Stores the angular
            flux in host memory without enabling ``save_angular_flux``. GPU sweeps also copy it to
            the host after every sweep, which makes them roughly 2-5 times slower. Meant for
            debugging and reproducible comparisons.
            The option covers the sweeps only. With CMFD on several ranks, a SuperLU_DIST
            coarse solve can still change the last bits. An iterative coarse solver without a
            factorization does not. Set both its Krylov method and its preconditioner with the
            ``petsc_options`` of :class:`pyopensn.solver.CMFDAcceleration`, for example
            ``"-ksp_type fgmres -pc_type asm"``. Setting only the Krylov method keeps the
            SuperLU_DIST factorization as its preconditioner.
          - adjoint: bool, default=False
          - allow_quadrature_aliasing: bool, default=False
            Accept an angular quadrature that aliases a large part of the anisotropic scattering
            source. By default the problem raises ``ValueError`` when the aliased part can exceed
            0.1 per collision in a group: the solution can then be wrong and the iteration can
            diverge. The angular quadrature section of the user guide defines the aliasing.
          - csda_enabled: bool, default=False
            Enable CSDA charged-particle transport for CEPXS data loaded with
            ``csda_format=True``. CSDA requires a Cartesian
            :class:`SteadyStateSourceSolver` solve, ``sweep_type='AAH'``, CPU
            sweeps, no ``apply_tgdsa`` in any groupset, and charged-particle
            group ranges that are not split across groupsets. ``apply_wgdsa``
            uses a CSDA diffusion operator in groupsets with charged-particle
            groups. All materials must supply identical per-group energy bounds
            or omit them; at least one material must supply the shared structure.
          - dsa_void_sigma_tr: float, default=1e-12
            Transport cross section (1/cm) below which, in magnitude, a group of a material is
            void for the diffusion acceleration methods (WGDSA, TGDSA, SCDSA, and CMFD). In such
            groups they use the diffusion coefficient ``V/S`` instead of ``1/(3 sigma_tr)``: the
            largest, over the connected regions of the material's cells, of a region's volume
            over the area of its faces that border another material or a non-reflecting
            boundary. In r-z and 1D spherical geometry the volume and area are those of the
            revolved region. Regions without such faces, such as a void enclosed by reflecting
            boundaries, are skipped, and a material with no other region keeps
            ``1/(3 sigma_tr)``, which is limited to ``1/(3e-12)``. CMFD instead compares the
            transport cross section of a coarse cell, homogenized over its materials, with the
            threshold. Below it, CMFD uses the weighted average of the materials' coefficients
            described above.
            Otherwise it uses ``1/(3 sigma_tr)`` of the homogenized cross section. SMM rejects
            a problem with a void group, or a group with a zero transport cross section, in the
            accelerated groupset. Must be at least 0. With 0 no group is void. The void groups
            follow the current cross sections, but the regions are found when the problem is built
            and again whenever it is rebuilt: by ``SetXSMap``, by ``SetBoundaryOptions``, and by a
            change of mode through ``SetAdjoint``, ``SetForward``, ``SetTimeDependentMode``, or
            ``SetSteadyStateMode``. Boundary changes matter because faces on reflecting boundaries
            do not count toward the area. A material that becomes void through
            ``MultiGroupXS.Scale`` keeps its cross-section coefficient ``1/(3 sigma_tr)``, limited
            to ``1/(3e-12)``, until the next rebuild. The option changes only the convergence of the
            iterations, not the converged solution.
          - verbose_inner_iterations: bool, default=True
            Print inner iteration details, including WGS and AGS iterations.
          - verbose_outer_iterations: bool, default=True
            Print outer solver progress, including PI/NLKE iterations and transient steps.
          - power_default_kappa: float, default=3.20435e-11
          - field_function_prefix_option: {'prefix', 'solver_name'}, default='prefix'
          - field_function_prefix: str, default=''
          - fused_aao_sweep: bool, default=False
            Use the fused all-at-once GPU scheduler for ``AAH`` sweeps. Each kernel launch
            sweeps the current level of up to 256 ready angle sets instead of one, which
            reduces launch count when individual levels are too small to fill the GPU. Up to
            ``fused_aao_lanes`` such runs are in flight at once, so angle sets that become
            ready later (for example when upstream angular fluxes arrive from another rank)
            start without waiting for the others. The solution matches the default scheduler
            to floating-point rounding. Requires ``sweep_type="AAH"`` and ``use_gpus=True``.
            Otherwise construction raises an error.
          - fused_aao_lanes: int, default=8
            With ``fused_aao_sweep=True``, the number of fused runs (each a batch of angle
            sets on its own GPU stream) that may be in flight at once on each rank. Must be at
            least 1. Ignored unless ``fused_aao_sweep=True``.
          - sweep_setup_threads: int, default=0
              Maximum host threads per rank for sweep ordering and FLUDS setup, including
              rebuilds. Independent work limits the thread count.
              Zero uses the OpenSn thread count (OPENSN_NUM_THREADS, default one).
              Positive values are capped at that count.
          - gpu_cbc_sweep_workers: int, default=8
              Number of sweep worker threads on each MPI rank for each groupset of a GPU ``CBC``
              sweep. The number of angle sets of the groupset limits it. Each worker uses its own
              GPU stream. ``OPENSN_NUM_THREADS`` does not change it. GPU CBC requires MPI
              initialized with ``MPI_THREAD_MULTIPLE``. Each groupset has its own worker pool on
              each rank. A groupset with ordinary sends or receives also uses one MPI progress
              thread on that rank. The calling thread exchanges lagged data after ordinary traffic
              finishes. The workers and the progress thread poll while they have no work. Set the
              number of workers below the number of cores bound to each rank, so that each of these
              threads has its own core. On Linux, OpenSn prints a warning if rank 0 has fewer cores
              than threads. Must be at least 1. OpenSn ignores it unless ``sweep_type="CBC"`` and
              ``use_gpus=True``.

        These options are applied at problem creation.
    sweep_type : str, default="AAH"
        The sweep type to use. Must be one of `AAH` or `CBC`. Defaults to `AAH`.
        Both sweep types support time-dependent (transient) mode.
    time_dependent : bool, default=False
        If true, the problem starts in time-dependent mode. Otherwise it starts in
        steady-state mode. Requires ``options.save_angular_flux=True`` and
        ``VELOCITY`` or ``INV_VELOCITY`` data in every cross section.
        Both ``AAH`` and ``CBC`` sweep types support time-dependent mode on CPUs and GPUs.
    uncollided_flux : str, default=""
        HDF5 file generated by :class:`UncollidedSolver`. For steady-state
        fixed-source calculations, OpenSn uses its moments to construct the
        first-collision scattering and fission source, solves for the collided
        component, and adds the uncollided moments back to the converged state.
        The file must have been generated in this problem's transport mode
        (forward, or adjoint for point detectors), and the mode cannot be
        changed afterwards. In adjoint mode the first-collision source uses the
        transposed scattering and production matrices. The file must match the
        current group count, mesh cell IDs, cell-node layout and coordinates,
        total cross sections, and reflecting boundary set. Its maximum moment order must be at least
        this problem's scattering order. The file must list every cell of the
        mesh exactly once. The same file may be read by any MPI partitioning of
        the matching mesh. Each rank scans the cell IDs and node counts of the
        whole file in bounded chunks, then reads the coordinates, total cross
        sections, and moments of its own cells only, so the memory of the read
        follows the local mesh. The first-collision source
        replaces the fixed sources, so the problem must not also have volumetric
        or point sources or incoming-flux (isotropic or arbitrary) boundaries,
        and its cross sections cannot be replaced.
    use_gpus : bool, default=False
        A flag specifying whether GPU acceleration is used for the sweep. Both
        ``AAH`` and ``CBC`` sweep types support GPU acceleration. With ``sweep_type="AAH"`` and
        ``fused_aao_sweep=False``, each rank launches angle sets on a pool of host
        threads. ``OPENSN_NUM_THREADS``, if set, caps its size. Otherwise the pool
        has one thread per angle set. With ``sweep_type="CBC"``, construction raises
        ``RuntimeError`` on every rank if the GPU of any rank lacks double-precision atomic
        addition or does not permit the block size or kernel-argument size of this build.
        With GPU sweeps, construction raises ``RuntimeError`` on a rank that owns a cell
        with more than 10 spatial degrees of freedom.

    Notes
    -----
    Construction validates and builds the runtime problem. It is collective. Use equivalent input
    on every MPI rank.

    OpenSn automatically assembles source moments on the device for eligible sweeps.
    Source and moment callbacks use host assembly when the sweep needs them.
    )"
  );
  do_problem.def(
    "SetTimeDependentMode",
    py::overload_cast<>(&DiscreteOrdinatesProblem::SetTimeDependentMode),
    R"(
    Set the problem to time-dependent mode.

    Notes
    -----
    Switch problem from steady-state to time-dependent mode. This updates problem
    internals (sweep chunk mode and source-function) while preserving user boundary
    conditions and fixed sources.

    Requires ``options.save_angular_flux=True`` at problem creation and ``VELOCITY`` or
    ``INV_VELOCITY`` data in every cross section. Not supported for adjoint, curvilinear,
    or uncollided-flux problems. An unsupported request raises ``ValueError`` before any
    state changes.

    This is a collective operation and must be called on all ranks.
    )"
  );
  do_problem.def(
    "SetSteadyStateMode",
    &DiscreteOrdinatesProblem::SetSteadyStateMode,
    R"(
    Set the problem to steady-state mode.

    Notes
    -----
    Switch problem from time-dependent to steady-state mode. This updates problem
    internals (sweep chunk mode and source-function) while preserving user boundary
    conditions and fixed sources.

    This is a collective operation and must be called on all ranks.
    )"
  );
  do_problem.def(
    "IsTimeDependent",
    &DiscreteOrdinatesProblem::IsTimeDependent,
    R"(
    Return ``True`` if the problem is currently in time-dependent mode.
    )"
  );
  do_problem.def(
    "SetBoundaryOptions",
    [](DiscreteOrdinatesProblem& self, py::kwargs& params)
    {
      bool clear_boundary_conditions = false;
      std::vector<InputParameters> boundary_params;
      for (auto [key, value] : params)
      {
        auto c_key = key.cast<std::string>();
        if (c_key == "clear_boundary_conditions")
          clear_boundary_conditions = value.cast<bool>();
        else if (c_key == "boundary_conditions")
        {
          auto boundaries = value.cast<py::list>();
          for (std::size_t i = 0; i < boundaries.size(); ++i)
          {
            InputParameters input = DiscreteOrdinatesProblem::GetBoundaryOptionsBlock();
            input.AssignParameters(pyobj_to_param_block("",
                                                        boundaries[i].cast<py::dict>(),
                                                        "boundary_conditions[" +
                                                          std::to_string(i) + "]"));
            boundary_params.push_back(std::move(input));
          }
        }
        else
          throw std::invalid_argument("SetBoundaryOptions: unknown argument '" + c_key +
                                      "'; expected 'boundary_conditions' or "
                                      "'clear_boundary_conditions'.");
      }
      if (clear_boundary_conditions or not boundary_params.empty())
        self.SetBoundaryOptions(boundary_params, clear_boundary_conditions);
    },
    R"(
    Set or clear boundary conditions.

    Parameters
    ----------
    clear_boundary_conditions: bool, default=False
        If true, all current boundary conditions are deleted.
    boundary_conditions: List[Dict]
        A list of boundary condition dictionaries. Each dictionary supports:
          - name: str (required)
              Boundary name that identifies the specific boundary.
          - type: {'vacuum', 'isotropic', 'reflecting', 'arbitrary'} (required)
              Boundary type specification.
          - group_strength: List[float], optional
              Required when ``type='isotropic'``. Isotropic strength per group.
          - start_time: float, optional
              Active start time for isotropic boundaries only. Defaults to -infinity.
          - end_time: float, optional
              Active end time for isotropic boundaries only. Defaults to infinity.
          - function: AngularFluxFunction, optional
              Required when ``type='arbitrary'`` unless ``time_function`` is supplied. Callable
              that returns incoming angular flux from group and direction.
          - time_function: AngularFluxTimeFunction, optional
              Required when ``type='arbitrary'`` unless ``function`` is supplied. Callable that
              returns incoming angular flux from group, direction, and time.

        Isotropic boundaries may use ``start_time``/``end_time`` for simple on/off behavior.
        Arbitrary boundaries must specify exactly one of ``function`` or ``time_function``; use
        ``time_function`` for time-dependent arbitrary inflow and handle any active window inside
        that callback.

    Notes
    -----
    A GPU angle set may reflect onto itself when each direction maps to itself.
    Each such direction must satisfy :math:`|\Omega \cdot n| \le 10^{-12}` for every face of the
    reflecting boundary.

    Mode transitions via :meth:`LBSProblem.SetAdjoint` clear isotropic and arbitrary boundaries,
    which become vacuum, and keep vacuum and reflecting boundaries. Apply the boundary sources of
    the new mode with this method before solving.

    This is a collective operation and must be called on all ranks.
    )"
  );
  do_problem.def(
    "ZeroPsi",
    [](DiscreteOrdinatesProblem& self)
    {
      self.ZeroPsi();
    },
    R"(
    Zero the angular-flux storage.
    )"
  );
  do_problem.def(
    "GetPsi",
    [](DiscreteOrdinatesProblem& self)
    {
      const auto& psi = self.GetPsiNewLocal();
      py::list psi_list;
      for (std::size_t gs = 0; gs < psi.GetNumGroupsets(); ++gs)
      {
        // Nodal order: node > direction > group.
        const auto vec = psi.GetNodalVector(gs);
        auto array = py::array_t<double>(static_cast<py::ssize_t>(vec.size()));
        std::copy(vec.begin(), vec.end(), static_cast<double*>(array.mutable_data()));
        psi_list.append(array);
      }
      return psi_list;
    },
    R"(
    Return psi as a list of NumPy arrays (float64), one per groupset.

    The values in each array are ordered by node, then direction, then group: the nodes of
    the local cells in the order of the ``node_locations`` of :meth:`GetLocalCellData`, the
    directions of the groupset's quadrature, and the groups of the groupset. The array of a
    groupset whose angular flux is not stored is empty.

    The arrays are copies of the current angular-flux state. Mutating them does not
    mutate the problem. With an uncollided flux they hold only the collided part.
    )"
  );
  do_problem.def(
    "GetAngularFieldFunctionList",
    [](DiscreteOrdinatesProblem& self, py::list groups, py::list angles)
    {
      std::vector<unsigned int> group_ids;
      std::vector<size_t> angle_ids;
      group_ids.reserve(groups.size());
      angle_ids.reserve(angles.size());

      for (py::handle g : groups)
        group_ids.push_back(g.cast<unsigned int>());
      for (py::handle a : angles)
        angle_ids.push_back(a.cast<size_t>());

      auto ff_list = self.CreateAngularFluxFieldFunctionList(group_ids, angle_ids);
      py::list out;
      for (const auto& ff : ff_list)
        out.append(ff);
      return out;
    },
    R"(
    Create field functions for selected angular flux components.

    For steady-state problems, either ``save_angular_flux=True`` or
    ``deterministic_sweeps=True`` stores the angular flux. With both options
    off, the returned field functions contain zeros. Transient problems
    require ``save_angular_flux=True`` even with deterministic sweeps.

    Example
    -------
    .. code-block:: python

       solver.Initialize()
       solver.Execute()
       ang_ff = phys.GetAngularFieldFunctionList(groups=[0], angles=[0])

    For transient/time-dependent runs, each field function is still a snapshot. Either call
    this after each timestep to create a fresh object or keep the returned object and call
    ``Update()`` after each timestep before exporting or interpolating it. Two common patterns
    are:

    1) Use ``TransientSolver.Execute()`` with a post-advance callback:

    .. code-block:: python

       solver = TransientSolver(problem=phys)
       solver.Initialize()
       ang_ff = phys.GetAngularFieldFunctionList(groups=[0], angles=[0])

       def post_advance():
           for ff in ang_ff:
               ff.Update()
           FieldFunctionGridBased.ExportMultipleToPVTU(ang_ff, "angular_flux_t")

       solver.SetPostAdvanceCallback(post_advance)
       solver.Execute()

    2) Use a custom Python loop with ``TransientSolver.Advance()``:

    .. code-block:: python

       solver = TransientSolver(problem=phys)
       solver.Initialize()
       ang_ff = phys.GetAngularFieldFunctionList(groups=[0], angles=[0])
       for _ in range(num_steps):
           solver.Advance()
           for ff in ang_ff:
               ff.Update()
           FieldFunctionGridBased.ExportMultipleToPVTU(ang_ff, "angular_flux_t")

    Parameters
    ----------
    groups : List[int]
        Global group indices to export.
    angles : List[int]
        Angle indices within the groupset quadrature for each group.

    Returns
    -------
    List[pyopensn.fieldfunc.FieldFunctionGridBased]
        Field functions for the requested ``(group, angle)`` pairs. Each returned field function
        is a snapshot, but supports ``CanUpdate()`` and ``Update()`` while its owning problem is
        alive.
    )",
    py::arg("groups"),
    py::arg("angles")
  );
  do_problem.def(
    "ComputeLeakage",
    [](DiscreteOrdinatesProblem& self, py::list bnd_names)
    {
      auto grid = self.GetGrid();
      std::map<std::uint64_t, std::string> allowed_bd_ids = grid->GetBoundaryIDMap();
      const auto coord_sys = grid->GetCoordinateSystem();
      const auto mesh_type = grid->GetType();
      const auto dim = grid->GetDimension();
      // Resolve the requested boundaries, preserving user order. An empty list selects all.
      std::vector<std::uint64_t> bndry_ids;
      if (not bnd_names.empty())
      {
        for (py::handle name : bnd_names)
        {
          const auto sname = name.cast<std::string>();
          const auto bid = self.FindBoundaryID(sname);
          if (not bid.has_value())
            throw std::invalid_argument("ComputeLeakage: Boundary name '" + sname +
                                        "' is not valid for this problem.");
          bndry_ids.push_back(*bid);
        }
      }
      else
      {
        bndry_ids = self.GetGrid()->GetUniqueBoundaryIDs();
      }
      // compute the leakage
      std::map<std::uint64_t, std::vector<double>> leakage = ComputeLeakage(self, bndry_ids);
      const bool rz_ortho = (coord_sys == CoordinateSystemType::CYLINDRICAL &&
                             mesh_type == MeshType::ORTHOGONAL && dim == 2);

      auto ToRZName = [](const std::string& name)
      {
        if (name == "xmin") return std::string("rmin");
        if (name == "xmax") return std::string("rmax");
        if (name == "ymin") return std::string("zmin");
        if (name == "ymax") return std::string("zmax");
        return name;
      };

      // convert result to native Python
      py::dict result;
      for (const auto& bndry_id : bndry_ids)
      {
        const auto it = leakage.find(bndry_id);
        if (it == leakage.end())
          continue;
        // construct numpy array and copy contents
        const auto& grp_wise_leakage = it->second;
        py::array_t<double> np_vector(static_cast<py::ssize_t>(grp_wise_leakage.size()));
        auto buffer = np_vector.request();
        auto *np_vector_data = static_cast<double*>(buffer.ptr);
        std::copy(grp_wise_leakage.begin(), grp_wise_leakage.end(), np_vector_data);
        std::string name = allowed_bd_ids.at(bndry_id);
        if (rz_ortho)
          name = ToRZName(name);
        result[py::str(name)] = std::move(np_vector);
      }

      return result;
    },
    R"(
    Compute leakage for the problem.

    Parameters
    ----------
    bnd_names : List[str]
        A list of boundary names for which leakage should be computed. An empty list selects all
        boundaries. RZ problems use rmin, rmax, zmin, and zmax.

    Returns
    -------
    Dict[str, numpy.ndarray]
        A dictionary mapping boundary names to group-wise leakage vectors.
        Each array contains the net leakage (per group): the outgoing partial current minus the
        incoming partial current, integrated over the corresponding boundary surface. On a
        vacuum boundary this equals the outgoing current; on a boundary with an incident flux it
        is reduced by the inflow and can be negative; on a reflecting boundary it vanishes at
        convergence. In RZ geometry the surface integral covers the full revolution.
        After a transient step both partial currents are evaluated at the time of the transport
        solve. This is the midpoint for Crank-Nicolson and the endpoint for backward Euler and BDF2.
        In adjoint mode the sweep runs along the opposite directions, so the value is the net
        adjoint current entering the domain: the adjoint flux in the directions that enter the
        domain minus that in the directions that leave it, each weighted by
        :math:`|\Omega\cdot n|`. On a vacuum boundary it is the adjoint flux of the particles
        entering through the boundary.
        For a problem with an uncollided flux the arrays hold the leakage of the collided part
        alone, since the angular flux holds only that part. The uncollided outflow is the
        ``uncollided_outflow_rate`` of :py:meth:`ComputeBalanceTable`, in total over all
        boundaries and groups.

    Notes
    -----
    The outgoing current comes from the outflow tallies of the last sweeps. If the last solve stored
    the angular flux (``save_angular_flux=True``, ``deterministic_sweeps=True``, or time-dependent
    mode) and nothing has replaced it since, the incoming current is the one those sweeps used, as
    the solve recorded it, so boundary options set after the solve do not change it. Otherwise, the
    incoming current is read from the boundaries as they are now. With ``use_source_moments`` the
    sweeps apply no boundary source, so a boundary that is not reflecting then contributes no
    incoming current. :py:meth:`ZeroPsi`, :py:meth:`ReadAngularFluxes`, and restart data replace
    the stored angular flux and discard the record, but the outflow tallies keep the values of the
    last sweep.

    After a time step with ``theta < 1`` the sweeps solve for the angular flux at
    :math:`t^{n+\theta}`, so the leakage is at that time, not at the end of the step.
    Time-dependent mode stores the angular flux, so every completed time step records the incoming
    angular flux its sweeps used, including that of time-dependent boundary sources.

    Collective. Every rank must call it with the same boundaries.

    Raises
    ------
    ValueError
        If a boundary name is not valid for the problem, or if a time step failed after its sweeps
        began to overwrite the stored angular flux, so that it mixes two time levels. A solve that
        completes ends that state.
    )",
    py::arg("bnd_names")
  );

  // discrete ordinates curvilinear problem
  auto do_curvilinear_problem = py::class_<DiscreteOrdinatesCurvilinearProblem,
                                           std::shared_ptr<DiscreteOrdinatesCurvilinearProblem>,
                                           DiscreteOrdinatesProblem>(
    slv,
    "DiscreteOrdinatesCurvilinearProblem",
    R"(
    Base class for discrete ordinates problems in curvilinear geometry.

    Wrapper of :cpp:class:`opensn::DiscreteOrdinatesCurvilinearProblem`.
    )"
  );
  do_curvilinear_problem.def(
    py::init(
      [](py::kwargs& params)
      {
        return DiscreteOrdinatesCurvilinearProblem::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    Construct a discrete ordinates problem for curvilinear geometry.

    Two geometries are supported: 2D cylindrical (``r-z``, a 2D mesh with
    ``coord_sys="cylindrical"`` and :class:`pyopensn.aquad.GLCProductQuadrature2DRZ`) and 1D
    spherical (a 1D radial mesh with ``coord_sys="spherical"`` and
    :class:`pyopensn.aquad.GLProductQuadrature1DSpherical`; boundaries ``zmin`` (inner) and
    ``zmax`` (outer), and a mesh starting at r = 0 is a solid sphere whose center needs no
    boundary condition). Groupsets must use ``angle_aggregation_type`` ``'azimuthal'`` or
    ``'single'``, ``sweep_type`` must be ``'AAH'`` or ``'CBC'``, and time-dependent problems and GPU
    acceleration are not supported. Integrated quantities are reported for the full revolution
    (``r-z``) or the full sphere.

    Warnings
    --------
       DiscreteOrdinatesCurvilinearProblem is **experimental** and should be used with caution!

    Parameters
    ----------
    mesh : Mesh
        The spatial mesh. Its geometry type (cylindrical or spherical) is taken directly from
        the mesh -- e.g. from the ``coord_sys`` argument used to build it with a mesh
        generator. There is no separate ``coord_system`` parameter on this class; supplying
        one is rejected as an unknown parameter.
    num_groups : int
        The number of energy groups to transport. Materials can have more groups, provided that
        no group beyond ``num_groups`` scatters or produces particles into a transported group.
    groupsets : list of dict
        A list of input parameter blocks, each block provides the iterative properties for a
        groupset. Each dictionary supports:

          - groups_from_to: List[int] (required)
              Two-entry list with the first and last group id for the groupset, e.g. ``[0, 3]``.
          - angular_quadrature: pyopensn.aquad.AngularQuadrature (required)
              Set an angular quadrature for every groupset. Its dimension must match the mesh.
              Its scattering order and ordered spherical harmonics must match groupset 0.
          - angle_aggregation_type: {'single', 'azimuthal'}, default='single'
              Angle aggregation method to use during sweeping. Curvilinear problems do not
              support ``'polar'``.
          - inner_linear_method: str, default='petsc_richardson'
              Iterative method used for inner linear solves: ``'classic_richardson'``,
              ``'petsc_richardson'``, ``'petsc_gmres'``, ``'petsc_fgmres'``, or
              ``'petsc_bicgstab'``. ``'petsc_fgmres'`` is flexible GMRES with right
              preconditioning. It remains exact when the WGDSA or TGDSA preconditioner solves
              its diffusion system only approximately.
          - l_abs_tol: float, default=1.0e-6
              Inner linear solver absolute residual tolerance.
          - l_max_its: int, default=200
              Inner linear solver maximum iterations.
          - gmres_restart_interval: int, default=30
              GMRES restart interval, if GMRES is used.
          - allow_cycles: bool, default=True
              Whether cyclic dependencies are allowed in sweeps. Groupsets that share a
              quadrature object must use the same value.
          - apply_wgdsa: bool, default=False
              Enable within-group DSA for this groupset. After each groupset iteration, one
              diffusion solve corrects the scalar flux of every group of the groupset. The
              system is block diagonal in energy: the source of group g is the change of its
              within-group scattering source, and the groups are not coupled, unless
              ``wgdsa_energy_coupling`` is set.
          - wgdsa_energy_coupling: bool, default=False
              Couple the WGDSA corrections of the groupset in energy. The source of group g is
              the change of the scattering into g from every groupset group, and the groups are
              solved one at a time from the highest energy, each also receiving the in-groupset
              downscatter of the corrections of the groups above it. Upscatter of the
              corrections is not included, so groupsets dominated by upscatter gain less. Each
              group has its own diffusion solver, and ``wgdsa_direct_solve_threshold`` counts the
              unknowns of one group, so a run on one MPI process can factor every group directly.
              In 3D, that can cost more than ``wgdsa_solver_policy='iterative'``. Requires
              ``apply_wgdsa``. See :ref:`theory_wgdsa_energy_coupling`.
          - wgdsa_l_abs_tol: float, default=1.0e-4
              Residual tolerance of the WGDSA diffusion solve, relative to the norm of its
              right-hand side (the name is historical).
          - wgdsa_l_max_its: int, default=30
              WGDSA maximum iterations.
          - wgdsa_verbose: bool, default=False
              Verbose WGDSA output.
          - wgdsa_petsc_options: str, default=''
              PETSc options for the WGDSA solver of this groupset, without the options prefix,
              for example ``'-ksp_type gmres'``. With ``wgdsa_energy_coupling``, the groupset
              has one solver per group, and the options apply to each. The options reach only
              the solvers of this groupset. The options prefix of the solver is
              ``<problem name>_gs<groupset index>_wgdsa_``, or
              ``<problem name>_gs<groupset index>_wgdsa_g<group index>_`` with one solver per
              group. ``-ksp_rtol`` and ``-ksp_max_it`` replace ``wgdsa_l_abs_tol`` and
              ``wgdsa_l_max_its``.
          - wgdsa_solver_policy: {'auto', 'direct', 'iterative', 'petsc_options'}, default='auto'
              WGDSA diffusion solver policy. ``auto`` uses a direct PETSc LU solve on one MPI
              process at or below ``wgdsa_direct_solve_threshold`` global unknowns, and
              conjugate gradients preconditioned by BoomerAMG otherwise. ``petsc_options`` lets
              ``wgdsa_petsc_options`` control the PETSc KSP/PC setup.
          - wgdsa_direct_solve_threshold: int, default=20000
              Maximum global WGDSA diffusion unknown count for the automatic direct solve, the
              number of spatial nodes times the number of groups in the groupset, or of one
              group with ``wgdsa_energy_coupling``.
          - wgdsa_boundary_closure: {'closure_r', 'marshak', 'dirichlet'}, default='closure_r'
              Boundary condition of the WGDSA diffusion correction on vacuum, isotropic and
              arbitrary boundaries. ``closure_r`` blends the Marshak form written with the
              quadrature's partial current (face mass coefficient 2 beta_f, beta_f the
              quadrature's half-range moment, against the analytic 1/2) on thin boundary
              cells with the half-range transport form on thick ones, uses beta_f as the
              floor of the interior penalty, and is faster than ``marshak`` when boundary
              cells are many mean free paths thick; ``marshak`` imposes the natural Marshak
              condition, a face mass term with coefficient 1/2; ``dirichlet`` (OpenSn's
              original) imposes a zero correction weakly (interior-penalty term). Reflecting
              boundaries are zero-current, except that on a reflecting boundary that lags
              its incoming flux, WGDSA imposes the inward partial current of the change of
              the lagged flux.
          - apply_tgdsa: bool, default=False
              Enable two-grid DSA for this groupset. After each groupset iteration (after
              WGDSA), one energy-collapsed diffusion solve corrects the error mode that the
              scattering between the groups of the groupset couples. Requires at least two
              groups in the groupset.
          - tgdsa_l_abs_tol: float, default=1.0e-4
              Residual tolerance of the TGDSA diffusion solve, relative to the norm of its
              right-hand side (the name is historical).
          - tgdsa_l_max_its: int, default=30
              TGDSA maximum iterations.
          - tgdsa_verbose: bool, default=False
              Verbose TGDSA output.
          - tgdsa_petsc_options: str, default=''
              PETSc options for the TGDSA solver of this groupset, without the options prefix,
              for example ``'-ksp_type gmres'``. The options reach only this solver. Its
              options prefix is ``<problem name>_gs<groupset index>_tgdsa_``. ``-ksp_rtol``
              and ``-ksp_max_it`` replace ``tgdsa_l_abs_tol`` and ``tgdsa_l_max_its``.
          - tgdsa_solver_policy: {'auto', 'direct', 'iterative', 'petsc_options'}, default='auto'
              TGDSA diffusion solver policy. ``auto`` uses a direct PETSc LU solve on one MPI
              process at or below ``tgdsa_direct_solve_threshold`` global unknowns, and
              conjugate gradients preconditioned by BoomerAMG otherwise. ``petsc_options`` lets
              ``tgdsa_petsc_options`` control the PETSc KSP/PC setup.
          - tgdsa_direct_solve_threshold: int, default=20000
              Maximum global TGDSA diffusion unknown count for the automatic direct solve, the
              number of spatial nodes.
          - tgdsa_boundary_closure: {'closure_r', 'marshak', 'dirichlet'}, default='closure_r'
              Boundary condition of the TGDSA diffusion correction, with the same choices
              and boundaries as ``wgdsa_boundary_closure``.
          - wgdsa_h_perp_convention: {'face_side', 'cell'}, default='face_side'
              Penalty length of the WGDSA MIP operator. ``face_side`` uses the face-dependent
              orthogonal length (3V/A_f tet, V/A_f hex and quad, 2V/A_f triangle) capped by four
              times the smallest height of the face's PWLD side simplices, with an extra factor 2
              on polygons and polyhedra; the cap keeps the operator positive definite on strongly
              distorted cells and is inactive on regular ones. ``cell`` (OpenSn's original) uses
              the cell-wide lengths 3V/S (tet) and V/S (hex) with the extra factor 2, and on
              polygons the face-dependent lengths without the cap or the factor 2. On polyhedra
              its penalty is larger (six times on cubes), which slows DSA on cells a few mean free
              paths thick; on polygons it is half the ``face_side`` penalty and can make the
              operator indefinite on strongly distorted cells.
          - tgdsa_h_perp_convention: {'face_side', 'cell'}, default='face_side'
              Penalty length of the TGDSA MIP operator, as ``wgdsa_h_perp_convention``.
    xs_map : list of dict
        A list of mappings from block ids to cross-section definitions. Each dictionary supports:
          - block_ids: List[int] (required)
              Mesh block IDs to associate with the cross section.
          - xs: pyopensn.xs.MultiGroupXS (required)
              Cross-section object to assign to the specified blocks.
    boundary_conditions: List[Dict], default=[]
        A list containing tables for each boundary specification. Each dictionary supports:
          - name: str (required)
              Boundary name that identifies the specific boundary.
          - type: {'vacuum', 'isotropic', 'reflecting', 'arbitrary'} (required)
              Boundary type specification.
          - group_strength: List[float], optional
              Required when ``type='isotropic'``. Isotropic strength per group.
          - start_time: float, optional
              Active start time for isotropic boundaries only. Defaults to -infinity.
          - end_time: float, optional
              Active end time for isotropic boundaries only. Defaults to infinity.
          - function: AngularFluxFunction, optional
              Required when ``type='arbitrary'`` unless ``time_function`` is supplied. Callable
              that returns incoming angular flux from group and direction.
          - time_function: AngularFluxTimeFunction, optional
              Required when ``type='arbitrary'`` unless ``function`` is supplied. Callable that
              returns incoming angular flux from group, direction, and time.

        Isotropic boundaries may use ``start_time``/``end_time`` for simple on/off behavior.
        Arbitrary boundaries must specify exactly one of ``function`` or ``time_function``; use
        ``time_function`` for time-dependent arbitrary inflow and handle any active window inside
        that callback.
    point_sources: List[pyopensn.source.PointSource], default=[]
        A list of point sources.
    volumetric_sources: List[pyopensn.source.VolumetricSource], default=[]
        A list of volumetric sources.
    options : dict, optional
        A block of optional configuration parameters applied at problem creation, including:
          - max_mpi_message_size: int, default=4194304
              Maximum size in bytes of one sweep MPI message. Larger angular-flux transfers
              are split into messages of at most this size.
              The minimum is 1024 bytes, including the OpenSn message header where present.
              All ranks must use the same limit.
          - max_mpi_outstanding_sends: int, default=0
              Maximum number of sweep MPI sends that each rank may have posted and not yet
              completed. Further messages wait until earlier ones complete, and an angle set
              whose messages exceed the limit sends them in turn. With CSDA, a psi message and
              its psiE partner count as 2 sends and are posted together when no other send is
              outstanding, so a limit of 1 allows 2 posted sends. Set it below the network
              transmit queue size when MPI runs out of transmit resources, for example below
              ``FI_CXI_DEFAULT_TX_SIZE`` on Slingshot when MPICH warns about rendezvous message
              resource exhaustion. The solution does not depend on it. 0 means no limit. Must
              be at least 0. Requires ``use_gpus=False`` when positive. Ordinary and delayed
              host CBC sends share one limit per rank and groupset.
          - restart_writes_enabled: bool, default=False
              Enable restart dump writes for solvers that support restart output.
          - write_delayed_psi_to_restart: bool, default=True
              Include delayed sweep angular-flux buffers in steady-state restart dumps. These
              buffers are optional when a steady-state restart is used only as a transient
              initial condition because the transient initialization can reconstruct angular
              state from the flux moments. Time-dependent restart dumps always include them,
              regardless of this option, because continuing a transient requires them whenever
              the problem has delayed sweep angular state, including partitioned parallel,
              reflected-boundary, and cyclic-sweep cases.
          - write_angular_flux_to_restart: bool, default=True
              Include stored angular fluxes in steady-state restart dumps when
              ``save_angular_flux=True``. They are optional when a steady-state restart is used
              only as a transient initial condition. Time-dependent restart dumps always
              include them, regardless of this option, because continuing a transient requires
              them.
          - read_restart_path: str, default=''
              File stem for reading a full restart. Scalar flux and precursor data can be
              remapped when the MPI rank count or mesh partition changes. Full transient
              continuation still requires the original partitioned angular state layout.
          - read_initial_condition_path: str, default=''
              File stem for reading restart data as an initial condition. Cannot be combined
              with ``read_restart_path``. A steady-state restart may be used by
              ``TransientSolver`` through this option. The first ``TransientSolver.Initialize()``
              loads it once; later initializations continue from the problem's current state.
          - write_restart_path: str, default=''
              File stem for restart dump writes. OpenSn appends the MPI rank and
              ``.restart.h5`` to this stem.
          - write_restart_time_interval: int, default=0
          - use_precursors: bool, default=True if a material is fissionable
            Enable delayed neutrons. With ``False`` every solve uses prompt neutrons only, even if
            the cross sections have delayed-neutron data. When it is not given, it is ``True``
            exactly when the active cross-section map has a fissionable material, and later
            ``SetXSMap`` calls re-evaluate it. A given value remains active across later
            ``SetXSMap`` calls, even if the current map temporarily has no precursor-bearing
            material. When XS maps change, precursor concentrations are remapped by cell and
            precursor-family index; newly introduced families start at zero and removed families
            are discarded.
          - delayed_neutrons: bool, default=True if a material is fissionable
            Alias of ``use_precursors``. Give at most one of the two names.
          - use_source_moments: bool, default=False
            Use the problem's source moments in place of volumetric, point and prescribed
            incident sources. Reflecting boundaries remain active. Provide the moments
            (e.g. with ``ReadSourceMoments``) after creating the problem and before solving.
            A solve without them raises ``ValueError``. They are an external source, so the
            k-eigenvalue solvers reject a problem with this option.
          - save_angular_flux: bool, default=False
            Store angular flux state (`psi`) for transient mode, angular-flux
            field functions, and angular-flux I/O.
          - deterministic_sweeps: bool, default=False
            Make every sweep bitwise reproducible from run to run: the scalar flux moments and
            face outflows are summed from stored angular fluxes in a fixed angle order instead of
            in the order that MPI messages arrive. Stores the angular flux in host memory without
            enabling ``save_angular_flux``. Meant for debugging and reproducible comparisons.
            The option covers the sweeps only. With CMFD on several ranks, a SuperLU_DIST
            coarse solve can still change the last bits. An iterative coarse solver without a
            factorization does not. Set both its Krylov method and its preconditioner with the
            ``petsc_options`` of :class:`pyopensn.solver.CMFDAcceleration`, for example
            ``"-ksp_type fgmres -pc_type asm"``. Setting only the Krylov method keeps the
            SuperLU_DIST factorization as its preconditioner.
          - allow_quadrature_aliasing: bool, default=False
            Accept an angular quadrature that aliases a large part of the anisotropic scattering
            source. By default the problem raises ``ValueError`` when the aliased part can exceed
            0.1 per collision in a group: the solution can then be wrong and the iteration can
            diverge. The angular quadrature section of the user guide defines the aliasing.
          - csda_enabled: bool, default=False
            Enable CSDA charged-particle transport for CEPXS data loaded with
            ``csda_format=True``. CSDA is not supported for this curvilinear
            problem class.
          - dsa_void_sigma_tr: float, default=1e-12
            Transport cross section (1/cm) below which, in magnitude, a group of a material is
            void for the diffusion acceleration methods (WGDSA, TGDSA, SCDSA, and CMFD). In such
            groups they use the diffusion coefficient ``V/S`` instead of ``1/(3 sigma_tr)``: the
            largest, over the connected regions of the material's cells, of a region's volume
            over the area of its faces that border another material or a non-reflecting
            boundary. In r-z and 1D spherical geometry the volume and area are those of the
            revolved region. Regions without such faces, such as a void enclosed by reflecting
            boundaries, are skipped, and a material with no other region keeps
            ``1/(3 sigma_tr)``, which is limited to ``1/(3e-12)``. CMFD instead compares the
            transport cross section of a coarse cell, homogenized over its materials, with the
            threshold. Below it, CMFD uses the weighted average of the materials' coefficients
            described above.
            Otherwise it uses ``1/(3 sigma_tr)`` of the homogenized cross section. SMM rejects
            a problem with a void group, or a group with a zero transport cross section, in the
            accelerated groupset. Must be at least 0. With 0 no group is void. The void groups
            follow the current cross sections, but the regions are found when the problem is built
            and again whenever it is rebuilt: by ``SetXSMap``, by ``SetBoundaryOptions``, and by a
            change of mode through ``SetAdjoint``, ``SetForward``, ``SetTimeDependentMode``, or
            ``SetSteadyStateMode``. Boundary changes matter because faces on reflecting boundaries
            do not count toward the area. A material that becomes void through
            ``MultiGroupXS.Scale`` keeps its cross-section coefficient ``1/(3 sigma_tr)``, limited
            to ``1/(3e-12)``, until the next rebuild. The option changes only the convergence of the
            iterations, not the converged solution.
          - verbose_inner_iterations: bool, default=True
            Print inner iteration details, including WGS and AGS iterations.
          - verbose_outer_iterations: bool, default=True
            Print outer solver progress, including PI/NLKE iterations and transient steps.
          - power_default_kappa: float, default=3.20435e-11
          - field_function_prefix_option: {'prefix', 'solver_name'}, default='prefix'
          - field_function_prefix: str, default=''
          - sweep_setup_threads: int, default=0
              Maximum host threads per rank for sweep ordering and FLUDS setup, including
              rebuilds. Independent work limits the thread count.
              Zero uses the OpenSn thread count (OPENSN_NUM_THREADS, default one).
              Positive values are capped at that count.
    sweep_type : str, optional
        The sweep type to use: ``AAH`` (the default) or ``CBC`` in RZ and 1D spherical
        geometry on the CPU. Both break spatial sweep cycles with ``allow_cycles=True``.
        Both use the same angular redistribution and boundary treatment. Time-dependent mode is not
        supported for curvilinear problems.
    )"
  );
}

// Wrap uncollided solver
void
WrapUncollidedSolver(py::module& slv)
{
  // clang-format off
  auto uncollided_solver =
    py::class_<UncollidedSolver, std::shared_ptr<UncollidedSolver>, Solver>(
      slv,
      "UncollidedSolver",
      R"(
    Generate and write uncollided flux moments for first-collision transport.

    Wrapper of :cpp:class:`opensn::UncollidedSolver`.
    )"
  );
  uncollided_solver.def(
    py::init(
      [](py::kwargs& params)
      {
        return UncollidedSolver::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    Construct an uncollided transport solver.

    Parameters
    ----------
    problem : pyopensn.solver.UncollidedProblem
        Existing uncollided problem instance.
    file_name : str
        Output HDF5 file containing uncollided flux moments, mesh and total
        cross-section metadata, and production/removal/outflow balance terms.
    progress_interval : int, default=5
        Percentage interval for progress reports, from 0 to 100. Zero
        disables reports. Point-source progress counts physical source
        points. Projection progress counts cells on rank zero for volumetric
        sources and local cell visits for reflected images. Elapsed and
        estimated remaining times refer to the reported phase on rank zero.
    diagnostics_file : str, default=''
        Name of a second HDF5 file with per-cell results of the conservation
        correction, written when not empty. For each physical source ``s``, in
        the order of ``point_sources``, it holds the global ids of the
        ray-traced cells (``cell ids s``), their scale factors (``alpha s``)
        and the relative residuals of their balance after the correction
        (``balance residual s``), both indexed ``[cell * num_groups + group]``
        in the order of the cell ids, and the relative balance residuals of the
        swept cells (``bulk cell ids s``, ``bulk balance residual s``). The
        attributes ``num groups`` and ``num sources`` give the sizes, and
        ``conservation correction`` is 1 or 0. With
        ``conservation_correction=False`` on the problem there are no scale
        factors, and the file holds none of these datasets. With
        ``hull_tracer_statistics`` and ``ray_tracer='material_hull'`` on the
        problem, and only then, the attributes
        ``hull tracer paths``, ``hull tracer segments``,
        ``hull tracer box tests``, ``hull tracer triangle tests``,
        ``hull tracer crossings``, ``hull tracer candidate sets``,
        ``hull tracer candidate box tests``,
        ``hull tracer candidate triangles``, ``hull tracer search time`` and
        ``hull tracer collection time`` (seconds) hold the work of the
        material-hull ray tracer, summed over the ranks and threads. The
        datasets ``hull tracer cell paths``, ``hull tracer cell segments`` and
        so on, one for each of these attributes, hold the same numbers for
        each cell, summed over the sources and their images, in the order of
        the global cell ids in ``hull tracer cell ids``, which is increasing
        and does not depend on the partitioning. The table of directions of
        ``'source_directions'`` is counted in the attributes only.

    Notes
    -----
    :meth:`Initialize` requires exactly one MPI rank, unless the problem ray
    traces every cell with the material-hull ray tracer
    (``method='ray_trace'``, ``ray_tracer='material_hull'``), which runs on
    any number of ranks. :meth:`Initialize` and :meth:`Execute` are then
    collective: call both on every rank, in the same order and with the same
    arguments, not only on rank 0. When HDF5 is built with MPI-IO, every
    rank writes its own cells into the flux file; otherwise rank 0 writes it,
    with the data of the other ranks gathered there. Rank 0 writes the
    diagnostics file. The file stores the cells rank after rank, each with
    its global id, so the order of its datasets depends on the partitioning
    but the values of each cell do not, and the file may be reused by a serial
    or parallel collided calculation on the same mesh. :meth:`Execute` uses the problem's point
    sources as they are when it runs, including sources replaced after
    :meth:`Initialize`.

    With the conservation correction, :meth:`Execute` reports, for each
    point source, the smallest and largest scale factor of the correction,
    the number of cell-group pairs by the size of the correction, and the
    largest balance residual left in a cell; with
    ``conservation_correction=False`` it reports that the correction is off
    instead. A scale factor far from one marks a cell whose flux the spatial
    quadratures do not resolve, such as a cell cut by the shadow of a material
    edge. It ends with the wall time of each phase.

    Internal threading in the current uncollided implementation is capped by
    the ``OPENSN_NUM_THREADS`` environment variable and defaults to ``1`` when
    the variable is unset or invalid.
    )"
  );
  // clang-format on
}

// Wrap steady-state solver
void
WrapSteadyState(py::module& slv)
{

  // clang-format off
  // steady state solver
  auto steady_state_solver = py::class_<SteadyStateSourceSolver, std::shared_ptr<SteadyStateSourceSolver>,
                                        Solver>(
    slv,
    "SteadyStateSourceSolver",
    R"(
    Steady state solver.

    Wrapper of :cpp:class:`opensn::SteadyStateSourceSolver`.
    )"
  );
  steady_state_solver.def(
    py::init(
      [](py::kwargs& params)
      {
        return SteadyStateSourceSolver::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    Construct a steady state solver.

    Parameters
    ----------
    problem : pyopensn.solver.DiscreteOrdinatesProblem
        Existing discrete ordinates problem instance.
    compute_balance : bool, optional, default=False
        If true, print the balance table after :meth:`Execute` completes.
    max_ags_iterations : int, optional, default=100
        Maximum number of across-groupset (AGS) iterations per transport solve. Used only when the
        problem has more than one groupset or CSDA positron annihilation photons. Must be at
        least 1.
    ags_tolerance : float, optional, default=1.0e-6
        AGS convergence tolerance. It bounds the residual of the coupled system, in the
        measure of the groupset solves, with the ``'residual'`` check, the relative change with
        the ``'pointwise'`` check, and the change in the units of the flux with the ``'l2'``
        check. Must be at least ``1.0e-18``.
    ags_convergence_check : {'residual', 'pointwise', 'l2'}, optional, default='residual'
        AGS convergence check. ``'residual'`` measures the largest residual of the iterate that
        a groupset solve starts from, in the measure of its own convergence test, the same
        measure that the groupset ``l_abs_tol`` bounds for the PETSc inner methods.
        ``'pointwise'`` measures the largest change between passes of any flux moment relative
        to the local flux, and ``'l2'`` the absolute L2 norm of the change of all flux moments.
    ags_groupset_order : {'ascending', 'descending', 'auto'}, optional, default='ascending'
        Order in which the AGS iteration solves the groupsets. ``'ascending'`` solves groupset
        0 first, from high to low energy, ``'descending'`` the last groupset first, and
        ``'auto'`` ascends in forward mode and descends in adjoint mode. Use ``'auto'`` for
        adjoint problems with several groupsets.

    Notes
    -----
    If the problem was constructed with ``options={'read_restart_path': ...}``,
    restart data is read during :meth:`Initialize`. If it was constructed with
    ``options={'restart_writes_enabled': True, ...}``, a restart dump is written
    after :meth:`Execute` completes.

    Current steady-state restarts can be read with a different MPI rank count or
    mesh partition if every rank can read all the files. The mesh, discretization,
    groups, moments, and adjoint mode must be compatible. Legacy rank-local restart
    files require the original rank count and partition.
    )"
  );
  steady_state_solver.def(
    "GetNumSweeps",
    &SteadyStateSourceSolver::GetNumSweeps,
    R"(
    Return the cumulative number of transport sweeps performed by all groupsets.

    Returns
    -------
    int
        Total number of transport sweeps.
    )"
  );
  steady_state_solver.def(
    "IsConverged",
    &SteadyStateSourceSolver::IsConverged,
    R"(
    Return True if the transport solve of the last :meth:`Execute` converged.

    With more than one groupset, or with one groupset and CSDA positron annihilation, this is
    the across-groupset iteration, otherwise the within-group solve of the single groupset. The
    first pass of a problem with annihilation never converges its lagged annihilation source, so
    with ``max_ags_iterations = 1`` this returns False. Returns False if the iteration limit was
    reached or the solve failed, if the solve applied no convergence test (a single sweep,
    ``petsc_richardson`` with ``l_max_its = 1``), if the solve raised an exception, and before
    the first :meth:`Execute` after :meth:`Initialize`.
    )"
  );
  steady_state_solver.def(
    "ComputeBalanceTable",
    [](const SteadyStateSourceSolver& self)
    {
      return BalanceTableToDict(self.ComputeBalanceTable());
    },
    R"(
    Compute and return the global balance table using the solver's normalization.
    This is a collective operation and must be called on all ranks.

    Returns
    -------
    dict
        Dictionary with the following entries:

        - ``absorption_rate``:
          Global integral of ``sigma_a * phi`` summed over groups. In adjoint mode,
          ``phi`` is the adjoint flux and the coefficient of group ``g`` is
          ``sigma_t[g]`` minus the forward P0 scattering into ``g`` from all groups.
        - ``inactive_transfer_rate``:
          Present when a material has more groups than the problem transports.
          Signed rate of P0 scattering from simulated groups to omitted groups,
          using the transfer matrix of the solve.
        - ``production_rate``:
          Global volumetric production/source rate used by the solver,
          approximately ``integral Q dV`` summed over groups and the full domain.
        - ``inflow_rate``:
          Global incoming boundary contribution integrated over incoming
          angular flux on boundaries. On reflecting boundaries the outgoing partial
          current is counted as the incoming one, so reflecting faces add equal
          amounts to ``inflow_rate`` and ``outflow_rate`` and cancel in ``balance``.
          The incoming angular flux and the boundary types are those the last solve
          recorded, when it stored the angular flux and nothing has replaced it
          since. :py:meth:`DiscreteOrdinatesProblem.ZeroPsi`,
          :py:meth:`LBSProblem.ReadAngularFluxes`, and restart data replace the
          stored angular flux and discard the record. Without a record
          the boundaries are read as they are now, and with ``use_source_moments`` a
          boundary that is not reflecting adds nothing, as in the sweeps.
        - ``outflow_rate``:
          Global outgoing boundary contribution accumulated from face outflow
          tallies, including reflecting boundaries (see ``inflow_rate``).
        - ``uncollided_outflow_rate``:
          Present only for a problem with an uncollided flux. The outflow of the
          uncollided flux, which ``outflow_rate`` includes and
          :py:meth:`ComputeLeakage` does not.
        - ``balance``:
          Rate balance,
          ``production_rate + inflow_rate - absorption_rate - outflow_rate``
          less ``inactive_transfer_rate`` when present.
          Omitted when CSDA is enabled, because it does not include CSDA
          particle deposition; use ``csda_particle_balance`` instead.
        - ``csda_particle_deposition_rate``:
          Present only when CSDA is enabled. Rate at which particles slow down
          out of the lowest-energy group of each charged-particle block. Electron
          and positron contributions are both counted as positive.
        - ``csda_particle_balance``:
          Present only when CSDA is enabled. Signed relative particle residual:
          ``production_rate + inflow_rate - absorption_rate - outflow_rate -
          csda_particle_deposition_rate``, divided by
          ``production_rate + inflow_rate``. Zero gain gives zero for a zero
          residual and signed infinity otherwise.
        - ``csda_energy_production_rate``, ``csda_energy_inflow_rate``, and
          ``csda_energy_outflow_rate``:
          Present only when CSDA is enabled. Production, boundary inflow, and
          boundary outflow rates, each weighted by group-midpoint energy. For a
          converged solve, ``csda_energy_production_rate +
          csda_energy_inflow_rate - csda_energy_outflow_rate`` equals the
          integral of the ``csda_energy_deposition`` field function.
        - ``csda_energy_balance``:
          Present only when CSDA is enabled. Signed relative energy residual:
          energy production plus boundary inflow, minus boundary outflow,
          collision energy loss, and CSDA continuous energy loss, all weighted by
          group-midpoint energy, divided by
          ``csda_energy_production_rate + csda_energy_inflow_rate``. Zero gain
          gives zero for a zero residual and signed infinity otherwise.

    Notes
    -----
    This solver applies no extra normalization to the balance table.
    CSDA balance entries are convergence-sensitive and should be interpreted only
    after the linear solve has converged to the requested tolerance.
    )"
  );
  // clang-format on
}

// Wrap transient solver
void
WrapTransient(py::module& slv)
{
  // clang-format off
  auto transient_solver =
    py::class_<TransientSolver, std::shared_ptr<TransientSolver>, Solver>(
      slv,
      "TransientSolver",
      R"(
      Transient solver.

      Wrapper of :cpp:class:`opensn::TransientSolver`.
      )"
    );
  transient_solver.def(
    py::init(
      [](py::kwargs& params)
      {
        return TransientSolver::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    Construct a transient solver.

    Parameters
    ----------
    pyopensn.solver.DiscreteOrdinatesProblem : DiscreteOrdinatesProblem
        Existing discrete ordinates problem instance.
    dt : float, optional, default=2.0e-3
        Finite time step size used during the simulation.
    stop_time : float, optional, default=0.1
        Finite absolute end time of the transient, not a duration. A solver that starts after
        another one on the same problem continues from that problem's time.
    theta : float, optional, default=0.5
        Theta of the theta scheme: 1 for backward Euler, 0.5 for Crank-Nicolson. Only for
        ``time_scheme="theta"``.
    time_scheme : str, optional, default="theta"
        Time discretization. Allowed values: theta, bdf2. "theta" is the theta scheme.
        "bdf2" is the second-order backward differentiation formula with variable steps. It
        is L-stable, so it damps the fast modes that Crank-Nicolson leaves oscillating at
        large time steps. Its first step after :meth:`Initialize` is a backward-Euler step,
        except after reading BDF2 restart data, which holds the previous time level.
        Each later step must grow by less than a factor of :math:`1 + \sqrt{2}`, the limit of
        stability. In :meth:`Advance`, a step that grows by this factor or more raises an
        error. :meth:`Execute` limits each step to twice the previous one, so after a shorter
        step the steps double until they reach ``dt``. A step that raises an error during or
        after its transport solve drops the history, so the next step is a backward-Euler
        step. If the error marked the angular flux as mixed, the problem first needs the
        recovery that :meth:`Advance` describes. A step rejected before its solve, such as a
        step that grows too much, keeps the history. BDF2 stores one more
        level of the angular flux, scalar flux, and precursors than the theta scheme.
    initial_state : str, optional, default="existing"
        Initial state for the transient solve. Allowed values: existing, zero.
        "existing" continues from the problem's current solution and time. "zero"
        resets the scalar flux, precursors, and stored angular fluxes to zero and starts
        at time 0. Restart data and a pending initial condition
        (``read_initial_condition_path``) take precedence.
    verbose : bool, optional, default=True
        Enable verbose logging.
    compute_balance : bool, optional, default=False
        If true, print the timestep balance table (the one :meth:`ComputeBalanceTable`
        returns) after every timestep, whether taken by :meth:`Execute` or :meth:`Advance`.
    max_ags_iterations : int, optional, default=100
        Maximum number of across-groupset (AGS) iterations per time step. Used only when the
        problem has more than one groupset. Must be at least 1.
    ags_tolerance : float, optional, default=1.0e-6
        AGS convergence tolerance. It bounds the residual of the coupled system, in the
        measure of the groupset solves, with the ``'residual'`` check, the relative change with
        the ``'pointwise'`` check, and the change in the units of the flux with the ``'l2'``
        check. Must be at least ``1.0e-18``.
    ags_convergence_check : {'residual', 'pointwise', 'l2'}, optional, default='residual'
        AGS convergence check. ``'residual'`` measures the largest residual of the iterate that
        a groupset solve starts from, in the measure of its own convergence test, the same
        measure that the groupset ``l_abs_tol`` bounds for the PETSc inner methods.
        ``'pointwise'`` measures the largest change between passes of any flux moment relative
        to the local flux, and ``'l2'`` the absolute L2 norm of the change of all flux moments.
    ags_groupset_order : {'ascending', 'descending', 'auto'}, optional, default='ascending'
        Order in which the AGS iteration solves the groupsets. ``'ascending'`` solves groupset
        0 first, from high to low energy, ``'descending'`` the last groupset first, and
        ``'auto'`` ascends in forward mode and descends in adjoint mode. Time-dependent
        problems cannot be adjoint, so ``'auto'`` ascends here.

    Notes
    -----
    The associated problem must have ``save_angular_flux=True`` enabled. This
    is required for transient problems.

    A BDF2 solver keeps the state of the previous step. Between :meth:`Initialize` and its
    steps, only this solver may change the problem's state. After another solver or the user
    changes it, the transient must start again from the changed state with a backward-Euler
    step. :meth:`Initialize` does this only with ``initial_state="existing"`` and without
    ``read_restart_path``. With ``initial_state="zero"``, construct a new solver with
    ``initial_state="existing"`` instead. With ``read_restart_path``, every :meth:`Initialize`
    reads the restart data again, so do not change the state of such a problem between BDF2
    steps.

    If the problem was constructed with ``options={'read_restart_path': ...}``,
    restart data is read during :meth:`Initialize`. If it was constructed with
    ``options={'read_initial_condition_path': ...}``, restart data is read as a
    transient initial condition during :meth:`Initialize`, then the problem is
    switched to time-dependent mode; a steady-state restart may be used in this
    mode. In this initial-condition path, stored angular fluxes and delayed
    sweep angular-flux buffers are optional in the steady-state restart; the
    transient solver reconstructs angular state from the loaded flux moments.
    If it was constructed with
    ``options={'restart_writes_enabled': True, ...}``, timed restart dumps may
    be written during :meth:`Execute` and a final restart dump is written when
    execution completes.

    A full transient continuation restart read with ``read_restart_path`` is
    different from a steady-state initial-condition restart read with
    ``read_initial_condition_path``. Full transient continuation restarts require
    angular flux state in the restart file; if the problem has delayed sweep
    angular state, including partitioned parallel, reflected-boundary, or
    cyclic-sweep cases, continuation also requires delayed sweep angular-flux
    buffers in the restart. Full transient restarts and legacy rank-local restarts
    require the original MPI rank count and partition. When a current steady-state
    restart supplies the initial condition, the rank count or partition may change
    if every rank can read all the files and the problem definition is compatible.
    With a changed rank count or partition, the reader does not load the saved angular
    flux or the delayed angular flux, and the transient reconstructs its angular state
    from the loaded flux moments. Keep the original rank count and partition to reuse
    the saved angular state when ``save_angular_flux`` is enabled.

    Restart data written by a BDF2 solver includes the state of the previous step, so the
    resumed transient continues with BDF2 steps. If a final post-advance callback changed the
    size of the precursor array, the restart omits that state and the resumed transient starts
    with a backward-Euler step.
    A solver whose ``time_scheme`` differs from the one that wrote the restart data rejects it.
    )"
  );
  transient_solver.def(
    "SetTimeStep",
    &TransientSolver::SetTimeStep,
    R"(
    Set the timestep size used by :meth:`Advance`.

    Parameters
    ----------
    dt : float
        Finite positive timestep size.
    )");
  transient_solver.def(
    "SetTheta",
    &TransientSolver::SetTheta,
    R"(
    Set the theta parameter used by :meth:`Advance`.

    Parameters
    ----------
    theta : float
        Finite theta value greater than zero and at most one.

    Raises
    ------
    ValueError
        If the solver uses ``time_scheme="bdf2"``.
    )");
  transient_solver.def(
    "Advance",
    &TransientSolver::Advance,
    R"(
    Advance the solver by a single timestep.

    Notes
    -----
    You must call :meth:`Initialize` before calling :meth:`Advance` or
    :meth:`Execute`.

    An error raised before the step completes restores the time, the scalar flux, and
    the precursors. If the error comes from one of the sweeps that end the step, which
    overwrite the stored angular flux one groupset at a time, or from the work after
    them, the angular flux cannot be restored and the problem marks it as mixed. Every
    transient solver on the problem then raises ``RuntimeError`` from :meth:`Advance`
    and :meth:`Execute`, and the problem writes no restart data, until the angular
    flux is replaced: by :meth:`Initialize` with ``initial_state="zero"`` or restart
    data, or by a completed solve. The ranks agree, so a step that failed on some ranks
    only makes every rank raise.

    With ``compute_balance=True``, the balance table is computed after the step
    completes, when the time and the step count have advanced. An error from it does
    not undo the step, and calling :meth:`Advance` again takes the next step.

    This is a collective operation and must be called on all ranks.
    )");
  transient_solver.def(
    "SetPreAdvanceCallback",
    static_cast<void (TransientSolver::*)(std::function<void()>)>(
      &TransientSolver::SetPreAdvanceCallback),
    R"(
    Register a callback that runs before each advance within :meth:`Execute`.

    :param callback: Function invoked before the solver advances a timestep. Pass None
        to clear. If the callback modifies the timestep, the new value is used for the
        upcoming step.
    :type callback: Optional[Callable[[], None]]
    )");
  transient_solver.def(
    "SetPreAdvanceCallback",
    py::overload_cast<std::nullptr_t>(&TransientSolver::SetPreAdvanceCallback),
    "Clear the PreAdvance callback by passing None.");
  transient_solver.def(
    "SetPostAdvanceCallback",
    static_cast<void (TransientSolver::*)(std::function<void()>)>(
      &TransientSolver::SetPostAdvanceCallback),
    R"(
    Register a callback that runs after each advance within :meth:`Execute`.

    :param callback: Function invoked after the solver advances a timestep. Pass None
        to clear.
    :type callback: Optional[Callable[[], None]]
    )");
  transient_solver.def(
    "SetPostAdvanceCallback",
    py::overload_cast<std::nullptr_t>(&TransientSolver::SetPostAdvanceCallback),
    "Clear the PostAdvance callback by passing None.");
  transient_solver.def(
    "IsConverged",
    &TransientSolver::IsConverged,
    R"(
    Return True if the transport solve of every time step since :meth:`Initialize` converged.

    A time step whose solve reaches its iteration limit, fails, or applies no convergence test
    (a single sweep, ``petsc_richardson`` with ``l_max_its = 1``) makes this False until the
    next :meth:`Initialize`, so checking it after each :meth:`Advance` identifies the first
    such step. It also becomes False if a step is refused because an earlier step, of this or
    another solver, failed while it overwrote the stored angular flux. Returns False before the
    first time step.
    )"
  );
  transient_solver.def(
    "ComputeBalanceTable",
    [](const TransientSolver& self)
    {
      return BalanceTableToDict(self.ComputeBalanceTable());
    },
    R"(
    Compute and return the global balance table using the solver's normalization.
    This is a collective operation and must be called on all ranks.

    Returns
    -------
    dict
        Dictionary with the following entries:

        - ``absorption_rate``:
          Global absorption rate, approximately ``integral sigma_a * phi dV`` summed over
          groups and the full domain.
        - ``inactive_transfer_rate``:
          Present when a material has more groups than the problem transports.
          Signed rate of P0 scattering from simulated groups to omitted groups,
          using the transfer matrix of the solve.
        - ``production_rate``:
          Global volumetric production/source rate used by the solver,
          approximately ``integral Q dV`` summed over groups and the full domain.
        - ``inflow_rate``:
          Global incoming boundary contribution integrated over incoming
          angular flux on boundaries. On reflecting boundaries the outgoing partial
          current is counted as the incoming one, so reflecting faces add equal
          amounts to ``inflow_rate`` and ``outflow_rate`` and cancel in ``balance``.
          The incoming angular flux and the boundary types are those the last solve
          recorded, when it stored the angular flux and nothing has replaced it
          since. :py:meth:`DiscreteOrdinatesProblem.ZeroPsi`,
          :py:meth:`LBSProblem.ReadAngularFluxes`, and restart data replace the
          stored angular flux and discard the record. Without a record
          the boundaries are read as they are now, and with ``use_source_moments`` a
          boundary that is not reflecting adds nothing, as in the sweeps.
        - ``outflow_rate``:
          Global outgoing boundary contribution accumulated from face outflow
          tallies, including reflecting boundaries (see ``inflow_rate``).
        - ``uncollided_outflow_rate``:
          Present only for a problem with an uncollided flux. The outflow of the
          uncollided flux, which ``outflow_rate`` includes and
          :py:meth:`ComputeLeakage` does not.
        - ``balance``:
          Rate balance,
          ``production_rate + inflow_rate - absorption_rate - outflow_rate``
          less ``inactive_transfer_rate`` when present.
        - ``initial_inventory``:
          Total particle inventory at the start of the timestep, computed as
          ``integral (1 / v_g) * phi_old dV`` summed over groups and the full domain.
        - ``final_inventory``:
          Total particle inventory at the end of the timestep, computed as
          ``integral (1 / v_g) * phi_new dV`` summed over groups and the full domain.
        - ``predicted_inventory_change``:
          Inventory change predicted by the current timestep balance, computed as
          ``dt * balance``. For ``time_scheme="bdf2"`` it is
          :math:`\theta_n \Delta t\,` ``balance`` :math:`+ w (N^n - N^{n-1})`, with
          :math:`\theta_n` and :math:`w` the BDF2 coefficients of the step and :math:`N^n`
          and :math:`N^{n-1}` the inventories at the start of this step and of the previous one.
        - ``actual_inventory_change``:
          Measured change in total particle inventory over the timestep, computed as
          ``final_inventory - initial_inventory``.
        - ``inventory_residual``:
          Mismatch between the measured and predicted timestep inventory
          changes, computed as
          ``actual_inventory_change - predicted_inventory_change``.

    Notes
    -----
    This solver applies no extra normalization to the balance table.

    For a completed timestep with ``time_scheme="theta"``, the rates use the
    theta-stage flux and the sources and boundaries at the start time plus
    theta times the timestep. The predicted inventory change is the timestep
    multiplied by this stage rate balance.

    With ``time_scheme="bdf2"``, the rates use the flux, sources, and
    boundaries at the end of the step. The predicted inventory change is
    :math:`\theta_n \Delta t` times this rate balance plus the history term
    :math:`w (N^n - N^{n-1})`, as described for ``predicted_inventory_change``.

    In both schemes, the actual change uses the start and end states.
    )"
  );
  slv.attr("BackwardEuler") = 1.0;
  slv.attr("CrankNicolson") = 0.5;
  // clang-format on
}

// Wrap non-linear k-eigen solver
void
WrapNLKEigen(py::module& slv)
{
  // clang-format off
  // non-linear k-eigen solver
  auto non_linear_k_eigen_solver = py::class_<NonLinearKEigenSolver, std::shared_ptr<NonLinearKEigenSolver>,
                                              Solver>(
    slv,
    "NonLinearKEigenSolver",
    R"(
    Non-linear k-eigenvalue solver.

    Wrapper of :cpp:class:`opensn::NonLinearKEigenSolver`.

    With ``read_restart_path`` set, ``Initialize`` reads the restart, and the next ``Execute``
    starts from its flux and eigenvalue. The eigenvalue must be finite and positive. A reset of
    the problem's flux before that ``Execute``, such as ``SetAdjoint``, discards the restart.
    With ``restart_writes_enabled=True``, ``Execute``
    writes a restart when the nonlinear solve ends. These restarts are compatible with
    ``PowerIterationKEigenSolver``.

    Supports one or more groupsets when the groupsets run without WGDSA/TGDSA.
    If WGDSA or TGDSA is enabled on any groupset, the nonlinear k-eigen solve
    must use a single groupset; otherwise ``Initialize()`` raises a ``ValueError``.

    The eigenvector is returned with an arbitrary scale that depends on the solver, the
    acceleration method, and the starting flux. Normalize absolute quantities (power, reaction
    rates, leakage, balance rates) explicitly, e.g. with ``power_normalization_target``.
    )"
  );
  non_linear_k_eigen_solver.def(
    py::init(
      [](py::kwargs& params)
      {
        return NonLinearKEigenSolver::Create(kwargs_to_param_block(params));
      }
        ),
    R"(
    Construct a non-linear k-eigenvalue solver.

    Parameters
    ----------
    problem: pyopensn.solver.DiscreteOrdinatesProblem
        Existing discrete ordinates problem instance.
        Multiple groupsets are supported when groupset WGDSA/TGDSA is disabled.
        If WGDSA or TGDSA is enabled on any groupset, the nonlinear k-eigen
        solve must use a single groupset.
    nl_abs_tol: float, default=1.0e-8
        Non-linear absolute tolerance.
    nl_rel_tol: float, default=1.0e-8
        Non-linear relative tolerance.
    nl_sol_tol: float, default=1.0e-50
        Non-linear solution tolerance.
    nl_max_its: int, default=50
        Non-linear algorithm maximum iterations.
    l_abs_tol: float, default=1.0e-8
        Linear absolute tolerance. The value used is ``min(l_abs_tol, nl_abs_tol)``, so
        that the linear solves can reduce the nonlinear residual below ``nl_abs_tol``.
    l_rel_tol: float, default=1.0e-8
        Linear relative tolerance.
    l_div_tol: float, default=1.0e6
        Linear divergence tolerance.
    l_max_its: int, default=50
        Linear algorithm maximum iterations.
    l_gmres_restart_intvl: int, default=30
        GMRES restart interval.
    l_gmres_breakdown_tol: float, default=0.1
        GMRES breakdown tolerance.
    reset_phi0: bool, default=True
        If true, reinitializes scalar fluxes to 1.0.
    num_initial_power_iterations: int, default=0
        Number of initial power iterations before the non-linear solve.
    compute_balance: bool, default=False
        If true, print the balance table, with production scaled by ``1/k_eff``, after
        :meth:`Execute` completes.
    max_ags_iterations: int, default=100
        Maximum number of across-groupset (AGS) iterations per initial power iteration. Used
        only when the problem has more than one groupset. Must be at least 1.
    ags_tolerance: float, default=1.0e-6
        AGS convergence tolerance. It bounds the residual of the coupled system, in the
        measure of the groupset solves, with the ``'residual'`` check, the relative change with
        the ``'pointwise'`` check, and the change in the units of the flux with the ``'l2'``
        check. Must be at least ``1.0e-18``.
    ags_convergence_check: {'residual', 'pointwise', 'l2'}, default='residual'
        AGS convergence check. ``'residual'`` measures the largest residual of the iterate that
        a groupset solve starts from, in the measure of its own convergence test, the same
        measure that the groupset ``l_abs_tol`` bounds for the PETSc inner methods.
        ``'pointwise'`` measures the largest change between passes of any flux moment relative
        to the local flux, and ``'l2'`` the absolute L2 norm of the change of all flux moments.
    ags_groupset_order: {'ascending', 'descending', 'auto'}, default='ascending'
        Order in which the AGS iteration solves the groupsets. ``'ascending'`` solves groupset
        0 first, from high to low energy, ``'descending'`` the last groupset first, and
        ``'auto'`` ascends in forward mode and descends in adjoint mode. Use ``'auto'`` for
        adjoint problems with several groupsets.

    Notes
    -----
    PETSc convergence failures and iteration limits are reported through the
    solver status and log output, consistent with the other transport solvers.
    Invalid residual states are reported to PETSc as function-domain
    errors so SNES can backtrack or terminate with the appropriate reason.
    )"
  );
  non_linear_k_eigen_solver.def(
    "GetEigenvalue",
    &NonLinearKEigenSolver::GetEigenvalue,
    R"(
    Return the current k-eigenvalue.
    )"
  );
  non_linear_k_eigen_solver.def(
    "GetNumSweeps",
    &NonLinearKEigenSolver::GetNumSweeps,
    R"(
    Return the cumulative number of transport sweeps performed by all groupsets, including
    those of the initial power iterations.

    Returns
    -------
    int
        Total number of transport sweeps.
    )"
  );
  non_linear_k_eigen_solver.def(
    "IsConverged",
    &NonLinearKEigenSolver::IsConverged,
    R"(
    Return True if the nonlinear solve of the last :meth:`Execute` converged.

    Returns False if the nonlinear solver stopped on its iteration limit or another
    divergence reason, if the solve raised an exception, and before the first :meth:`Execute`
    after :meth:`Initialize`. Also returns False, with a warning, if more than 0.1% of the fission
    production has the opposite sign of the rest: Newton's method can converge to a higher mode, and
    the fundamental mode has one sign everywhere. The check is a diagnostic. It detects higher modes
    whose importance varies by less than a factor of 999 over the fissile cells, and it also fires
    for a fundamental mode whose discontinuous discretization is negative in optically thick cells.
    The user guide explains how to decide.
    )"
  );
  non_linear_k_eigen_solver.def(
    "ComputeBalanceTable",
    [](const NonLinearKEigenSolver& self)
    {
      return BalanceTableToDict(self.ComputeBalanceTable());
    },
    R"(
    Compute and return the global balance table using the solver's normalization.
    This is a collective operation and must be called on all ranks.

    Returns
    -------
    dict
        Dictionary with the following entries:

        - ``absorption_rate``:
          Global integral of ``sigma_a * phi`` summed over groups. In adjoint mode,
          ``phi`` is the adjoint flux and the coefficient of group ``g`` is
          ``sigma_t[g]`` minus the forward P0 scattering into ``g`` from all groups.
        - ``inactive_transfer_rate``:
          Present when a material has more groups than the problem transports.
          Signed rate of P0 scattering from simulated groups to omitted groups,
          using the transfer matrix of the solve.
        - ``production_rate``:
          Global volumetric production/source rate used by the solver,
          approximately ``integral Q dV`` summed over groups and the full domain.
        - ``inflow_rate``:
          Global incoming boundary contribution integrated over incoming
          angular flux on boundaries. On reflecting boundaries the outgoing partial
          current is counted as the incoming one, so reflecting faces add equal
          amounts to ``inflow_rate`` and ``outflow_rate`` and cancel in ``balance``.
          The incoming angular flux and the boundary types are those the last solve
          recorded, when it stored the angular flux and nothing has replaced it
          since. :py:meth:`DiscreteOrdinatesProblem.ZeroPsi`,
          :py:meth:`LBSProblem.ReadAngularFluxes`, and restart data replace the
          stored angular flux and discard the record. Without a record
          the boundaries are read as they are now, and with ``use_source_moments`` a
          boundary that is not reflecting adds nothing, as in the sweeps.
        - ``outflow_rate``:
          Global outgoing boundary contribution accumulated from face outflow
          tallies, including reflecting boundaries (see ``inflow_rate``).
        - ``uncollided_outflow_rate``:
          Present only for a problem with an uncollided flux. The outflow of the
          uncollided flux, which ``outflow_rate`` includes and
          :py:meth:`ComputeLeakage` does not.
        - ``balance``:
          Rate balance,
          ``production_rate + inflow_rate - absorption_rate - outflow_rate``
          less ``inactive_transfer_rate`` when present.

    Notes
    -----
    For k-eigenvalue balance reporting, this solver scales the production term by
    ``1 / k_eff`` before forming both ``production_rate`` and ``balance``.
    )"
  );
  // clang-format on
}

// Wrap power iteration solvers
void
WrapPIteration(py::module& slv)
{
  // clang-format off
  // power iteration k-eigen solver
  auto pi_k_eigen_solver = py::class_<PowerIterationKEigenSolver, std::shared_ptr<PowerIterationKEigenSolver>,
                                      Solver>(
    slv,
    "PowerIterationKEigenSolver",
    R"(
    Power iteration k-eigenvalue solver.

    Wrapper of :cpp:class:`opensn::PowerIterationKEigenSolver`.

    The eigenvector is returned with an arbitrary scale that depends on the solver, the
    acceleration method, and the starting flux. Normalize absolute quantities (power, reaction
    rates, leakage, balance rates) explicitly, e.g. with ``power_normalization_target``.

    A power iteration stops without converging if a sweep produces non-finite flux moments or
    the updated k is not positive and finite. It logs an error, keeps the
    flux, the lagged angular fluxes and k of the previous power iteration, and returns normally,
    so :meth:`IsConverged` reports the failure. The failed update overwrote an angular flux saved
    with ``save_angular_flux``, so it is set to zero, which means that none is stored. It has no
    record of a completed solve, so :meth:`WriteSurfaceAngularFluxes` raises, and a transient
    started from this state rebuilds the angular flux from the scalar flux.
    )"
  );
  pi_k_eigen_solver.def(
    py::init(
      [](py::kwargs& params)
      {
        return PowerIterationKEigenSolver::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    Construct a power iteration k-eigen solver.

    Parameters
    ----------
    problem: pyopensn.solver.DiscreteOrdinatesProblem
        Existing DiscreteOrdinatesProblem instance.
    acceleration: pyopensn.solver.DiscreteOrdinatesKEigenAcceleration
        Optional DiscreteOrdinatesKEigenAcceleration instance for acceleration. It must be
        created for the same ``problem``. ``Initialize()`` checks the requirements of the
        acceleration method against the problem and raises a ``ValueError`` listing every
        violation.
    max_iters: int, default = 1000
        Maximum power iterations allowed.
    k_tol: float, default = 1.0e-10
        Tolerance on the estimated relative error of the k-eigenvalue. The iteration converges
        when the relative change of k between power iterations is below ``k_tol * (1 - rho)``
        in two consecutive iterations, where ``rho`` is the convergence rate estimated from the
        change of the production-normalized flux. Values below ``1.0e-12`` are treated as
        ``1.0e-12``.
    fission_source_tol: float, default = 1.0e-6
        Tolerance on the estimated error of the fission-source shape. Each fissionable cell's
        fission production is divided by the total production, and the root-mean-square relative
        change of these cell sources between power iterations must be below
        ``fission_source_tol * (1 - rho)``, with ``rho`` as for ``k_tol``, or below the round-off
        level ``100 * eps`` (about ``2.2e-14``), which also passes. A cell whose previous
        source is not positive adds nothing to the sum but counts as a cell. This test is applied
        in addition to the ``k_tol`` test, because k can settle while the flux shape still
        changes. It needs a positive, finite fission production: a starting flux without one,
        such as a zero flux with ``reset_phi0=False``, raises an error when
        :meth:`Execute` starts. ``0`` disables the test.
    flux_tol: float, default = 1.0e-6
        Tolerance on the estimated error of the flux, used only with CMFD acceleration. The
        relative L2 change of all flux moments, each iterate divided by its total fission
        production, must be below ``flux_tol * (1 - rho)``, with ``rho`` as for ``k_tol``. With
        one sweep per update, a change can take several updates to reach a fissile group, which
        k and the fission sources do not see until it does. The norm is global and dominated by
        the largest fluxes, so it does not bound the flux of a group or region whose flux is
        small. ``0`` disables the test.
    sweeps_per_update: int, default = 0
        Maximum number of within-group iterations of each groupset in each across-groupset (AGS)
        pass of a power iteration. A power iteration makes up to ``max_ags_iterations`` AGS
        passes, one by default. The number of sweeps depends on the within-group method:
        an iteration is one sweep with ``classic_richardson``, and the PETSc methods make
        additional sweeps, for the right-hand side and to rebuild the angular flux. ``0``
        selects 1. One iteration gives the fewest total sweeps. More iterations reduce the number
        of CMFD corrections but not the number of sweeps. Use more than one when a coarse solve
        costs about as much as a sweep, or when the power iteration oscillates with one. Applies
        only with :class:`pyopensn.solver.CMFDAcceleration`; other acceleration methods reject it.
    reset_phi0: bool, default=True
        If true, reinitializes scalar fluxes to 1.0.
    compute_balance: bool, default=False
        If true, print the balance table, with production scaled by ``1/k_eff``, after
        :meth:`Execute` completes.
    max_ags_iterations: int, default=1
        Maximum number of across-groupset (AGS) iterations per power iteration. Used only when
        the problem has more than one groupset. Must be at least 1.
    ags_tolerance: float, default=1.0e-6
        AGS convergence tolerance. It bounds the residual of the coupled system, in the
        measure of the groupset solves, with the ``'residual'`` check, the relative change with
        the ``'pointwise'`` check, and the change in the units of the flux with the ``'l2'``
        check. Must be at least ``1.0e-18``.
    ags_convergence_check: {'residual', 'pointwise', 'l2'}, default='residual'
        AGS convergence check. ``'residual'`` measures the largest residual of the iterate that
        a groupset solve starts from, in the measure of its own convergence test, the same
        measure that the groupset ``l_abs_tol`` bounds for the PETSc inner methods.
        ``'pointwise'`` measures the largest change between passes of any flux moment relative
        to the local flux, and ``'l2'`` the absolute L2 norm of the change of all flux moments.
    ags_groupset_order: {'ascending', 'descending', 'auto'}, default='ascending'
        Order in which the AGS iteration solves the groupsets. ``'ascending'`` solves groupset
        0 first, from high to low energy, ``'descending'`` the last groupset first, and
        ``'auto'`` ascends in forward mode and descends in adjoint mode. Use ``'auto'`` for
        adjoint problems with several groupsets.

    Notes
    -----
    With more than one groupset, each power iteration makes up to ``max_ags_iterations``
    across-groupset passes, one by default. The fission source is lagged anyway, so the power
    iteration converges the coupling between groupsets together with the fission source.

    If the problem was constructed with ``options={'read_restart_path': ...}``,
    restart data is read during :meth:`Initialize`. If it was constructed with
    ``options={'restart_writes_enabled': True, ...}``, timed restart dumps may
    be written during the outer iteration loop and a final restart dump is
    written when execution completes.
    )"
  );
  pi_k_eigen_solver.def(
    "GetEigenvalue",
    &PowerIterationKEigenSolver::GetEigenvalue,
    R"(
    Return the current k-eigenvalue.
    )"
  );
  pi_k_eigen_solver.def(
    "GetNumPowerIterations",
    &PowerIterationKEigenSolver::GetNumPowerIterations,
    R"(
    Return the number of completed power iterations.
    )"
  );
  pi_k_eigen_solver.def(
    "GetNumSweeps",
    &PowerIterationKEigenSolver::GetNumSweeps,
    R"(
    Return the total number of transport sweeps applied by all WGS solvers.
    )"
  );
  pi_k_eigen_solver.def(
    "IsConverged",
    &PowerIterationKEigenSolver::IsConverged,
    R"(
    Return True if the last :meth:`Execute` met the convergence criteria.

    Convergence requires the k-eigenvalue test on ``k_tol`` and, unless ``fission_source_tol``
    is ``0``, the fission-source test on ``fission_source_tol`` to pass and, when an acceleration
    method is attached, its own convergence check to pass. CMFD also requires the flux test on
    ``flux_tol``, unless it is ``0``, and three consecutive applied or three consecutive skipped
    corrections. Returns False if ``max_iters`` was reached first, if the solve raised an
    exception, and before the first :meth:`Execute` after :meth:`Initialize`.

    With acceleration, one power iteration without acceleration, with as many sweeps as an
    accelerated update and counted in :meth:`GetNumPowerIterations` and against ``max_iters``,
    must then change ``k_eff`` and the fission source by at most twice ``k_tol`` and
    ``fission_source_tol``. The limits are never below round-off, the ``k_eff`` limit is at least
    ``2e-12``, and with ``fission_source_tol=0`` the fission source is not compared. For CMFD,
    the normalized flux change must also be within twice ``flux_tol`` or round-off, unless
    ``flux_tol`` is ``0``. A larger
    change shows that the accelerated iterate is not a fixed point of the power iteration to the
    tolerances. The iteration then continues from the result of the check, with the tolerances of
    its convergence test divided by the ratio of the change to its limit. The limits of later
    checks keep the configured tolerances. It stops without convergence if a check fails while
    those tolerances are already at round-off, because the accelerated iteration then converges
    to a state that is not a fixed point of the power iteration. The check is a fixed-point test,
    not a bound on the error in either direction: a change of ``k_eff`` can come from a shape
    error while ``k_eff`` is exact, and at a dominance ratio near one, one power iteration changes
    a large shape error only slightly.

    Finally, an accelerated solve, or one that started from a fission source of both signs, must
    have a fission production of one sign in every cell, apart from 0.1% of the total, otherwise
    the solution is a higher mode or a fundamental mode whose discretization does not preserve
    positivity. A failed check warns and returns False. This check is a diagnostic, and the user
    guide explains how to decide which case applies. An unaccelerated solve from a one-signed
    start is not checked: with a discretization that preserves positivity it cannot converge to a
    higher mode, and with one that does not, the check would report its fundamental mode as a
    higher mode.
    )"
  );
  pi_k_eigen_solver.def(
    "GetConvergenceRate",
    &PowerIterationKEigenSolver::GetConvergenceRate,
    R"(
    Return the convergence rate estimated in the last power iteration of :meth:`Execute`, from
    the change of the production-normalized flux between iterations.

    The errors of ``k_eff`` and of the fission source are about their last changes divided by
    ``1 - rate``, which :meth:`Execute` reports. Without acceleration, and with inner solves that
    converge in every power iteration, the rate estimates the dominance ratio ``k_2 / k_1``.
    With fewer inner iterations it also includes the convergence of the scattering source, and
    with acceleration it is the rate of the accelerated iteration. The value is that of the last
    :meth:`Execute` that returned: one that raises, in validation or in the solve, does not change
    it. Returns NaN before the first :meth:`Execute` returns, and when that call measured no rate,
    which the log reports as unavailable: a rate needs two changes of the same iteration map,
    which an update that broke down first or a failed check in the last iteration leaves out.
    )"
  );
  pi_k_eigen_solver.def(
    "GetFissionSourceChange",
    &PowerIterationKEigenSolver::GetFissionSourceChange,
    R"(
    Return the root-mean-square relative change of the normalized cell fission sources in the
    last power iteration of :meth:`Execute`. Returns 0 when ``fission_source_tol`` is 0.
    )"
  );
  pi_k_eigen_solver.def(
    "ComputeBalanceTable",
    [](const PowerIterationKEigenSolver& self)
    {
      return BalanceTableToDict(self.ComputeBalanceTable());
    },
    R"(
    Compute and return the global balance table using the solver's normalization.
    This is a collective operation and must be called on all ranks.

    Returns
    -------
    dict
        Dictionary with the following entries:

        - ``absorption_rate``:
          Global integral of ``sigma_a * phi`` summed over groups. In adjoint mode,
          ``phi`` is the adjoint flux and the coefficient of group ``g`` is
          ``sigma_t[g]`` minus the forward P0 scattering into ``g`` from all groups.
        - ``inactive_transfer_rate``:
          Present when a material has more groups than the problem transports.
          Signed rate of P0 scattering from simulated groups to omitted groups,
          using the transfer matrix of the solve.
        - ``production_rate``:
          Global volumetric production/source rate used by the solver,
          approximately ``integral Q dV`` summed over groups and the full domain.
        - ``inflow_rate``:
          Global incoming boundary contribution integrated over incoming
          angular flux on boundaries. On reflecting boundaries the outgoing partial
          current is counted as the incoming one, so reflecting faces add equal
          amounts to ``inflow_rate`` and ``outflow_rate`` and cancel in ``balance``.
          The incoming angular flux and the boundary types are those the last solve
          recorded, when it stored the angular flux and nothing has replaced it
          since. :py:meth:`DiscreteOrdinatesProblem.ZeroPsi`,
          :py:meth:`LBSProblem.ReadAngularFluxes`, and restart data replace the
          stored angular flux and discard the record. Without a record
          the boundaries are read as they are now, and with ``use_source_moments`` a
          boundary that is not reflecting adds nothing, as in the sweeps.
        - ``outflow_rate``:
          Global outgoing boundary contribution accumulated from face outflow
          tallies, including reflecting boundaries (see ``inflow_rate``).
        - ``uncollided_outflow_rate``:
          Present only for a problem with an uncollided flux. The outflow of the
          uncollided flux, which ``outflow_rate`` includes and
          :py:meth:`ComputeLeakage` does not.
        - ``balance``:
          Rate balance,
          ``production_rate + inflow_rate - absorption_rate - outflow_rate``
          less ``inactive_transfer_rate`` when present.

    Notes
    -----
    For k-eigenvalue balance reporting, this solver scales the production term by
    ``1 / k_eff`` before forming both ``production_rate`` and ``balance``.
    )"
  );
  // clang-format on
}

// Wrap LBS solver
void
WrapDiscreteOrdinatesKEigenAcceleration(py::module& slv)
{
  // clang-format off
  // discrete ordinates k-eigen acceleration base
  auto acceleration = py::class_<DiscreteOrdinatesKEigenAcceleration,
                                 std::shared_ptr<DiscreteOrdinatesKEigenAcceleration>>(
    slv,
    "DiscreteOrdinatesKEigenAcceleration",
    R"(
    Base class for discrete ordinates k-eigenvalue acceleration methods.

    Wrapper of :cpp:class:`opensn::DiscreteOrdinatesKEigenAcceleration`.
    )"
  );
  // SCDSA acceleration
  auto scdsa_acceleration = py::class_<SCDSAAcceleration,
                                       std::shared_ptr<SCDSAAcceleration>,
                                       DiscreteOrdinatesKEigenAcceleration>(
    slv,
    "SCDSAAcceleration",
    R"(
    Construct an SCDSA accelerator for the power iteration k-eigenvalue solver.

    Wrapper of :cpp:class:`opensn::SCDSAAcceleration`.

    Requires a single groupset. With AAH, this accelerator rejects ``l_max_its=1``.
    With CBC, it rejects ``l_max_its=1`` if any rank delays angular flux
    at a cycle cut or a reflecting boundary.
    ``sdm='pwlc'`` is not supported in 1D spherical geometry. The owning solver checks these
    requirements collectively in ``Initialize()`` and raises ``ValueError`` on every rank
    if the configuration is invalid. With ``l_max_its`` greater than one, each power iteration
    performs one additional sweep after the groupset solve to form the scalar-flux change.
    )"
  );
  scdsa_acceleration.def(
    py::init(
      [](py::kwargs& params)
      {
        return SCDSAAcceleration::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    SCDSA acceleration for the power iteration k-eigenvalue solver.

    Parameters
    ----------
    problem: pyopensn.solver.DiscreteOrdinatesProblem
        Existing DiscreteOrdinatesProblem instance.
    l_abs_tol: float, default=1.0e-10
        Residual tolerance of the diffusion solves, relative to the norm of their right-hand
        side (the name is historical).
    max_iters: int, default=100
        Maximum allowable iterations of the diffusion solves. Must be at least 1.
    verbose: bool, default=False
        If true, enables verbose output.
    petsc_options: str, default=""
        PETSc options for the diffusion solver, without the options prefix, for example
        ``"-ksp_type gmres"``. ``-ksp_rtol`` and ``-ksp_max_it`` replace ``l_abs_tol`` and
        ``max_iters``.
    name: str, default="SCDSAAcceleration"
        Name of the accelerator. Followed by ``_``, it is the PETSc options prefix of its
        diffusion solver.
    pi_max_its: int, default=50
        Maximum allowable iterations for inner power iterations. Must be at least 1.
    pi_k_tol: float, default=1.0e-10
        k-eigenvalue tolerance for the inner power iterations.
    sdm: str, default="pwld"
        Spatial discretization method to use for the diffusion solver. Valid choices are:
            - 'pwld' : Piecewise Linear Discontinuous
            - 'pwlc' : Piecewise Linear Continuous
    )"
  );
  // SMM acceleration
  auto smm_acceleration = py::class_<SMMAcceleration,
                                     std::shared_ptr<SMMAcceleration>,
                                     DiscreteOrdinatesKEigenAcceleration>(
    slv,
    "SMMAcceleration",
    R"(
    Construct an SMM accelerator for the power iteration k-eigenvalue solver.

    Wrapper of :cpp:class:`opensn::SMMAcceleration`.

    Requires a single groupset, isotropic (P0) scattering, ``options.save_angular_flux=True``,
    only vacuum and reflecting boundaries (an isotropic boundary is rejected even with zero
    strength). With AAH, this accelerator rejects ``l_max_its=1``. With CBC, it rejects
    ``l_max_its=1`` if any rank delays angular flux
    at a cycle cut or a reflecting boundary. The owning solver checks these
    requirements collectively in ``Initialize()`` and raises ``ValueError`` on every rank
    if the configuration is invalid.

    SMM returns the eigenvalue of its low-order problem, which differs from the transport
    eigenvalue by the error of the low-order discretization. A power iteration with SMM therefore
    fails the check without acceleration and reports
    :py:meth:`PowerIterationKEigenSolver.IsConverged` False.
    )"
  );
  smm_acceleration.def(
    py::init(
      [](py::kwargs& params)
      {
        return SMMAcceleration::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    SMM acceleration for the power iteration k-eigenvalue solver.

    Warnings
    --------
       SMM acceleration is **experimental** and should be used with caution!
       SMM acceleration only supports problems with isotropic scattering.
       SMM acceleration does not support void groups, in which the transport cross section of a
       material is zero or below the problem option ``dsa_void_sigma_tr`` (default 1e-12).

    Parameters
    ----------
    problem: pyopensn.solver.DiscreteOrdinatesProblem
        Existing DiscreteOrdinatesProblem instance.
    l_abs_tol: float, default=1.0e-10
        Residual tolerance of the diffusion solves, relative to the norm of their right-hand
        side (the name is historical).
    max_iters: int, default=100
        Maximum allowable iterations of the diffusion solves. Must be at least 1.
    verbose: bool, default=False
        If true, enables verbose output.
    petsc_options: str, default=""
        PETSc options for the diffusion solver, without the options prefix, for example
        ``"-ksp_type gmres"``. ``-ksp_rtol`` and ``-ksp_max_it`` replace ``l_abs_tol`` and
        ``max_iters``.
    name: str, default="SMMAcceleration"
        Name of the accelerator. Followed by ``_``, it is the PETSc options prefix of its
        diffusion solver.
    pi_max_its: int, default=50
        Maximum allowable iterations for inner power iterations. Must be at least 1.
    pi_k_tol: float, default=1.0e-10
        k-eigenvalue tolerance for the inner power iterations.
    sdm: str, default="pwlc"
        Spatial discretization method to use for the diffusion solver. Valid choices are:
            - 'pwld' : Piecewise Linear Discontinuous
            - 'pwlc' : Piecewise Linear Continuous
    )"
  );
  // CMFD acceleration
  auto cmfd_acceleration = py::class_<CMFDAcceleration,
                                      std::shared_ptr<CMFDAcceleration>,
                                      DiscreteOrdinatesKEigenAcceleration>(
    slv,
    "CMFDAcceleration",
    R"(
    Construct a CMFD accelerator for the power iteration k-eigenvalue solver.

    Wrapper of :cpp:class:`opensn::CMFDAcceleration`.
    )"
  );
  cmfd_acceleration.def(
    py::init(
      [](py::kwargs& params)
      {
        return CMFDAcceleration::Create(kwargs_to_param_block(params));
      }
    ),
    R"(
    CMFD acceleration for the power iteration k-eigenvalue solver.

    Each power iteration runs the transport update, with at most ``sweeps_per_update``
    within-group iterations of each groupset in each across-groupset pass (one iteration and one
    pass by default), restricts the transport flux and currents to a coarse mesh, solves the coarse
    partial-current CMFD (pCMFD) eigenproblem, and scales the transport flux moments of each
    coarse cell and coarse group by the ratio of the coarse solution to the restricted flux, as
    well as the lagged angular fluxes that the next sweep reads, a saved angular flux and the face
    outflow tallies. The method is fixed: the
    partial-current closure, unrelaxed corrections, a Wielandt-shifted coarse power iteration
    converged to a fraction of the transport change, and an automatic coarse linear solver.

    A correction is made only when the coarse eigenproblem is certified to have a positive
    fundamental mode: every restricted transport flux is positive, so that the partial-current
    closure is defined, and the coarse operator is then checked to be an M-matrix (nonpositive
    off-diagonal entries, positive diagonal, and a positive solution ``y`` of ``A y = 1`` with
    ``A y`` positive, which holds exactly for a nonsingular M-matrix), and the coarse production
    is checked to be nonnegative and finite. The Wielandt shift is the Collatz-Wielandt upper bound
    on the coarse eigenvalue from one unshifted iteration. With exact solves it is at or above the
    fundamental eigenvalue and every coarse iterate stays nonnegative. The computed solves are
    inexact, so a correction whose coarse solution is not positive is skipped. A coarse linear
    solve is accepted when its normwise backward error is within the linear solver's relative
    tolerance. A correction that is not certified, whose coarse linear solve fails, whose coarse
    eigensolve does not converge within 1000 iterations, or that gives an invalid k or a
    non-finite flux, is skipped and the unaccelerated transport update is used for that power
    iteration. A discontinuous transport discretization can give negative cell fluxes and partial
    currents in optically thick transport cells, which prevents the certificate. A transport update
    whose fission production is not positive, or whose flux is not finite, cannot be corrected,
    and the power iteration stops without converging.

    The owning solver's ``k_tol``, ``fission_source_tol`` and ``flux_tol`` decide convergence. They
    are applied once the last three updates were all applied or all skipped, so that the rate
    estimate describes one iteration map.

    Parameters
    ----------
    problem: pyopensn.solver.DiscreteOrdinatesProblem
        Existing DiscreteOrdinatesProblem instance.
    coarse_mesh: str or dict, default="local_aggregation"
        The coarse mesh. A string selects a type with its defaults, and a dict selects a type
        and its parameters with a ``"type"`` key:

        - ``"local_aggregation"`` or ``{"type": "local_aggregation", "size": 32}``: connected
          aggregates of about ``size`` fine cells within each MPI rank. The general default for
          unstructured meshes. It does not follow axial layers on extruded meshes.
        - ``{"type": "global_aggregation", "size": 32}``: aggregates that may span MPI ranks.
          It does not repartition the transport mesh.
        - ``{"type": "reactor_lattice", "origin": [x0, y0], "pitch": [px, py],
          "shape": [nx, ny], "axial_edges": [z0, z1, ...]}``: one coarse cell per face-connected
          part of the transport cells in each lattice cell and axial layer, covering
          ``[x0, x0 + nx px]`` by ``[y0, y0 + ny py]``. Without ``axial_edges``, the lattice
          cells are whole columns. The recommended coarse mesh for lattice problems.
        - ``{"type": "cartesian", "x_edges": [...], "y_edges": [...], "z_edges": [...]}``:
          one coarse cell per face-connected part of the transport cells in each Cartesian box.
          Each edge list is strictly increasing and optional,
          and an omitted list leaves that axis undivided. At least one is required.
        - ``{"type": "logical_volumes", "volumes": [lv, ...]}``: one coarse cell per connected
          part of each logical volume. Each cell centroid must lie in exactly one volume.
        - ``"identity"``: one coarse cell per transport cell, for testing.

        The overlays (``reactor_lattice``, ``cartesian`` and ``logical_volumes``) assign each
        transport cell by its centroid. Every centroid must lie in exactly one region, and a
        centroid outside the lattice, outside the given edges of an axis, or in no logical
        volume is an error. A region becomes one coarse cell per face-connected part of the
        transport cells in it, so a region in two disconnected parts gives two coarse cells and
        an empty region gives none.

        Coarse cells may contain several materials. Their coefficients are homogenized from the
        transport flux before every correction, which preserves the reaction rates of the
        transport iterate. Where the fluxes of a coarse group cancel within roundoff, the
        coefficients of that group use volume weights instead and do not preserve the rates. The
        lattice and
        Cartesian types log the number of fine faces between coarse cells that do not lie on a
        coarse-mesh plane, and warn about intervals narrower than a tenth of the median width
        along their axis.
    coarse_groups: int or str, default="auto"
        Number of CMFD energy groups. The ``G`` transport groups are split into consecutive
        coarse groups of ``ceil(G / coarse_groups)`` groups each, which may give fewer coarse
        groups than requested. ``"auto"`` keeps every group when ``G <= 16`` and targets 16
        coarse groups otherwise.
    verbose: bool, default=False
        If true, prints the coarse-cell optical thickness, operator sign counts, balance
        residuals, correction metrics and timings.
    petsc_options: str, default=""
        PETSc options for the coarse linear solver, without the options prefix, for example
        ``"-ksp_type fgmres -pc_type asm"``. They reach only the coarse solver of this
        accelerator. They are applied after the automatic choice and replace it where they
        overlap.
    name: str, default="CMFDAcceleration"
        Name of the accelerator. Followed by ``_``, it is the PETSc options prefix of its coarse
        linear solver.

    Notes
    -----
    **Coarse linear solver.** CMFD factorizes the coarse operator with SuperLU_DIST or MUMPS,
    or with PETSc's own LU on one rank, when the estimated memory of the factorization is at most 1 GiB per MPI rank, and otherwise
    uses FGMRES with an additive Schwarz preconditioner and ILU(0) subdomain solves. A coarse
    solve is accepted if its normwise backward error is within the relative linear tolerance or
    its 2-norm residual is within the absolute linear tolerance, which is ``1e-200`` unless
    ``petsc_options`` changes it. A correction whose coarse solve is not accepted is skipped
    instead of applied.

    **Optically thick coarse cells.** With one sweep per update, the power iteration with CMFD
    converges at a rate that approaches one as the coarse cells become optically thick: about
    0.66 per update at 1.35 transport mean free paths, 0.93 at 5.4 and 0.99 at 22, whatever the
    scattering ratio. CMFD warns once when coarse cells are thicker than 3 mean free paths.
    Thinner transport cells in that direction restore fast convergence. The coarse mesh cannot
    be finer than the transport mesh.

    **Angular quadrature.** The quadrature of every groupset must integrate the spherical
    harmonics of the scattering source over the unit sphere exactly, through the scattering order
    of that source, the smaller of those of the cross sections and of the quadrature, because the
    coarse balance models scattering with the zeroth moment only. The solver's ``Initialize()`` rejects a quadrature that does not, for example a product
    quadrature with one polar level per hemisphere and scattering order 4 or more.
    )"
  );
  cmfd_acceleration.def(
    "GetNumCoarseCells",
    &CMFDAcceleration::GetNumCoarseCells,
    R"(
    Return the global number of CMFD coarse cells.

    The owning solver builds the coarse mesh at the start of each ``Execute()``; before the first
    ``Execute()`` the count is zero.
    )"
  );
  cmfd_acceleration.def(
    "GetHomogenizedRemovalXS",
    &CMFDAcceleration::GetHomogenizedRemovalXS,
    R"(
    Return the removal coefficients of the last assembled CMFD operator for one coarse cell.

    Each ``Execute()`` of the owning solver first assembles a volume-weighted operator. Each
    power iteration then reassembles it from the transport iterate produced by that iteration's
    sweeps, before the CMFD correction is applied. After ``Execute()`` returns, the values are
    those of its last assembly.

    Parameters
    ----------
    coarse_cell_global_id: int
        Global id of a coarse cell owned by the calling rank. Ids run from zero to
        ``GetNumCoarseCells() - 1``; with ``"local_aggregation"`` and ``"global_aggregation"``
        each coarse cell is owned by one rank.

    Returns
    -------
    List[float]
        One removal coefficient per CMFD energy group.

    Raises
    ------
    ValueError
        If the coarse cell is not owned by the calling rank.
    RuntimeError
        If called before the first ``Execute()`` of the owning solver.

    Notes
    -----
    Not collective.
    )",
    py::arg("coarse_cell_global_id")
  );
  cmfd_acceleration.def(
    "GetHomogenizedDiffusionCoefficient",
    &CMFDAcceleration::GetHomogenizedDiffusionCoefficient,
    R"(
    Return the diffusion coefficients of the last assembled CMFD operator for one coarse cell.

    The operator lifecycle, exceptions, and collectivity are as for
    :py:meth:`GetHomogenizedRemovalXS`.

    Parameters
    ----------
    coarse_cell_global_id: int
        Global id of a coarse cell owned by the calling rank.

    Returns
    -------
    List[float]
        One diffusion coefficient per CMFD energy group.
    )",
    py::arg("coarse_cell_global_id")
  );
  cmfd_acceleration.def(
    "GetHomogenizedScatteringXS",
    &CMFDAcceleration::GetHomogenizedScatteringXS,
    R"(
    Return the P0 transfer matrix of the last assembled CMFD operator for one coarse cell.

    The diagonal is the within-group transfer, which the operator already accounts for in the
    removal coefficient. In adjoint mode the matrix is the transpose used by the adjoint
    operator. The operator lifecycle, exceptions, and collectivity are as for
    :py:meth:`GetHomogenizedRemovalXS`.

    Parameters
    ----------
    coarse_cell_global_id: int
        Global id of a coarse cell owned by the calling rank.

    Returns
    -------
    List[float]
        Row-major matrix with ``num_coarse_groups**2`` entries; entry ``[g, gp]`` is the
        transfer from coarse group ``gp`` to ``g``.
    )",
    py::arg("coarse_cell_global_id")
  );
  cmfd_acceleration.def(
    "GetHomogenizedProductionXS",
    &CMFDAcceleration::GetHomogenizedProductionXS,
    R"(
    Return the production matrix of the last assembled CMFD operator for one coarse cell.

    Delayed production is included when precursors are enabled. In adjoint mode the matrix is
    the transpose used by the adjoint operator. The operator lifecycle, exceptions, and
    collectivity are as for :py:meth:`GetHomogenizedRemovalXS`.

    Parameters
    ----------
    coarse_cell_global_id: int
        Global id of a coarse cell owned by the calling rank.

    Returns
    -------
    List[float]
        Row-major matrix with ``num_coarse_groups**2`` entries; entry ``[g, gp]`` is the
        production in coarse group ``g`` per unit flux in coarse group ``gp``.
    )",
    py::arg("coarse_cell_global_id")
  );
  cmfd_acceleration.def(
    "GetNumAppliedCorrections",
    &CMFDAcceleration::GetNumAppliedCorrections,
    R"(
    Return the number of CMFD corrections applied during the last power-iteration solve.

    The count is reset at the start of each solve.
    )"
  );
  cmfd_acceleration.def(
    "GetNumSkippedCorrections",
    &CMFDAcceleration::GetNumSkippedCorrections,
    R"(
    Return the number of CMFD corrections skipped during the last power-iteration solve.

    A correction is skipped when a coarse linear solve does not converge, when the coarse power
    iteration breaks down with a coarse fission production or k that is not positive and
    finite, when it does not meet its tolerances within 1000 iterations, or when the correction
    would give a non-finite flux or an invalid k. The power
    iteration then uses the unaccelerated transport update. The count is reset at the start of
    each solve.
    )"
  );
  // clang-format on
}

// Wrap the solver components of OpenSn
void
py_solver(py::module& pyopensn)
{
  py::module slv = pyopensn.def_submodule("solver", "Solver module.");
  WrapProblem(slv);
  WrapSolver(slv);
  WrapLBS(slv);
  WrapUncollidedSolver(slv);
  WrapSteadyState(slv);
  WrapTransient(slv);
  WrapNLKEigen(slv);
  WrapDiscreteOrdinatesKEigenAcceleration(slv);
  WrapPIteration(slv);
}

} // namespace opensn
