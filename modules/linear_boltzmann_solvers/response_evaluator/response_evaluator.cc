// SPDX-FileCopyrightText: 2024 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/response_evaluator/response_evaluator.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/io/discrete_ordinates_problem_io.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/point_source/point_source.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/volumetric_source/volumetric_source.h"
#include "modules/linear_boltzmann_solvers/lbs_problem/io/lbs_problem_io.h"
#include "framework/utils/collective_error.h"
#include "framework/math/spatial_weight_function.h"
#include "framework/mesh/mesh/mesh.h"
#include "framework/logging/log.h"
#include "framework/parameters/input_parameters.h"
#include "framework/runtime.h"
#include "framework/utils/error.h"
#include "mpicpp-lite/mpicpp-lite.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace mpi = mpicpp_lite;

namespace opensn
{

InputParameters
ResponseEvaluator::GetInputParameters()
{
  InputParameters params;

  params.AddRequiredParameter<std::shared_ptr<Problem>>("problem",
                                                        "A handle to an existing LBS problem.");
  params.AddOptionalParameterBlock(
    "options", ParameterBlock(), "The specification of data sets and forward sources to use.");
  // "options" follows the "response::OptionsBlock" parameter-block schema.

  return params;
}

std::shared_ptr<ResponseEvaluator>
ResponseEvaluator::Create(const ParameterBlock& params)
{
  return CreateObject<ResponseEvaluator>("ResponseEvaluator", params);
}

ResponseEvaluator::ResponseEvaluator(const InputParameters& params)
  : do_problem_(params.GetSharedPtrParam<Problem, DiscreteOrdinatesProblem>("problem"))
{
  if (params.IsParameterValid("options"))
  {
    auto options = GetOptionsBlock();
    options.AssignParameters(params.GetParam("options"));
    SetOptions(options);
  }
}

InputParameters
ResponseEvaluator::GetOptionsBlock()
{
  InputParameters params;

  params.AddOptionalParameterArray(
    "data", {}, "An array of tables containing data specifications.");
  // Each "data" entry follows the "response::DataOptionsBlock" parameter-block schema.

  params.AddOptionalParameter("clear_sources", false, "A flag to clear existing sources.");
  params.AddOptionalParameterBlock(
    "sources", ParameterBlock(), "An array of tables containing source specification information.");
  // Each "sources" entry follows the "response::SourceOptionsBlock" parameter-block schema.

  params.SetErrorOriginScope("ResponseEvaluator options");
  return params;
}

void
ResponseEvaluator::SetOptions(const InputParameters& params)
{
  if (params.IsParameterValid("data"))
  {
    const auto& user_data_params = params.GetParam("data");
    user_data_params.RequireBlockTypeIs(ParameterBlockType::ARRAY);
    for (int p = 0; p < user_data_params.GetNumParameters(); ++p)
    {
      auto data_params = GetDataOptionsBlock();
      data_params.AssignParameters(user_data_params.GetParam(p));
      SetDataOptions(data_params);
    }
  }

  if (params.IsParameterValid("clear_sources") and params.GetParamValue<bool>("clear_sources"))
  {
    material_sources_.clear();
    point_sources_.clear();
    volumetric_sources_.clear();
    boundary_sources_.clear();
  }

  if (params.IsParameterValid("sources"))
  {
    auto source_params = GetSourceOptionsBlock();
    source_params.AssignParameters(params.GetParam("sources"));
    SetSourceOptions(source_params);
  }
}

InputParameters
ResponseEvaluator::GetDataOptionsBlock()
{
  InputParameters params;

  params.AddRequiredParameter<std::string>(
    "name",
    "A name given to the data to identify it when querying the response evaluation routine.");
  params.AddRequiredParameterBlock(
    "file_prefixes",
    "A table containing file prefixes for flux moment, angular flux, and surface angular flux "
    "files. These are keyed by \"flux_moments\", \"angular_fluxes\" and "
    "\"surface_angular_fluxes\", respectively.");
  params.AddOptionalParameterArray<std::string>(
    "surfaces",
    {},
    "Surfaces to read from the surface angular flux files: boundary names or interior surface "
    "names (both stored sides are read). A single side tag is accepted only together with its "
    "other side.");

  params.SetErrorOriginScope("ResponseEvaluator data options");
  return params;
}

void
ResponseEvaluator::SetDataOptions(const InputParameters& input)
{
  auto params = opensn::ResponseEvaluator::GetDataOptionsBlock();
  params.AssignParameters(input);

  const auto name = params.GetParamValue<std::string>("name");
  OpenSnInvalidArgumentIf(flux_data_.count(name) > 0,
                          "ResponseEvaluator: Data named \"" + name + "\" already exist.");

  const auto prefixes = params.GetParam("file_prefixes");
  const auto surfaces = params.GetParamVectorValue<std::string>("surfaces");
  OpenSnInvalidArgumentIf(not surfaces.empty() and not prefixes.Has("surface_angular_fluxes"),
                          "ResponseEvaluator: \"surfaces\" requires a \"surface_angular_fluxes\" "
                          "file prefix.");

  // Adjoint data must be in physical orientation so that the boundary term pairs directions
  // correctly. Forward data is also accepted, for example to integrate a forward flux against a
  // material source.
  FluxMomentData phi;
  if (prefixes.Has("flux_moments"))
    LBSSolverIO::ReadFluxMoments(*do_problem_,
                                 prefixes.GetParamValue<std::string>("flux_moments"),
                                 false,
                                 phi,
                                 FluxSolutionRole::UNSPECIFIED,
                                 AdjointFluxOrientation::PHYSICAL);

  AngularFluxData psi;
  if (prefixes.Has("angular_fluxes"))
    DiscreteOrdinatesProblemIO::ReadAngularFluxes(
      *do_problem_,
      prefixes.GetParamValue<std::string>("angular_fluxes"),
      psi,
      FluxSolutionRole::UNSPECIFIED,
      AdjointFluxOrientation::PHYSICAL);

  SurfaceAngularFluxData surf_psi;
  if (prefixes.Has("surface_angular_fluxes"))
  {
    OpenSnInvalidArgumentIf(surfaces.empty(),
                            "ResponseEvaluator: \"surfaces\" must be specified when reading "
                            "surface angular fluxes.");
    surf_psi = DistributeSurfaceAngularFluxes(
      prefixes.GetParamValue<std::string>("surface_angular_fluxes"), surfaces, mpi_comm);
  }

  flux_data_[name] = {std::move(phi), std::move(psi), std::move(surf_psi)};
  log.Log0Verbose1() << "Flux data " << name << " added to the stack";
}

InputParameters
ResponseEvaluator::GetSourceOptionsBlock()
{
  InputParameters params;

  params.AddOptionalParameterArray(
    "material", {}, "An array of tables containing material source specifications.");
  // Each "material" entry follows the "response::MaterialSourceOptionsBlock" parameter-block
  // schema.

  params.AddOptionalParameterArray<std::shared_ptr<PointSource>>(
    "point", {}, "An array of tables containing point source handles.");

  params.AddOptionalParameterArray<std::shared_ptr<VolumetricSource>>(
    "volumetric", {}, "An array of tables containing volumetric source handles.");

  params.AddOptionalParameterArray(
    "boundary", {}, "An array of tables containing boundary source specifications.");
  // Each "boundary" entry follows the "response::BoundarySourceOptionsBlock" parameter-block
  // schema.

  params.SetErrorOriginScope("ResponseEvaluator source options");
  return params;
}

InputParameters
ResponseEvaluator::GetBoundarySourceOptionsBlock()
{
  InputParameters params;

  params.AddRequiredParameter<std::string>("name",
                                           "Boundary name that identifies the specific boundary");
  params.AddRequiredParameter<std::string>("type", "Boundary type specification.");
  params.AddOptionalParameterArray<double>("group_strength",
                                           {},
                                           "Required only if \"type\" is \"isotropic\". An array "
                                           "of isotropic strength per group");
  params.ConstrainParameterRange("type", AllowableRangeList::New({"isotropic"}));

  params.SetErrorOriginScope("ResponseEvaluator boundary source");
  return params;
}

void
ResponseEvaluator::SetSourceOptions(const InputParameters& input)
{
  auto params = ResponseEvaluator::GetSourceOptionsBlock();
  params.AssignParameters(input);

  params.RequireBlockTypeIs(ParameterBlockType::BLOCK);

  // Add material sources
  if (params.Has("material"))
  {
    const auto& user_msrc_params = params.GetParam("material");
    for (int p = 0; p < user_msrc_params.GetNumParameters(); ++p)
    {
      auto msrc_params = GetMaterialSourceOptionsBlock();
      msrc_params.AssignParameters(user_msrc_params.GetParam(p));
      SetMaterialSourceOptions(msrc_params);
    }
  }

  // Add point sources
  if (params.Has("point"))
  {
    const auto& user_psrc_params = params.GetParam("point");
    for (int p = 0; p < user_psrc_params.GetNumParameters(); ++p)
    {
      point_sources_.push_back(
        user_psrc_params.GetParam(p).GetValue<std::shared_ptr<PointSource>>());
      point_sources_.back()->Initialize(*do_problem_);
    }
  }

  // Add volumetric sources
  if (params.Has("volumetric"))
  {
    const auto& user_dsrc_params = params.GetParam("volumetric");
    for (int p = 0; p < user_dsrc_params.GetNumParameters(); ++p)
    {
      volumetric_sources_.push_back(
        user_dsrc_params.GetParam(p).GetValue<std::shared_ptr<VolumetricSource>>());
      volumetric_sources_.back()->Initialize(*do_problem_);
    }
  }

  // Add boundary sources
  if (params.Has("boundary"))
  {
    const auto& user_bsrc_params = params.GetParam("boundary");
    for (int p = 0; p < user_bsrc_params.GetNumParameters(); ++p)
    {
      auto bsrc_params = ResponseEvaluator::GetBoundarySourceOptionsBlock();
      bsrc_params.AssignParameters(user_bsrc_params.GetParam(p));
      SetBoundarySourceOptions(bsrc_params);
    }
  }
}

InputParameters
ResponseEvaluator::GetMaterialSourceOptionsBlock()
{
  InputParameters params;

  params.AddRequiredParameter<unsigned int>("block_id", "The block id the source belongs to.");
  params.AddRequiredParameterArray("strength", "The group-wise material source strength.");

  params.SetErrorOriginScope("ResponseEvaluator material source");
  return params;
}

void
ResponseEvaluator::SetMaterialSourceOptions(const InputParameters& params)
{
  const auto blkid = params.GetParamValue<unsigned int>("block_id");
  OpenSnInvalidArgumentIf(material_sources_.count(blkid) > 0,
                          "ResponseEvaluator: A material source for block_id " +
                            std::to_string(blkid) + " already exists.");

  const auto values = params.GetParamVectorValue<double>("strength");
  OpenSnInvalidArgumentIf(values.size() != do_problem_->GetNumGroups(),
                          "ResponseEvaluator: The material source for block_id " +
                            std::to_string(blkid) + " has " + std::to_string(values.size()) +
                            " strength values. Expected one per group (" +
                            std::to_string(do_problem_->GetNumGroups()) + ").");
  OpenSnInvalidArgumentIf(std::any_of(values.begin(),
                                      values.end(),
                                      [](double value) { return not std::isfinite(value); }),
                          "ResponseEvaluator: The material source strengths for block_id " +
                            std::to_string(blkid) + " must be finite.");

  std::uint64_t local_cell_count = 0;
  for (const auto& cell : do_problem_->GetGrid()->GetLocalCells())
    if (cell->block_id == blkid)
      ++local_cell_count;
  std::uint64_t global_cell_count = 0;
  mpi_comm.all_reduce(local_cell_count, global_cell_count, mpi::op::sum<std::uint64_t>());
  OpenSnInvalidArgumentIf(global_cell_count == 0,
                          "ResponseEvaluator: Material source block_id " + std::to_string(blkid) +
                            " does not select any mesh cells.");

  material_sources_[blkid] = values;
  log.Log0Verbose1() << "Material source for block id " << blkid << " added to the stack";
}

void
ResponseEvaluator::SetBoundarySourceOptions(const InputParameters& params)
{
  // The schema restricts "type" to "isotropic".
  const auto bndry_name = params.GetParamValue<std::string>("name");
  const auto bid_opt = do_problem_->FindBoundaryID(bndry_name);
  OpenSnInvalidArgumentIf(not bid_opt.has_value(),
                          "ResponseEvaluator: Boundary \"" + bndry_name + "\" does not exist.");
  const auto bid = *bid_opt;
  OpenSnInvalidArgumentIf(boundary_sources_.count(bid) > 0,
                          "ResponseEvaluator: A boundary source for boundary \"" + bndry_name +
                            "\" already exists.");

  OpenSnInvalidArgumentIf(not params.Has("group_strength"),
                          "ResponseEvaluator: \"group_strength\" is required for boundary \"" +
                            bndry_name + "\" of type \"isotropic\".");
  params.RequireParameterBlockTypeIs("group_strength", ParameterBlockType::ARRAY);
  const auto values = params.GetParamVectorValue<double>("group_strength");
  OpenSnInvalidArgumentIf(values.size() != do_problem_->GetNumGroups(),
                          "ResponseEvaluator: The boundary source for boundary \"" + bndry_name +
                            "\" has " + std::to_string(values.size()) +
                            " group_strength values. Expected one per group (" +
                            std::to_string(do_problem_->GetNumGroups()) + ").");
  OpenSnInvalidArgumentIf(std::any_of(values.begin(),
                                      values.end(),
                                      [](double value) { return not std::isfinite(value); }),
                          "ResponseEvaluator: The boundary source strengths for boundary \"" +
                            bndry_name + "\" must be finite.");

  boundary_sources_[bid] = values;
}

void
ResponseEvaluator::ClearForwardSources()
{
  material_sources_.clear();
  point_sources_.clear();
  volumetric_sources_.clear();
  boundary_sources_.clear();
}

void
ResponseEvaluator::AddResponseData(const InputParameters& params)
{
  params.RequireBlockTypeIs(ParameterBlockType::ARRAY);
  for (size_t p = 0; p < params.GetNumParameters(); ++p)
  {
    auto spec = ResponseEvaluator::GetDataOptionsBlock();
    spec.AssignParameters(params.GetParam(p));
    SetDataOptions(spec);
  }
}

void
ResponseEvaluator::AddResponseSources(const InputParameters& params)
{
  auto spec = ResponseEvaluator::GetSourceOptionsBlock();
  spec.AssignParameters(params);
  SetSourceOptions(spec);
}

double
ResponseEvaluator::EvaluateResponse(const std::string& data_name) const
{
  const auto it = flux_data_.find(data_name);
  OpenSnInvalidArgumentIf(it == flux_data_.end(),
                          "ResponseEvaluator: No data named \"" + data_name + "\" exist.");
  const auto& phi_dagger = it->second.phi;
  const auto& psi_dagger = it->second.psi;

  OpenSnLogicalErrorIf(not material_sources_.empty() and phi_dagger.empty(),
                       "ResponseEvaluator: Material sources require the adjoint flux moments, "
                       "but data \"" +
                         data_name + "\" have none.");
  OpenSnLogicalErrorIf(not point_sources_.empty() and phi_dagger.empty(),
                       "ResponseEvaluator: Point sources require the adjoint flux moments, but "
                       "data \"" +
                         data_name + "\" have none.");
  OpenSnLogicalErrorIf(not volumetric_sources_.empty() and phi_dagger.empty(),
                       "ResponseEvaluator: Volumetric sources require the adjoint flux moments, "
                       "but data \"" +
                         data_name + "\" have none.");
  OpenSnLogicalErrorIf(not boundary_sources_.empty() and psi_dagger.empty(),
                       "ResponseEvaluator: Boundary sources require the adjoint angular fluxes, "
                       "but data \"" +
                         data_name + "\" have none.");

  const auto& grid = do_problem_->GetGrid();
  const auto& discretization = do_problem_->GetSpatialDiscretization();
  const auto& transport_views = do_problem_->GetCellTransportViews();
  const auto& unit_cell_matrices = do_problem_->GetUnitCellMatrices();
  const auto num_groups = do_problem_->GetNumGroups();
  // Point and volumetric sources are evaluated as the forward source assembly evaluates them: at
  // the problem's time, skipping sources that are inactive then.
  const double time = do_problem_->GetTime();

  double local_response = 0.0;
  // Only the ranks that own a source's cells evaluate it, including user callbacks. A failure
  // there is carried in the reduction of the response, so it is raised on every rank.
  const auto local_error = CaptureLocalError(
    [&]()
    {
      // Material sources
      if (not material_sources_.empty())
      {
        for (const auto& cell : grid->GetLocalCells())
        {
          const auto& cell_mapping = discretization.GetCellMapping(*cell);
          const auto& transport_view = transport_views[cell->local_id];
          const auto& fe_values = unit_cell_matrices[cell->local_id];
          const auto num_cell_nodes = cell_mapping.GetNumNodes();

          if (material_sources_.count(cell->block_id) > 0)
          {
            const auto& src = material_sources_.at(cell->block_id);
            for (size_t i = 0; i < num_cell_nodes; ++i)
            {
              const auto& V_i = fe_values.intV_shapeI(i);
              for (unsigned int g = 0; g < num_groups; ++g)
                local_response += src[g] * phi_dagger[transport_view.MapDOF(i, 0, g)] * V_i;
            }
          }
        } // for cell
      } // if material sources

      // Boundary sources
      if (not boundary_sources_.empty())
      {
        size_t gs = 0;
        for (const auto& groupset : do_problem_->GetGroupsets())
        {
          const auto& uk_man = groupset.psi_uk_man_;
          const auto& quadrature = groupset.quadrature;
          const auto num_gs_angles = quadrature->GetNumAngles();
          const auto& num_gs_groups = groupset.GetNumGroups();
          // Moment sources enter each direction divided by the quadrature weight sum W, so angular
          // inner products of forward and adjoint angular fluxes carry a factor W.
          const double weight_sum = quadrature->GetWeightSum();

          for (const auto& cell : grid->GetLocalCells())
          {
            const auto& cell_mapping = discretization.GetCellMapping(*cell);
            const auto& fe_values = unit_cell_matrices[cell->local_id];

            size_t f = 0;
            for (const auto& face : cell->faces)
            {
              const auto source = face.has_neighbor ? boundary_sources_.end()
                                                    : boundary_sources_.find(face.neighbor_id);
              if (source != boundary_sources_.end())
              {
                const auto& strength = source->second;
                const auto num_face_nodes = cell_mapping.GetNumFaceNodes(f);
                for (size_t fi = 0; fi < num_face_nodes; ++fi)
                {
                  const auto i = cell_mapping.MapFaceNode(f, fi);
                  const auto& intF_shapeI = fe_values.intS_shapeI[f](i);

                  for (size_t n = 0; n < num_gs_angles; ++n)
                  {
                    const auto& omega = quadrature->GetOmega(n);
                    const auto mu = omega.Dot(face.normal);
                    if (mu < 0.0)
                    {
                      const auto& wt = quadrature->GetWeight(n);
                      const auto weight = -mu * weight_sum * wt * intF_shapeI;
                      const auto dof_map = discretization.MapDOFLocal(*cell, i, uk_man, n, 0);

                      for (unsigned int gsg = 0; gsg < num_gs_groups; ++gsg)
                        local_response += weight * psi_dagger[gs][dof_map + gsg] *
                                          strength[groupset.first_group + gsg];
                    } // if outgoing
                  }
                } // for face node fi
              }
              ++f;
            } // for face
          } // for cell
          ++gs;
        } // for groupset
      } // if boundary sources

      // Point sources
      for (const auto& point_source : point_sources_)
      {
        if (not point_source->IsActive(time))
          continue;
        for (const auto& subscriber : point_source->GetSubscribers())
        {
          const auto& cell = grid->GetLocalCell(subscriber.cell_local_id);
          const auto& transport_view = transport_views[cell.local_id];

          const auto src = point_source->GetStrength(time, num_groups);
          // The source evaluation leaves non-finite values to the check after a solve, which a
          // response evaluation does not run.
          for (unsigned int g = 0; g < num_groups; ++g)
            OpenSnInvalidArgumentIf(not std::isfinite(src[g]),
                                    "ResponseEvaluator: A point source strength in group " +
                                      std::to_string(g) + " (" + ValueStr(src[g]) +
                                      ") is not finite at time " + ValueStr(time) + ".");
          const auto& vol_wt = subscriber.volume_weight;

          const auto num_cell_nodes = transport_view.GetNumNodes();
          for (int i = 0; i < num_cell_nodes; ++i)
          {
            const auto& shape_val = subscriber.shape_values(i);
            for (unsigned int g = 0; g < num_groups; ++g)
              local_response +=
                vol_wt * shape_val * src[g] * phi_dagger[transport_view.MapDOF(i, 0, g)];
          } // for node i
        } // for subscriber
      }

      // Volumetric sources. The forward solve applies the mass matrix to the nodal source values,
      // so the response is sum_ij phi_dagger_i M_ij q_j.
      for (const auto& volumetric_source : volumetric_sources_)
      {
        if (not volumetric_source->IsActive(time))
          continue;
        for (const std::uint32_t local_id : volumetric_source->GetSubscribers())
        {
          const auto& cell = grid->GetLocalCell(local_id);
          const auto& transport_view = transport_views[cell.local_id];
          const auto& mass = unit_cell_matrices[cell.local_id].intV_shapeI_shapeJ;
          const auto& nodes = discretization.GetCellNodeLocations(cell);

          const auto num_cell_nodes = transport_view.GetNumNodes();
          std::vector<std::vector<double>> node_values(num_cell_nodes);
          for (int j = 0; j < num_cell_nodes; ++j)
          {
            node_values[j] = volumetric_source->Evaluate(cell, nodes[j], num_groups, time);
            for (unsigned int g = 0; g < num_groups; ++g)
              OpenSnInvalidArgumentIf(
                not std::isfinite(node_values[j][g]),
                "ResponseEvaluator: A volumetric source value in group " + std::to_string(g) +
                  " (" + ValueStr(node_values[j][g]) + ") is not finite in cell " +
                  std::to_string(cell.global_id) + " at time " + ValueStr(time) + ".");
          }

          for (int i = 0; i < num_cell_nodes; ++i)
          {
            for (int j = 0; j < num_cell_nodes; ++j)
              for (unsigned int g = 0; g < num_groups; ++g)
                local_response +=
                  phi_dagger[transport_view.MapDOF(i, 0, g)] * mass(i, j) * node_values[j][g];
          }
        }
      }
    });

  // Report a physical response: curvilinear unit integrals omit the angular extent (2*pi in RZ).
  local_response *= IntegralMeasureScale(grid->GetCoordinateSystem());

  double local_data[] = {local_response, local_error ? 1.0 : 0.0};
  double global_data[] = {0.0, 0.0};
  mpi_comm.all_reduce(local_data, 2, global_data, mpi::op::sum<double>());
  if (global_data[1] > 0.0)
    ThrowLocalErrorOnEveryRank(local_error);
  return global_data[0];
}

std::vector<SurfaceResponse>
ResponseEvaluator::EvaluateSurfaceResponse(const std::string& fwd_data,
                                           const std::string& adj_data,
                                           const std::vector<std::string>& surfaces) const
{
  const auto GetSurfaceData = [this](const std::string& name) -> const SurfaceAngularFluxData&
  {
    const auto it = flux_data_.find(name);
    OpenSnInvalidArgumentIf(it == flux_data_.end(),
                            "ResponseEvaluator: No data named \"" + name + "\" exist.");
    OpenSnInvalidArgumentIf(it->second.surf_psi.surfaces.empty(),
                            "ResponseEvaluator: Data \"" + name +
                              "\" contain no surface angular fluxes.");
    return it->second.surf_psi;
  };
  const auto& fwd_surf_psi = GetSurfaceData(fwd_data);
  const auto& adj_surf_psi = GetSurfaceData(adj_data);

  auto surface_responses = ComputeSurfaceResponses(fwd_surf_psi, adj_surf_psi, surfaces, mpi_comm);
  for (const auto& surface_response : surface_responses)
    log.Log0Verbose1() << (surface_response.kind == SurfaceKind::INTERIOR ? "Interior surface "
                                                                          : "Boundary ")
                       << surface_response.name << ": outgoing " << surface_response.outgoing
                       << ", incoming " << surface_response.incoming << ", total "
                       << surface_response.Total();
  return surface_responses;
}

} // namespace opensn
