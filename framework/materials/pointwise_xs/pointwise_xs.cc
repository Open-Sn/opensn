// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "framework/materials/pointwise_xs/pointwise_xs.h"
#include "framework/runtime.h"
#include "framework/logging/log.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>

namespace opensn
{

namespace
{

/// An offset into a buffer, as an iterator difference.
constexpr std::ptrdiff_t
Diff(const std::size_t offset)
{
  return static_cast<std::ptrdiff_t>(offset);
}

constexpr std::size_t
Index(const XSSlot slot)
{
  return static_cast<std::size_t>(slot);
}

/// The data slots that Scale multiplies.
constexpr std::array<XSSlot, 8> SCALED_SLOTS = {XSSlot::SIGMA_T,
                                                XSSlot::SIGMA_A,
                                                XSSlot::ENERGY_DEPOSITION,
                                                XSSlot::STOPPING_POWER,
                                                XSSlot::SIGMA_F,
                                                XSSlot::NU_SIGMA_F,
                                                XSSlot::NU_PROMPT_SIGMA_F,
                                                XSSlot::NU_DELAYED_SIGMA_F};

/// The derived slots that ComputeDiffusionParameters fills.
constexpr std::array<XSSlot, 6> DERIVED_SLOTS = {XSSlot::SIGMA_TR,
                                                 XSSlot::DIFFUSION_COEFF,
                                                 XSSlot::ADJOINT_SIGMA_TR,
                                                 XSSlot::ADJOINT_DIFFUSION_COEFF,
                                                 XSSlot::SIGMA_R,
                                                 XSSlot::SIGMA_S_GTOG};

void
CheckGroupSize(const std::vector<double>& values,
               const std::size_t num_groups,
               const std::string& name)
{
  if (not values.empty() and values.size() != num_groups)
    throw std::invalid_argument("PointwiseXS: " + name + " has " + std::to_string(values.size()) +
                                " values; expected one per group (" + std::to_string(num_groups) +
                                ").");
}

/**
 * Scatters the values of a transfer block stored with `patterns` into the storage order of
 * `targets`, with 0 for the entries that `patterns` does not have. Both blocks hold the moments one
 * after the other.
 */
std::vector<double>
ScatterTransferValues(const double* values,
                      const std::vector<std::shared_ptr<const SparsityPattern>>& patterns,
                      const std::vector<std::shared_ptr<const SparsityPattern>>& targets)
{
  std::size_t total = 0;
  for (const auto& target : targets)
    total += target->GetNNZ();

  std::vector<double> result(total, 0.0);
  std::size_t out_offset = 0;
  for (std::size_t ell = 0; ell < targets.size(); ++ell)
  {
    const auto& pattern = *patterns[ell];
    const auto& target = *targets[ell];
    const auto& cols = pattern.GetColIndices();
    for (std::size_t i = 0; i < pattern.GetNumRows(); ++i)
      for (std::size_t k = pattern.RowBegin(i); k < pattern.RowBegin(i) + pattern.RowSize(i); ++k)
        result[out_offset + target.Find(i, cols[k])] = values[k];
    values += pattern.GetNNZ();
    out_offset += target.GetNNZ();
  }
  return result;
}

} // namespace

PointwiseXS::PointwiseXS(XSData data) : MultiGroupXS(std::move(data.properties))
{
  auto& properties = MutableProperties();
  const std::size_t G = properties.num_groups;
  properties.adjoint = false;
  properties.diffusion_initialized = false;
  properties.custom_xs_names.clear();
  for (const auto& [name, values] : data.custom_xs)
    properties.custom_xs_names.push_back(name);

  // Validate the sizes
  if (G > 0 and data.sigma_t.size() != G)
    throw std::invalid_argument("PointwiseXS: the total cross section has " +
                                std::to_string(data.sigma_t.size()) +
                                " values; expected one per group (" + std::to_string(G) + ").");
  CheckGroupSize(data.sigma_a, G, "the absorption cross section");
  CheckGroupSize(data.inv_velocity, G, "the inverse velocity");
  CheckGroupSize(data.energy_deposition, G, "the energy deposition cross section");
  CheckGroupSize(data.stopping_power, G, "the stopping power");
  CheckGroupSize(data.sigma_f, G, "the fission cross section");
  CheckGroupSize(data.nu_sigma_f, G, "the fission production cross section");
  CheckGroupSize(data.chi, G, "the fission spectrum");
  CheckGroupSize(data.nu_prompt_sigma_f, G, "the prompt fission production cross section");
  CheckGroupSize(data.nu_delayed_sigma_f, G, "the delayed fission production cross section");
  for (const auto& [name, values] : data.custom_xs)
    if (values.size() != G)
      throw std::invalid_argument("PointwiseXS: custom cross section \"" + name + "\" has " +
                                  std::to_string(values.size()) +
                                  " values; expected one per group (" + std::to_string(G) + ").");
  if (not data.production_matrix.empty() and
      (data.production_matrix.size() != G or
       std::any_of(data.production_matrix.begin(),
                   data.production_matrix.end(),
                   [G](const std::vector<double>& row) { return row.size() != G; })))
    throw std::invalid_argument("PointwiseXS: the production matrix must have " +
                                std::to_string(G) + " x " + std::to_string(G) + " entries.");
  for (std::size_t ell = 0; ell < data.transfer_matrices.size(); ++ell)
  {
    const auto& matrix = data.transfer_matrices[ell];
    if (matrix.GetNumRows() != G or matrix.GetNumCols() != G)
      throw std::invalid_argument("PointwiseXS: transfer matrix " + std::to_string(ell) + " is " +
                                  std::to_string(matrix.GetNumRows()) + " x " +
                                  std::to_string(matrix.GetNumCols()) + "; expected " +
                                  std::to_string(G) + " x " + std::to_string(G) + ".");
  }

  if (G > 0 and data.sigma_a.empty())
    ComputeAbsorption(data, G);

  // Layout
  layout_.num_groups = G;
  const auto set_slot = [&](const XSSlot slot, const std::vector<double>& values)
  { layout_.present[Index(slot)] = not values.empty(); };
  set_slot(XSSlot::SIGMA_T, data.sigma_t);
  set_slot(XSSlot::SIGMA_A, data.sigma_a);
  set_slot(XSSlot::INV_VELOCITY, data.inv_velocity);
  set_slot(XSSlot::ENERGY_DEPOSITION, data.energy_deposition);
  set_slot(XSSlot::STOPPING_POWER, data.stopping_power);
  set_slot(XSSlot::SIGMA_F, data.sigma_f);
  set_slot(XSSlot::NU_SIGMA_F, data.nu_sigma_f);
  set_slot(XSSlot::CHI, data.chi);
  set_slot(XSSlot::NU_PROMPT_SIGMA_F, data.nu_prompt_sigma_f);
  set_slot(XSSlot::NU_DELAYED_SIGMA_F, data.nu_delayed_sigma_f);
  layout_.num_custom_xs = data.custom_xs.size();
  layout_.production_offset = (NUM_XS_SLOTS + layout_.num_custom_xs) * G;
  layout_.production_size = data.production_matrix.empty() ? 0 : G * G;
  layout_.transfer_offset = layout_.production_offset + layout_.production_size;

  patterns_.clear();
  patterns_.reserve(data.transfer_matrices.size());
  layout_.moment_offsets.assign(1, 0);
  for (const auto& matrix : data.transfer_matrices)
  {
    patterns_.push_back(std::make_shared<const SparsityPattern>(G, G, matrix.rowI_indices));
    layout_.moment_offsets.push_back(layout_.moment_offsets.back() + patterns_.back()->GetNNZ());
  }
  layout_.forward_size = layout_.transfer_offset + layout_.GetTransferSize();
  layout_.size = layout_.forward_size;

  // Pack
  data_.assign(layout_.size, 0.0);
  const auto pack = [&](const XSSlot slot, const std::vector<double>& values)
  { std::copy(values.begin(), values.end(), data_.begin() + Diff(layout_.SlotOffset(slot))); };
  pack(XSSlot::SIGMA_T, data.sigma_t);
  pack(XSSlot::SIGMA_A, data.sigma_a);
  pack(XSSlot::INV_VELOCITY, data.inv_velocity);
  pack(XSSlot::ENERGY_DEPOSITION, data.energy_deposition);
  pack(XSSlot::STOPPING_POWER, data.stopping_power);
  pack(XSSlot::SIGMA_F, data.sigma_f);
  pack(XSSlot::NU_SIGMA_F, data.nu_sigma_f);
  pack(XSSlot::CHI, data.chi);
  pack(XSSlot::NU_PROMPT_SIGMA_F, data.nu_prompt_sigma_f);
  pack(XSSlot::NU_DELAYED_SIGMA_F, data.nu_delayed_sigma_f);
  std::size_t k = 0;
  for (const auto& [name, values] : data.custom_xs)
    std::copy(values.begin(), values.end(), data_.begin() + Diff(layout_.CustomOffset(k++)));
  for (std::size_t g = 0; g < data.production_matrix.size(); ++g)
    std::copy(data.production_matrix[g].begin(),
              data.production_matrix[g].end(),
              data_.begin() + Diff(layout_.production_offset + g * G));
  auto out = data_.begin() + Diff(layout_.transfer_offset);
  for (const auto& matrix : data.transfer_matrices)
    for (std::size_t g = 0; g < G; ++g)
      out = std::copy(matrix.rowI_values[g].begin(), matrix.rowI_values[g].end(), out);

  precursors_ = std::move(data.precursors);

  ComputeDiffusionParameters();
}

void
PointwiseXS::ComputeAbsorption(XSData& data, const std::size_t num_groups)
{
  auto& sigma_a = data.sigma_a;
  const auto& sigma_t = data.sigma_t;
  sigma_a.assign(num_groups, 0.0);

  // Compute for a pure absorber
  if (data.transfer_matrices.empty())
  {
    for (std::size_t g = 0; g < num_groups; ++g)
      sigma_a[g] = sigma_t[g];
  }

  // Estimate from a transfer matrix
  else
  {
    log.Log0Warning() << "Estimating absorption from the transfer matrices";

    const auto& S0 = data.transfer_matrices.front();
    for (std::size_t g = 0; g < num_groups; ++g)
    {
      // Estimate the scattering cross section
      double sigma_s = 0.0;
      for (std::size_t row = 0; row < S0.GetNumRows(); ++row)
      {
        const auto& cols = S0.rowI_indices[row];
        const auto& vals = S0.rowI_values[row];
        for (std::size_t t = 0; t < cols.size(); ++t)
        {
          if (cols[t] == g)
          {
            sigma_s += vals[t];
            break;
          }
        }
      }
      sigma_a[g] = sigma_t[g] - sigma_s;

      // TODO: Should negative absorption be allowed?
      if (sigma_a[g] < 0.0)
        log.Log0Warning() << "Negative absorption cross section encountered in group " << g
                          << " when estimating from the transfer matrices";
    } // for g
  } // if scattering present
}

void
PointwiseXS::ComputeDiffusionParameters()
{
  const std::size_t num_groups = layout_.num_groups;
  for (const auto slot : DERIVED_SLOTS)
    layout_.present[Index(slot)] = num_groups > 0;

  const double* sigma_t = data_.data() + layout_.SlotOffset(XSSlot::SIGMA_T);
  double* sigma_tr = data_.data() + layout_.SlotOffset(XSSlot::SIGMA_TR);
  double* diffusion_coeff = data_.data() + layout_.SlotOffset(XSSlot::DIFFUSION_COEFF);
  double* adjoint_sigma_tr = data_.data() + layout_.SlotOffset(XSSlot::ADJOINT_SIGMA_TR);
  double* adjoint_diffusion_coeff =
    data_.data() + layout_.SlotOffset(XSSlot::ADJOINT_DIFFUSION_COEFF);
  double* sigma_r = data_.data() + layout_.SlotOffset(XSSlot::SIGMA_R);
  double* sigma_s_gtog = data_.data() + layout_.SlotOffset(XSSlot::SIGMA_S_GTOG);
  std::fill_n(sigma_s_gtog, num_groups, 0.0);

  // The transport correction subtracts the P1 scattering out of a group: sum_g' S1[g'][g] in
  // forward mode, and sum_g' S1[g][g'] (the out-scatter of the transposed matrix) in adjoint mode.
  // The forward data warn, and the adjoint data, used only by adjoint problems, log at verbosity 1.
  // Qualified: this runs in the constructor.
  const auto S = PointwiseXS::TransferMatrices(false);
  const bool has_p1_scattering = S.size() > 1;
  std::vector<double> sigma_1_forward(num_groups, 0.0);
  std::vector<double> sigma_1_adjoint(num_groups, 0.0);
  if (has_p1_scattering)
  {
    const auto S1 = S[1];
    for (std::size_t g = 0; g < num_groups; ++g)
      for (const auto& [row, col, value] : S1.Row(g))
      {
        sigma_1_forward[col] += value;
        sigma_1_adjoint[row] += value;
      }
  }

  const auto compute_transport =
    [&](std::size_t g, double sigma_1, const bool adjoint, double& sigma_tr_g, double& diffusion)
  {
    const auto level = adjoint ? Logger::LOG_0VERBOSE_1 : Logger::LOG_0WARNING;
    const std::string mode = adjoint ? "adjoint " : "";
    if (has_p1_scattering and sigma_1 >= sigma_t[g])
    {
      log.Log(level) << "Non-positive " << mode << "transport cross section found for group " << g
                     << " (sigma_t = " << sigma_t[g] << ", sigma_1 = " << sigma_1
                     << "). Setting sigma_1 = 0.0 and sigma_tr = sigma_t for this group.";
      sigma_1 = 0.0;
    }
    sigma_tr_g = sigma_t[g] - sigma_1;

    // Cap the diffusion coefficient for when the transport cross section is near zero
    if (std::fabs(sigma_tr_g) < TRANSPORT_XS_TOLERANCE)
    {
      log.Log(level) << "Transport cross section near zero for group " << g << " (" << mode
                     << "sigma_tr = " << sigma_tr_g << ", sigma_tr_min = " << TRANSPORT_XS_TOLERANCE
                     << "). Setting the " << mode << "diffusion coefficient to "
                     << MAX_DIFFUSION_COEFFICIENT << " for this group.";
      diffusion = MAX_DIFFUSION_COEFFICIENT;
    }
    else
      diffusion = 1.0 / 3.0 / sigma_tr_g;
  };

  // Perform computations group-wise
  for (std::size_t g = 0; g < num_groups; ++g)
  {
    compute_transport(g, sigma_1_forward[g], false, sigma_tr[g], diffusion_coeff[g]);
    compute_transport(g, sigma_1_adjoint[g], true, adjoint_sigma_tr[g], adjoint_diffusion_coeff[g]);

    // Determine within group scattering
    if (not S.empty())
    {
      const auto S0 = S[0];
      const auto cols = S0.RowIndices(g);
      const auto vals = S0.RowValues(g);
      for (std::size_t t = 0; t < cols.size(); ++t)
      {
        if (cols[t] == g)
        {
          sigma_s_gtog[g] = vals[t];
          break;
        }
      }
    }

    // Compute removal cross section
    sigma_r[g] = std::max(0.0, sigma_t[g] - sigma_s_gtog[g]);
  } // for g

  MutableProperties().diffusion_initialized = true;
}

void
PointwiseXS::BuildTransposes()
{
  const std::size_t G = layout_.num_groups;
  data_.resize(layout_.forward_size);

  // Transpose the production matrix
  layout_.transposed_production_offset = data_.size();
  if (layout_.production_size > 0)
  {
    data_.resize(data_.size() + layout_.production_size);
    const double* F = data_.data() + layout_.production_offset;
    double* Ft = data_.data() + layout_.transposed_production_offset;
    for (std::size_t g = 0; g < G; ++g)
      for (std::size_t gp = 0; gp < G; ++gp)
        Ft[g * G + gp] = F[gp * G + g];
  }

  // Transpose the transfer matrices
  layout_.transposed_transfer_offset = data_.size();
  data_.resize(data_.size() + layout_.GetTransferSize());
  transposed_patterns_.clear();
  transposed_patterns_.reserve(patterns_.size());
  std::vector<std::size_t> permutation;
  for (std::size_t ell = 0; ell < patterns_.size(); ++ell)
  {
    transposed_patterns_.push_back(
      std::make_shared<const SparsityPattern>(patterns_[ell]->Transpose(&permutation)));
    const double* values = data_.data() + layout_.transfer_offset + layout_.moment_offsets[ell];
    double* transposed =
      data_.data() + layout_.transposed_transfer_offset + layout_.moment_offsets[ell];
    for (std::size_t k = 0; k < permutation.size(); ++k)
      transposed[k] = values[permutation[k]];
  }

  layout_.has_transposes = true;
  layout_.size = data_.size();
}

void
PointwiseXS::EnsureTransposes()
{
  if (not layout_.has_transposes)
    BuildTransposes();
}

XSSpan<double>
PointwiseXS::Get1D(const XSSlot slot) const
{
  const auto size = layout_.SlotSize(slot);
  if (size == 0)
    return {};
  return {data_.data() + layout_.SlotOffset(slot), size};
}

XSSpan<double>
PointwiseXS::CustomXS(const std::size_t k) const
{
  return {data_.data() + layout_.CustomOffset(k), layout_.num_groups};
}

TransferMatricesView
PointwiseXS::TransferMatrices(const bool adjoint) const
{
  if (adjoint and not layout_.has_transposes)
    return {};
  const auto& patterns = adjoint ? transposed_patterns_ : patterns_;
  const auto offset = adjoint ? layout_.transposed_transfer_offset : layout_.transfer_offset;
  return {patterns.data(), layout_.moment_offsets.data(), patterns.size(), data_.data() + offset};
}

DenseMatrixView
PointwiseXS::ProductionMatrix(const bool adjoint) const
{
  if (layout_.production_size == 0 or (adjoint and not layout_.has_transposes))
    return {};
  const auto offset = adjoint ? layout_.transposed_production_offset : layout_.production_offset;
  return {data_.data() + offset, layout_.num_groups, layout_.num_groups};
}

void
PointwiseXS::Scale(const double factor)
{
  if (base_data_.empty())
    base_data_.assign(data_.begin(),
                      data_.begin() + static_cast<std::ptrdiff_t>(layout_.forward_size));

  const auto scale_range = [&](const std::size_t offset, const std::size_t size)
  {
    for (std::size_t i = offset; i < offset + size; ++i)
      data_[i] = base_data_[i] * factor;
  };

  for (const auto slot : SCALED_SLOTS)
    scale_range(layout_.SlotOffset(slot), layout_.SlotSize(slot));
  scale_range(layout_.CustomOffset(0), layout_.num_custom_xs * layout_.num_groups);
  scale_range(layout_.production_offset, layout_.production_size);
  scale_range(layout_.transfer_offset, layout_.GetTransferSize());

  if (layout_.has_transposes)
    BuildTransposes();

  ComputeDiffusionParameters();
}

void
PointwiseXS::ReplaceContents(PointwiseXS&& other)
{
  const bool adjoint = GetAdjointMode();
  const bool transposes_initialized = layout_.has_transposes;
  *this = std::move(other);
  MutableProperties().adjoint = adjoint;
  if (transposes_initialized)
    BuildTransposes();
}

void
PointwiseXS::ExtendTransferSparsity(
  const std::vector<std::shared_ptr<const SparsityPattern>>& target)
{
  if (target.size() != patterns_.size())
    throw std::invalid_argument(
      "PointwiseXS::ExtendTransferSparsity: " + std::to_string(target.size()) +
      " patterns given for " + std::to_string(patterns_.size()) + " transfer moments.");
  bool changed = false;
  for (std::size_t ell = 0; ell < target.size(); ++ell)
  {
    if (not target[ell])
      throw std::invalid_argument("PointwiseXS::ExtendTransferSparsity: the pattern of moment " +
                                  std::to_string(ell) + " is null.");
    if (not target[ell]->Contains(*patterns_[ell]))
      throw std::invalid_argument("PointwiseXS::ExtendTransferSparsity: the pattern of moment " +
                                  std::to_string(ell) +
                                  " does not contain the current transfer-matrix pattern.");
    changed = changed or * target[ell] != *patterns_[ell];
  }

  if (not changed)
  {
    patterns_ = target;
    return;
  }

  const auto extend = [&](std::vector<double>& buffer)
  {
    auto values = ScatterTransferValues(buffer.data() + layout_.transfer_offset, patterns_, target);
    buffer.resize(layout_.transfer_offset);
    buffer.insert(buffer.end(), values.begin(), values.end());
  };
  const bool had_transposes = layout_.has_transposes;
  extend(data_);
  if (not base_data_.empty())
    extend(base_data_);

  patterns_ = target;
  layout_.moment_offsets.assign(1, 0);
  for (const auto& pattern : patterns_)
    layout_.moment_offsets.push_back(layout_.moment_offsets.back() + pattern->GetNNZ());
  layout_.forward_size = layout_.transfer_offset + layout_.GetTransferSize();
  layout_.size = data_.size();
  layout_.has_transposes = false;
  layout_.transposed_production_offset = 0;
  layout_.transposed_transfer_offset = 0;
  transposed_patterns_.clear();
  if (had_transposes)
    BuildTransposes();
}

PointwiseXS
PointwiseXS::CreateSimpleOneGroup(double sigma_t, double c, double velocity)
{
  XSData data;
  data.properties.num_groups = 1;
  data.sigma_t.assign(1, sigma_t);
  data.sigma_a.assign(1, sigma_t * (1.0 - c));
  data.transfer_matrices.emplace_back(1, 1);
  data.transfer_matrices.back().SetDiagonal(std::vector<double>(1, sigma_t * c));

  if (velocity > 0.0)
    data.inv_velocity.assign(1, 1.0 / velocity);

  return PointwiseXS(std::move(data));
}

PointwiseXS
PointwiseXS::Combine(
  const std::vector<std::pair<std::shared_ptr<MultiGroupXS>, double>>& combinations)
{
  XSData mgxs;
  auto& properties = mgxs.properties;

  // Pickup all xs and make sure they are valid
  std::vector<std::shared_ptr<MultiGroupXS>> xsecs;
  xsecs.reserve(combinations.size());

  unsigned int n_grps = 0;
  unsigned int n_precs = 0;
  double Nf_total = 0.0; // Total density of fissile materials

  // Loop over cross sections
  for (const auto& combo : combinations)
  {
    // Get the cross section
    auto xs = combo.first;
    xsecs.push_back(xs);

    // Increment densities
    if (xs->IsFissionable())
    {
      properties.is_fissionable = true;
      Nf_total += combo.second;
    }

    // Define and check number of groups
    if (xsecs.size() == 1)
    {
      n_grps = xs->GetNumGroups();
      properties.num_groups = n_grps;
    }
    OpenSnLogicalErrorIf(xs->GetNumGroups() != n_grps,
                         "All cross sections being combined must have the same group structure.");

    // Inputs may omit energy bounds, but all supplied bounds must match per group.
    const auto& xs_properties = xs->GetProperties();
    if (xs->HasEnergyGroupBounds())
    {
      const bool combined_has_bounds =
        properties.e_bounds.size() == static_cast<size_t>(n_grps) + 1;
      if (not combined_has_bounds)
      {
        properties.e_bounds = xs_properties.e_bounds;
        properties.e_upper_bounds = xs_properties.e_upper_bounds;
      }
      else
        for (unsigned int g = 0; g < n_grps; ++g)
        {
          const std::pair<double, double> combined_bounds = {properties.e_upper_bounds.empty()
                                                               ? properties.e_bounds[g]
                                                               : properties.e_upper_bounds[g],
                                                             properties.e_bounds[g + 1]};
          OpenSnLogicalErrorIf(
            not EnergyGroupBoundsMatch(xs->GetEnergyGroupBounds(g), combined_bounds),
            "All cross sections being combined must have the same group energy bounds.");
        }
    }

    const auto& input_types = xs_properties.particle_types;
    if (input_types.size() == n_grps)
    {
      if (properties.particle_types.empty())
        properties.particle_types = input_types;
      else
        for (unsigned int g = 0; g < n_grps; ++g)
        {
          const auto input_type = input_types[g];
          auto& combined_type = properties.particle_types[g];
          OpenSnLogicalErrorIf(input_type != ParticleType::UNKNOWN and
                                 combined_type != ParticleType::UNKNOWN and
                                 input_type != combined_type,
                               "All cross sections being combined must have compatible particle "
                               "species.");
          if (combined_type == ParticleType::UNKNOWN)
            combined_type = input_type;
        }
    }

    // Increment number of precursors
    if (xs->IsFissionable())
      n_precs += xs->GetPrecursors().size();
  } // for cross section

  // Check that the fissile and precursor densities are greater than
  // machine precision. If this condition is not met, the material is assumed
  // to be either not fissile, have zero precursors, or both.
  if (Nf_total < 1.0e-12)
  {
    properties.is_fissionable = false;
    n_precs = 0;
  }

  // Check to ensure that all fissionable cross sections contain either
  // prompt/delayed fission data or total fission data
  if (n_precs > 0)
    for (const auto& xs : xsecs)
      OpenSnLogicalErrorIf(xs->IsFissionable() and xs->GetPrecursors().empty(),
                           "If precursors are specified, all fissionable cross sections must "
                           "specify precursors.");

  // Initialize the data
  properties.scattering_order = 0;
  properties.num_precursors = n_precs;
  for (const auto& xs : xsecs)
    properties.scattering_order = std::max(properties.scattering_order, xs->GetScatteringOrder());

  // Init mandatory cross sections
  mgxs.sigma_t.assign(n_grps, 0.0);
  mgxs.sigma_a.assign(n_grps, 0.0);
  std::map<std::string, std::vector<double>> combined_custom_xs;
  mgxs.energy_deposition.assign(n_grps, 0.0);
  mgxs.stopping_power.assign(n_grps, 0.0);
  bool has_energy_deposition = false;
  bool has_stopping_power = false;

  // Init transfer matrices only if at least one exists. The forward data are combined, whatever
  // mode the inputs are in.
  if (std::any_of(xsecs.begin(),
                  xsecs.end(),
                  [](const std::shared_ptr<MultiGroupXS>& x)
                  { return not x->GetTransferMatrices(false).empty(); }))
    mgxs.transfer_matrices.assign(properties.scattering_order + 1, SparseMatrix(n_grps, n_grps));

  // Init fission data
  if (properties.is_fissionable)
  {
    mgxs.sigma_f.assign(n_grps, 0.0);
    mgxs.chi.assign(n_grps, 0.0);
    mgxs.nu_sigma_f.assign(n_grps, 0.0);
    mgxs.production_matrix.assign(n_grps, std::vector<double>(n_grps, 0.0));

    // Init prompt/delayed fission data
    if (n_precs > 0)
    {
      mgxs.nu_prompt_sigma_f.assign(n_grps, 0.0);
      mgxs.nu_delayed_sigma_f.assign(n_grps, 0.0);
      mgxs.precursors.resize(n_precs);
    }
  }

  // Combine the data
  unsigned int precursor_count = 0;
  for (size_t x = 0; x < xsecs.size(); ++x)
  {
    const auto& xs = xsecs[x];
    const double density = combinations[x].second;

    // Fraction of fissile density
    const auto ff_i = xs->IsFissionable() ? density / Nf_total : 0.0;

    // Combine cross sections
    const auto sig_t = xs->GetSigmaTotal();
    const auto sig_a = xs->GetSigmaAbsorption();
    const auto chi = xs->GetChi();
    const auto sig_f = xs->GetSigmaFission();
    const auto nu_sig_f = xs->GetNuSigmaF();
    const auto nu_p_sig_f = xs->GetNuPromptSigmaF();
    const auto nu_d_sig_f = xs->GetNuDelayedSigmaF();
    const auto energy_deposition = xs->GetEnergyDeposition();
    const auto stopping_power = xs->GetStoppingPower();
    const auto F = xs->GetProductionMatrix(false);
    const auto custom_xs_names = xs->GetCustomXSNames();
    std::vector<XSSpan<double>> custom_xs;
    custom_xs.reserve(custom_xs_names.size());
    for (const auto& xs_name : custom_xs_names)
      custom_xs.push_back(xs->GetCustomXS(xs_name));

    // Here, raw cross sections are scaled by densities and spectra by
    // fractional densities. The latter is done to preserve a unit spectra.
    for (unsigned int g = 0; g < n_grps; ++g)
    {
      mgxs.sigma_t[g] += density * sig_t[g];
      mgxs.sigma_a[g] += density * sig_a[g];
      for (size_t k = 0; k < custom_xs_names.size(); ++k)
      {
        auto& combined_xs = combined_custom_xs[custom_xs_names[k]];
        if (combined_xs.empty())
          combined_xs.assign(n_grps, 0.0);
        combined_xs[g] += density * custom_xs[k][g];
      }
      if (not energy_deposition.empty())
      {
        has_energy_deposition = true;
        mgxs.energy_deposition[g] += density * energy_deposition[g];
      }
      if (not stopping_power.empty())
      {
        has_stopping_power = true;
        mgxs.stopping_power[g] += density * stopping_power[g];
      }

      if (xs->IsFissionable())
      {
        mgxs.sigma_f[g] += density * sig_f[g];
        if (not chi.empty())
          mgxs.chi[g] += ff_i * chi[g];
        mgxs.nu_sigma_f[g] += density * nu_sig_f[g];
        for (unsigned int gp = 0; gp < n_grps; ++gp)
          mgxs.production_matrix[g][gp] += density * F(g, gp);

        if (n_precs > 0)
        {
          mgxs.nu_prompt_sigma_f[g] += density * nu_p_sig_f[g];
          mgxs.nu_delayed_sigma_f[g] += density * nu_d_sig_f[g];
        }
      }
    } // for g

    // Combine precursor data
    // Here, all precursors across all materials are stored. The decay constants and delayed
    // spectrum are what they are, however, some special treatment must be given to the yields.
    // Because the yield dictates what fraction of delayed neutrons are produced from a
    // given family, the sum over all families must yield unity. To achieve this end, all
    // precursor yields must be scaled based on the fraction of the total density of materials
    // with precursors they make up.

    const auto precursors = xs->GetPrecursors();
    if (properties.is_fissionable and xs->IsFissionable() and not precursors.empty())
    {
      for (unsigned int j = 0; j < precursors.size(); ++j)
      {
        auto count = precursor_count + j;
        const auto& precursor = precursors[j];
        mgxs.precursors[count].decay_constant = precursor.decay_constant;
        mgxs.precursors[count].fractional_yield = precursor.fractional_yield * ff_i;
        mgxs.precursors[count].emission_spectrum = precursor.emission_spectrum;
      } // for j

      precursor_count += precursors.size();
    }

    // Set inverse velocity data
    const auto inv_velocity = xs->GetInverseVelocity();
    if (x == 0 and not inv_velocity.empty())
      mgxs.inv_velocity = inv_velocity.ToVector();
    if (not mgxs.inv_velocity.empty())
      OpenSnLogicalErrorIf(
        inv_velocity != mgxs.inv_velocity,
        "All cross sections being combined must have the same group-wise velocities.");

    // Combine transfer matrices

    // This step is somewhat tricky. The cross sections aren't guaranteed
    // to have the same sparsity patterns and therefore simply adding them
    // together has to take the sparse matrix's protection mechanisms into
    // account.

    const auto transfer_matrices = xs->GetTransferMatrices(false);
    if (not transfer_matrices.empty())
    {
      for (unsigned int m = 0; m < xs->GetScatteringOrder() + 1; ++m)
      {
        auto& Sm = mgxs.transfer_matrices[m];
        const auto Sm_other = transfer_matrices.at(m);
        for (unsigned int g = 0; g < n_grps; ++g)
        {
          const auto cols = Sm_other.RowIndices(g);
          const auto vals = Sm_other.RowValues(g);
          for (size_t t = 0; t < cols.size(); ++t)
            Sm.InsertAdd(g, cols[t], density * vals[t]);
        }
      }
    }
  } // for cross sections

  mgxs.custom_xs = std::move(combined_custom_xs);
  if (not has_energy_deposition)
    mgxs.energy_deposition.clear();
  if (not has_stopping_power)
    mgxs.stopping_power.clear();

  return PointwiseXS(std::move(mgxs));
}

} // namespace opensn
