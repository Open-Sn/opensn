// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "test/unit/common/mesh_builders.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/source_functions/device_source_plan.h"
#include "framework/materials/multi_group_xs/multi_group_xs.h"
#include "framework/math/quadratures/angular/product_quadrature.h"
#include "framework/mesh/logical_volume/rpp_logical_volume.h"
#include "framework/runtime.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <string_view>
#include <utility>
#include <vector>

using namespace opensn;

namespace
{

bool
UseGPU()
{
  const auto* gpu = std::getenv("OPENSN_TEST_DEVICE_SOURCE_GPU"); // NOLINT(concurrency-mt-unsafe)
  return gpu and std::string_view(gpu) == "1";
}

enum class Fission
{
  NONE,
  /// chi nu_sigma_f with no precursors: a rank-one production matrix.
  PROMPT,
  /// (1/2, 1/4) for each production column.
  PROMPT_OVERFLOW_CHECK,
  /// A precursor family with the prompt spectrum: rank one, delayed part included.
  DELAYED_SAME_SPECTRUM,
  /// A precursor family with another spectrum: rank two, the dense path.
  DELAYED_OTHER_SPECTRUM
};

/**
 * Cross sections for `groups` groups and Legendre orders 0 and 1, all positive. The transfer
 * matrix has downscatter, one band of upscatter, and rows of different lengths, written with
 * decreasing source group so that the packed rows must be sorted.
 */
std::shared_ptr<MultiGroupXS>
MakeXS(unsigned int groups, unsigned int material, Fission fission)
{
  std::ostringstream out;
  out << "NUM_GROUPS " << groups << "\nNUM_MOMENTS 2\n";
  if (fission == Fission::DELAYED_SAME_SPECTRUM or fission == Fission::DELAYED_OTHER_SPECTRUM)
    out << "NUM_PRECURSORS 1\n";
  out << "SIGMA_T_BEGIN\n";
  for (unsigned int g = 0; g < groups; ++g)
    out << g << " " << 1.0 + 0.1 * g << "\n";
  out << "SIGMA_T_END\nTRANSFER_MOMENTS_BEGIN\n";
  for (auto gp = static_cast<int>(groups) - 1; gp >= 0; --gp)
    for (unsigned int g = 0; g < groups; ++g)
    {
      const auto from = static_cast<unsigned int>(gp);
      if (g >= from or g + 1 == from)
        out << "M_GFROM_GTO_VAL 0 " << from << " " << g << " "
            << 0.01 * (1 + (7 * g + 3 * from + material) % 5) << "\n";
      if (g == from or g == from + 1)
        out << "M_GFROM_GTO_VAL 1 " << from << " " << g << " "
            << 0.003 * (1 + (5 * g + from + material) % 3) << "\n";
    }
  out << "TRANSFER_MOMENTS_END\n";
  if (fission != Fission::NONE)
  {
    out << "SIGMA_F_BEGIN\n";
    for (unsigned int g = 0; g < groups; ++g)
      out << g << " "
          << (fission == Fission::PROMPT_OVERFLOW_CHECK ? 0.25 : 0.05 + 0.01 * ((g + material) % 4))
          << "\n";
    out << "SIGMA_F_END\n";
    const bool prompt = fission == Fission::PROMPT or fission == Fission::PROMPT_OVERFLOW_CHECK;
    const char* nu = prompt ? "NU" : "NU_PROMPT";
    out << nu << "_BEGIN\n";
    for (unsigned int g = 0; g < groups; ++g)
      out << g << " " << (fission == Fission::PROMPT_OVERFLOW_CHECK ? 3.0 : 2.4 + 0.05 * g) << "\n";
    out << nu << "_END\n";
    const char* chi = prompt ? "CHI" : "CHI_PROMPT";
    out << chi << "_BEGIN\n";
    for (unsigned int g = 0; g < groups; ++g)
      out << g << " " << 1.0 / (1.0 + g) << "\n";
    out << chi << "_END\n";
    if (fission == Fission::DELAYED_SAME_SPECTRUM or fission == Fission::DELAYED_OTHER_SPECTRUM)
    {
      out << "NU_DELAYED_BEGIN\n";
      for (unsigned int g = 0; g < groups; ++g)
        out << g << " " << 0.015 + 0.001 * g << "\n";
      out << "NU_DELAYED_END\n"
          << "PRECURSOR_DECAY_CONSTANTS_BEGIN\n0 0.08\nPRECURSOR_DECAY_CONSTANTS_END\n"
          << "PRECURSOR_FRACTIONAL_YIELDS_BEGIN\n0 1\nPRECURSOR_FRACTIONAL_YIELDS_END\n"
          << "CHI_DELAYED_BEGIN\n";
      for (unsigned int g = 0; g < groups; ++g)
        out << "G_PRECURSOR_VAL " << g << " 0 "
            << (fission == Fission::DELAYED_SAME_SPECTRUM ? 1.0 / (1.0 + g) : 1.0 + g) << "\n";
      out << "CHI_DELAYED_END\n";
    }
  }

  const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = std::filesystem::temp_directory_path() /
                    ("opensn_device_kernels_r" + std::to_string(mpi_comm.rank()) + "_m" +
                     std::to_string(material) + "_" + std::to_string(now) + ".xs");
  {
    std::ofstream file(path);
    file << out.str();
  }
  auto xs = std::make_shared<MultiGroupXS>(MultiGroupXS::LoadFromOpenSn(path.string()));
  std::filesystem::remove(path);
  return xs;
}

/**
 * A 3D box of 4 x 4 x 4 hexahedra with four materials in slabs along x, so the tiles of each
 * material are partial and differ in size. `groupsets` holds the first and last group of each
 * groupset. With `precursors`, every fissile material has a precursor family (the problem requires
 * it), one with the prompt spectrum and one with another spectrum. Without, the fissile materials
 * have prompt fission only.
 */
std::shared_ptr<DiscreteOrdinatesProblem>
MakeProblem(unsigned int groups,
            const std::vector<std::pair<int, int>>& groupsets,
            bool precursors = true,
            Fission prompt_fission = Fission::PROMPT)
{
  auto grid = BuildBoxMesh(1.0, 4, 0.0);
  grid->SetUniformBlockID(0);
  for (unsigned int block = 1; block < 4; ++block)
  {
    ParameterBlock slab;
    slab.AddParameter("xmin", 0.25 * block);
    slab.AddParameter("xmax", 1.0);
    slab.AddParameter("infy", true);
    slab.AddParameter("infz", true);
    grid->SetBlockIDFromLogicalVolume(*RPPLogicalVolume::Create(slab), block, true);
  }
  const std::shared_ptr<AngularQuadrature> quadrature =
    std::make_shared<GLCProductQuadrature3DXYZ>(2, 4, 1);

  ParameterBlock groupset_list("groupsets");
  groupset_list.ChangeToArray();
  for (const auto& [first, last] : groupsets)
  {
    ParameterBlock gs(std::to_string(groupset_list.GetNumParameters()));
    gs.AddParameter(ParameterBlock("groups_from_to", std::vector<int>{first, last}));
    gs.AddParameter("angular_quadrature", quadrature);
    gs.AddParameter("inner_linear_method", std::string("classic_richardson"));
    gs.AddParameter("l_abs_tol", 1.0e-10);
    gs.AddParameter("l_max_its", 10);
    groupset_list.AddParameter(gs);
  }

  ParameterBlock xs_map("xs_map");
  xs_map.ChangeToArray();
  const auto kinds =
    precursors
      ? std::vector<Fission>{Fission::DELAYED_SAME_SPECTRUM,
                             Fission::DELAYED_OTHER_SPECTRUM,
                             Fission::DELAYED_SAME_SPECTRUM,
                             Fission::NONE}
      : std::vector<Fission>{prompt_fission, Fission::NONE, prompt_fission, prompt_fission};
  for (unsigned int block = 0; block < 4; ++block)
  {
    ParameterBlock entry(std::to_string(block));
    entry.AddParameter(ParameterBlock("block_ids", std::vector<int>{static_cast<int>(block)}));
    entry.AddParameter("xs", MakeXS(groups, block, kinds[block]));
    xs_map.AddParameter(entry);
  }

  ParameterBlock params;
  params.AddParameter("use_gpus", UseGPU());
  if (UseGPU())
    params.AddParameter("sweep_type", std::string("CBC"));
  params.AddParameter("mesh", grid);
  params.AddParameter("num_groups", static_cast<int>(groups));
  params.AddParameter(groupset_list);
  params.AddParameter(xs_map);
  ParameterBlock options("options");
  options.AddParameter("use_source_moments", true);
  options.AddParameter("use_precursors", precursors);
  options.AddParameter("verbose_inner_iterations", false);
  options.AddParameter("verbose_outer_iterations", false);
  params.AddParameter(options);
  return DiscreteOrdinatesProblem::Create(params);
}

/// A positive value for each flux-moment entry, different for every node, moment and group.
double
FluxValue(std::uint64_t node, std::uint64_t moment, std::uint64_t group)
{
  return 1.0 + 0.5 * static_cast<double>((node * 7 + moment * 3 + group * 11) % 13) +
         0.25 * static_cast<double>(moment == 0);
}

/// Resets the device kernel selection when a test ends.
struct KernelSelection
{
  explicit KernelSelection(DeviceSourceKernel kernel) { SetDeviceSourceKernel(kernel); }
  KernelSelection(const KernelSelection&) = delete;
  KernelSelection& operator=(const KernelSelection&) = delete;
  ~KernelSelection() { SetDeviceSourceKernel(DeviceSourceKernel::AUTOMATIC); }
};

/**
 * Compares the device source of every groupset and source scope with the host source function,
 * for the row and the tiled kernels. All data are positive, so a sum of n terms has a relative
 * rounding error of at most n u. A row reads at most 2 G transfer and production entries plus the
 * fixed source; a factored production matrix adds at most 16 u. With G <= 8 the bound is
 * (2 * 8 + 4 + 16) u = 36 u; the test allows 64 u.
 */
void
CheckKernelsMatchHostSource(unsigned int groups,
                            const std::vector<std::pair<int, int>>& groupsets,
                            bool precursors)
{
  auto problem = MakeProblem(groups, groupsets, precursors);
  const auto& layout = problem->GetFluxMomentLayout();
  const auto nodes = layout.GetNumLocalNodes();
  const auto moments = layout.GetNumMoments();
  auto& phi = problem->GetPhiOldLocal();
  {
    auto values = phi.Data();
    for (std::uint64_t node = 0; node < nodes; ++node)
      for (unsigned int m = 0; m < moments; ++m)
        for (unsigned int g = 0; g < groups; ++g)
          values[layout.MapDOF(node, m, g)] = FluxValue(node, m, g);
  }
  std::vector<double> fixed(layout.GetNumLocalDOFs());
  for (std::uint64_t node = 0; node < nodes; ++node)
    for (unsigned int m = 0; m < moments; ++m)
      for (unsigned int g = 0; g < groups; ++g)
        fixed[layout.MapDOF(node, m, g)] = 0.125 * FluxValue(node + 1, m, g);
  problem->SetExtSrcMomentsFrom(fixed);

  const auto source = problem->GetActiveSetSourceFunction();
  const auto no_destination = [](bool)
  { return DiscreteOrdinatesProblem::DeviceSweepDestination{}; };
  const SourceFlags scopes[] = {APPLY_WGS_SCATTER_SOURCES,
                                APPLY_AGS_SCATTER_SOURCES,
                                APPLY_WGS_SCATTER_SOURCES | SUPPRESS_WG_SCATTER,
                                APPLY_WGS_FISSION_SOURCES | APPLY_AGS_FISSION_SOURCES,
                                APPLY_AGS_FISSION_SOURCES,
                                APPLY_FIXED_SOURCES | APPLY_WGS_SCATTER_SOURCES |
                                  APPLY_AGS_SCATTER_SOURCES | APPLY_WGS_FISSION_SOURCES |
                                  APPLY_AGS_FISSION_SOURCES};
  const auto tolerance = 64.0 * std::numeric_limits<double>::epsilon() / 2.0;
  GroupsetBlockedVector reference(layout.GetBlockSizes());
  for (const auto kernel : {DeviceSourceKernel::ROWS, DeviceSourceKernel::TILES})
  {
    const KernelSelection selection(kernel);
    for (const auto& groupset : problem->GetGroupsets())
      for (std::size_t scope_index = 0; scope_index < std::size(scopes); ++scope_index)
      {
        const auto scope = scopes[scope_index];
        const auto block = problem->GetFluxBlock(groupset);
        reference.Fill(0.0);
        source(groupset, reference.Blocks(), phi.ConstBlocks(), scope);
        problem->AssembleSourceForSweep(
          groupset, scope, source, false, false, no_destination, true, std::nullopt);
        problem->CopyDeviceSourceMomentsToHost(groupset);

        const auto actual = std::as_const(problem->GetQMomentsLocal()).Block(block);
        const auto expected = std::as_const(reference).Block(block);
        ASSERT_EQ(actual.size(), expected.size());
        std::size_t outside = 0;
        for (std::size_t i = 0; i < actual.size(); ++i)
          if (not(std::abs(actual[i] - expected[i]) <= tolerance * std::abs(expected[i])))
            ++outside;
        EXPECT_EQ(outside, 0U) << "groupset " << groupset.id << ", scope " << scope_index
                               << ", kernel " << static_cast<int>(kernel) << ", precursors "
                               << precursors;
        const bool scattering_across =
          (scope & APPLY_AGS_SCATTER_SOURCES) and groupset.GetNumGroups() != groups;
        const bool reads_flux =
          (scope & APPLY_WGS_SCATTER_SOURCES) or scattering_across or
          (scope & APPLY_WGS_FISSION_SOURCES) or
          ((scope & APPLY_AGS_FISSION_SOURCES) and groupset.GetNumGroups() != groups);
        if (reads_flux and nodes > 0)
          EXPECT_EQ(GetLastDeviceSourceKernel(), kernel);
      }
  }
}

} // namespace

TEST(DeviceSourceKernelsTest, RowsAndTilesMatchHostSourceWithTwoGroupsets)
{
  if (not UseGPU())
    GTEST_SKIP() << "Requires device sweeps";
  // Groupsets of width 2 and 3: neither divides a tile of a multiple of the warp.
  for (const bool precursors : {true, false})
    CheckKernelsMatchHostSource(5, {{0, 1}, {2, 4}}, precursors);
}

TEST(DeviceSourceKernelsTest, RowsAndTilesMatchHostSourceWithOneGroupset)
{
  if (not UseGPU())
    GTEST_SKIP() << "Requires device sweeps";
  for (const bool precursors : {true, false})
    CheckKernelsMatchHostSource(8, {{0, 7}}, precursors);
}

TEST(DeviceSourceKernelsTest, RowsAndTilesMatchHostSourceWithOneGroup)
{
  if (not UseGPU())
    GTEST_SKIP() << "Requires device sweeps";
  for (const bool precursors : {true, false})
    CheckKernelsMatchHostSource(1, {{0, 0}}, precursors);
}

// Each fissile material has F = [[1/2, 1/2], [1/4, 1/4]]. With the same P0 moment x in both
// groups, the row-wise products are x and x/2. Their factored shared sum has weights (1, 1)
// and overflows when x exceeds DBL_MAX/2. Both device kernels must recover the finite result.
TEST(DeviceSourceKernelsTest, FactoredFissionRecoversFiniteOutputAfterIntermediateOverflow)
{
  if (not UseGPU())
    GTEST_SKIP() << "Requires device sweeps";
  auto problem = MakeProblem(2, {{0, 1}}, false, Fission::PROMPT_OVERFLOW_CHECK);
  const auto& layout = problem->GetFluxMomentLayout();
  const auto nodes = layout.GetNumLocalNodes();
  const double x = 0.75 * std::numeric_limits<double>::max();
  auto& phi = problem->GetPhiOldLocal();
  {
    auto values = phi.Data();
    for (std::uint64_t node = 0; node < nodes; ++node)
      for (unsigned int g = 0; g < 2; ++g)
        values[layout.MapDOF(node, 0, g)] = x;
  }

  const auto source = problem->GetActiveSetSourceFunction();
  const auto no_destination = [](bool)
  { return DiscreteOrdinatesProblem::DeviceSweepDestination{}; };
  const auto& groupset = problem->GetGroupsets().front();
  GroupsetBlockedVector reference(layout.GetBlockSizes());
  reference.Fill(0.0);
  source(groupset, reference.Blocks(), phi.ConstBlocks(), APPLY_WGS_FISSION_SOURCES);
  const auto expected = std::as_const(reference).Data();
  for (const auto kernel : {DeviceSourceKernel::ROWS, DeviceSourceKernel::TILES})
  {
    const KernelSelection selection(kernel);
    problem->AssembleSourceForSweep(groupset,
                                    APPLY_WGS_FISSION_SOURCES,
                                    source,
                                    false,
                                    false,
                                    no_destination,
                                    true,
                                    std::nullopt);
    problem->CopyDeviceSourceMomentsToHost(groupset);
    const auto actual = std::as_const(problem->GetQMomentsLocal()).Data();
    if (nodes > 0)
      EXPECT_EQ(GetLastDeviceSourceKernel(), kernel);
    for (std::size_t i = 0; i < actual.size(); ++i)
      EXPECT_EQ(actual[i], expected[i]) << "kernel " << static_cast<int>(kernel) << ", entry " << i;
  }
}

// The device source sends a flux block or the fixed source only when the host content changed
// since the last send, and the result then still equals the host source. A write path that does
// not give a new token makes the device use stale values; builds without NDEBUG then also throw.
TEST(DeviceSourceKernelsTest, UnchangedFluxAndFixedSourceAreNotSentAgain)
{
  if (not UseGPU())
    GTEST_SKIP() << "Requires device sweeps";
  const unsigned int groups = 5;
  auto problem = MakeProblem(groups, {{0, 1}, {2, 4}});
  const auto& layout = problem->GetFluxMomentLayout();
  auto& phi = problem->GetPhiOldLocal();
  // Write the blocks only: the pad entries between blocks stay zero.
  for (std::size_t b = 0; b < phi.GetNumBlocks(); ++b)
  {
    const auto values = phi.Block(b);
    const auto offset = phi.GetBlockOffset(b);
    for (std::size_t i = 0; i < values.size(); ++i)
      values[i] = 1.0 + static_cast<double>((offset + i) % 17);
  }
  std::vector<double> fixed(layout.GetNumLocalDOFs());
  for (std::size_t i = 0; i < fixed.size(); ++i)
    fixed[i] = 0.5 + static_cast<double>(i % 5);
  problem->SetExtSrcMomentsFrom(fixed);

  const auto source = problem->GetActiveSetSourceFunction();
  const auto no_destination = [](bool)
  { return DiscreteOrdinatesProblem::DeviceSweepDestination{}; };
  const SourceFlags scope = APPLY_FIXED_SOURCES | APPLY_WGS_SCATTER_SOURCES |
                            APPLY_AGS_SCATTER_SOURCES | APPLY_WGS_FISSION_SOURCES |
                            APPLY_AGS_FISSION_SOURCES;
  const auto tolerance = 64.0 * std::numeric_limits<double>::epsilon() / 2.0;
  GroupsetBlockedVector reference(layout.GetBlockSizes());
  const auto bytes = [&](std::size_t block)
  { return static_cast<std::uint64_t>(layout.GetBlockSize(block) * sizeof(double)); };
  // Evaluates the source of groupset `k`, compares it with the host source, and returns the bytes
  // sent for the flux and the fixed source.
  const auto evaluate = [&](std::size_t k)
  {
    const auto& groupset = problem->GetGroupsets()[k];
    const auto block = problem->GetFluxBlock(groupset);
    ResetDeviceSourceUploads();
    problem->AssembleSourceForSweep(
      groupset, scope, source, false, false, no_destination, true, std::nullopt);
    const std::pair<std::uint64_t, std::uint64_t> sent{
      GetDeviceSourceUploadBytes(DeviceSourceUpload::FLUX),
      GetDeviceSourceUploadBytes(DeviceSourceUpload::FIXED)};
    problem->CopyDeviceSourceMomentsToHost(groupset);
    reference.Fill(0.0);
    source(groupset, reference.Blocks(), phi.ConstBlocks(), scope);
    const auto actual = std::as_const(problem->GetQMomentsLocal()).Block(block);
    const auto expected = std::as_const(reference).Block(block);
    std::size_t outside = 0;
    for (std::size_t i = 0; i < actual.size(); ++i)
      if (not(std::abs(actual[i] - expected[i]) <= tolerance * std::abs(expected[i])))
        ++outside;
    EXPECT_EQ(outside, 0U) << "groupset " << k;
    return sent;
  };
  using Sent = std::pair<std::uint64_t, std::uint64_t>;

  // The first evaluation sends both flux blocks and the fixed source of block 0.
  EXPECT_EQ(evaluate(0), Sent(bytes(0) + bytes(1), bytes(0)));
  // Nothing changed.
  EXPECT_EQ(evaluate(0), Sent(0, 0));
  // A write to flux block 1 sends block 1 only.
  phi.Block(1)[0] += 1.0;
  EXPECT_EQ(evaluate(0), Sent(bytes(1), 0));
  // A whole-vector write sends both blocks.
  phi.Scale(0.5);
  EXPECT_EQ(evaluate(0), Sent(bytes(0) + bytes(1), 0));
  // A change of the external source sends the fixed source only.
  problem->ScaleExtSrcMoments(2.0);
  EXPECT_EQ(evaluate(0), Sent(0, bytes(0)));
  // The other groupset reads another fixed source block.
  EXPECT_EQ(evaluate(1), Sent(0, bytes(1)));
  EXPECT_EQ(evaluate(1), Sent(0, 0));
  problem->SetExtSrcMomentsFrom(fixed);
  EXPECT_EQ(evaluate(1), Sent(0, bytes(1)));
  // A copy with CopyBlockFrom keeps the token: copying back the values that the device holds
  // sends nothing.
  GroupsetBlockedVector copy(layout.GetBlockSizes());
  copy.CopyBlockFrom(phi, 0);
  phi.Block(0)[0] += 1.0;
  phi.CopyBlockFrom(copy, 0);
  EXPECT_EQ(evaluate(1), Sent(0, 0));
  phi.Block(0)[0] += 1.0;
  EXPECT_EQ(evaluate(1), Sent(bytes(0), 0));
}
