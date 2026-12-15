// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/simd/simd.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

#ifdef __has_feature
#if __has_feature(undefined_behavior_sanitizer)
// Clang 17 cannot unroll the local solve loops once UBSan instruments them and reports the
// failed pragma. The hint has no value in an instrumented build, so drop it under UBSan.
#define PRAGMA_UNROLL
#endif
#endif

#ifdef PRAGMA_UNROLL
#elif __clang__ || __INTEL_COMPILER
#define PRAGMA_UNROLL _Pragma("unroll")
#elif __GNUC__
#define PRAGMA_UNROLL _Pragma("GCC unroll 8")
#else
#define PRAGMA_UNROLL
#endif

namespace opensn
{

inline size_t
ComputeGroupBlockSize(size_t gs_size)
{
  if (gs_size <= Simd::size)
    return gs_size;

  size_t target = 0;
  if (gs_size >= 16 * Simd::size)
    target = 4 * Simd::size;
  else if (gs_size >= 4 * Simd::size)
    target = 2 * Simd::size;
  else
    target = 1 * Simd::size;

  target = std::min(target, gs_size);
  if (target >= Simd::size)
    target = (target / Simd::size) * Simd::size;
  return target;
}

namespace detail
{

/**
 * Invoke the fixed host sweep specialization for a cell node count.
 *
 * Uniform meshes select once during setup. Mixed meshes select for each cell.
 *
 * \param num_nodes Number of cell nodes.
 * \param scalar Callable for other node counts.
 * \param fixed Callable with a specialization for each supported fixed node count.
 * \return The result from the selected callable.
 */
template <class ScalarKernel, class FixedKernel>
decltype(auto)
DispatchFixedNodeSweepKernel(std::size_t num_nodes, ScalarKernel scalar, FixedKernel fixed)
{
  switch (num_nodes)
  {
    case 2:
      return fixed.template operator()<2>();
    case 3:
      return fixed.template operator()<3>();
    case 4:
      return fixed.template operator()<4>();
    case 5:
      return fixed.template operator()<5>();
    case 6:
      return fixed.template operator()<6>();
    case 7:
      return fixed.template operator()<7>();
    case 8:
      return fixed.template operator()<8>();
    default:
      return scalar();
  }
}

template <class Kernel, class FixedKernel>
Kernel
SelectFixedNodeSweepKernel(std::size_t num_nodes, Kernel scalar, FixedKernel fixed)
{
  return DispatchFixedNodeSweepKernel(num_nodes, [scalar] { return scalar; }, fixed);
}

/**
 * Solve one group's cell system with scalar Gaussian elimination without pivoting.
 *
 * Eliminate in natural row order, as CBCSimdBatchSolve<N> does. Use this solver for a partial SIMD
 * group block or when the node count has no fixed-size specialization.
 *
 * \param N Number of cell nodes.
 * \param Am Row-major streaming and face matrix.
 * \param Mm Row-major mass matrix.
 * \param sigma_tg Total cross section for the group.
 * \param bg Right-hand side by node, overwritten with the solution.
 * \param node_stride Number of doubles between adjacent nodes in bg.
 * \param A_scratch Scratch storage for N * N doubles.
 */
inline void
GaussEliminateDynamic(int N,
                      const double* Am,
                      const double* Mm,
                      double sigma_tg,
                      double* __restrict bg,
                      std::size_t node_stride,
                      double* __restrict A_scratch)
{
  for (int i = 0; i < N; ++i)
    for (int j = 0; j < N; ++j)
      A_scratch[i * N + j] = Am[i * N + j] + sigma_tg * Mm[i * N + j];

  auto rhs = [&](int r) -> double& { return bg[static_cast<std::size_t>(r) * node_stride]; };
  for (int pivot = 0; pivot < N; ++pivot)
  {
    const double inv = 1.0 / A_scratch[pivot * N + pivot];
    for (int row = pivot + 1; row < N; ++row)
    {
      const double factor = A_scratch[row * N + pivot] * inv;
      rhs(row) -= factor * rhs(pivot);
      for (int col = pivot + 1; col < N; ++col)
        A_scratch[row * N + col] -= factor * A_scratch[pivot * N + col];
    }
  }

  for (int pivot = N - 1; pivot >= 0; --pivot)
  {
    for (int col = pivot + 1; col < N; ++col)
      rhs(pivot) -= A_scratch[pivot * N + col] * rhs(col);
    rhs(pivot) /= A_scratch[pivot * N + pivot];
  }
}

/**
 * Solve one SIMD width of cell systems with Gaussian elimination.
 *
 * \param N Number of cell nodes.
 * \param Am Row-major streaming and face matrix.
 * \param Mm Row-major mass matrix.
 * \param sigma_t Total cross sections for Simd::size groups.
 * \param b Right-hand sides in node order, overwritten with solutions for Simd::size groups at each
 * node.
 * \param node_stride Number of doubles between adjacent nodes in b, at least Simd::size.
 * \param A_scratch Scratch storage for N * N * Simd::size doubles.
 * \param rhs_scratch Scratch storage for N * Simd::size doubles.
 */
inline void
SimdBatchSolveDynamic(int N,
                      const double* Am,
                      const double* Mm,
                      const double* sigma_t,
                      double* __restrict b,
                      std::size_t node_stride,
                      double* __restrict A_scratch,
                      double* __restrict rhs_scratch)
{
  auto entry = [&](int i, int j) -> double* { return A_scratch + (i * N + j) * Simd::size; };
  auto rhs = [&](int r) -> double* { return rhs_scratch + r * Simd::size; };

  for (int row = 0; row < N; ++row)
    Simd(b + static_cast<std::size_t>(row) * node_stride).StoreUnaligned(rhs(row));

  const Simd sigma(sigma_t);
  for (int i = 0; i < N; ++i)
  {
    for (int j = 0; j < N; ++j)
    {
      const Simd Amij(Am[i * N + j]);
      const Simd Mmij(Mm[i * N + j]);
      Simd::Fma(sigma, Mmij, Amij).StoreUnaligned(entry(i, j));
    }
  }

  for (int pivot = 0; pivot < N; ++pivot)
  {
    const Simd inv = Simd(1.0) / Simd(entry(pivot, pivot));
    for (int row = pivot + 1; row < N; ++row)
    {
      const Simd factor = Simd(entry(row, pivot)) * inv;
      Simd::Fnma(factor, Simd(rhs(pivot)), Simd(rhs(row))).StoreUnaligned(rhs(row));
      for (int col = pivot + 1; col < N; ++col)
        Simd::Fnma(factor, Simd(entry(pivot, col)), Simd(entry(row, col)))
          .StoreUnaligned(entry(row, col));
    }
  }

  for (int pivot = N - 1; pivot >= 0; --pivot)
  {
    Simd rhs_vec(rhs(pivot));
    for (int col = pivot + 1; col < N; ++col)
      rhs_vec = Simd::Fnma(Simd(entry(pivot, col)), Simd(rhs(col)), rhs_vec);
    (rhs_vec * (Simd(1.0) / Simd(entry(pivot, pivot)))).StoreUnaligned(rhs(pivot));
  }

  for (int row = 0; row < N; ++row)
    Simd(rhs(row)).StoreUnaligned(b + static_cast<std::size_t>(row) * node_stride);
}

/**
 * Solve (Am + sigma_tg * Mm) x = bg in place by Gaussian elimination without pivoting.
 * Fixed-node kernels use this solver for groups left over after full SIMD blocks.
 *
 * \tparam N Number of cell nodes.
 * \param Am Row-major N x N streaming matrix.
 * \param Mm Row-major N x N mass matrix.
 * \param sigma_tg Total cross section of the group.
 * \param bg Right-hand side with N values. On return, it holds the solution x.
 * \param node_stride Number of doubles between the values of two adjacent nodes in bg.
 */
template <int N>
inline void
ScalarSolve(const double* Am,
            const double* Mm,
            double sigma_tg,
            double* __restrict bg,
            std::size_t node_stride)
{
  std::array<double, static_cast<std::size_t>(N) * N> A{};
  PRAGMA_UNROLL
  for (int i = 0; i < N; ++i)
  {
    PRAGMA_UNROLL
    for (int j = 0; j < N; ++j)
      A[i * N + j] = Am[i * N + j] + sigma_tg * Mm[i * N + j];
  }

  auto rhs = [&](int r) -> double& { return bg[static_cast<std::size_t>(r) * node_stride]; };
  for (int pivot = 0; pivot < N; ++pivot)
  {
    const double inv = 1.0 / A[pivot * N + pivot];
    for (int row = pivot + 1; row < N; ++row)
    {
      const double factor = A[row * N + pivot] * inv;
      rhs(row) -= factor * rhs(pivot);
      PRAGMA_UNROLL
      for (int col = pivot + 1; col < N; ++col)
        A[row * N + col] -= factor * A[pivot * N + col];
    }
  }

  for (int pivot = N - 1; pivot >= 0; --pivot)
  {
    PRAGMA_UNROLL
    for (int col = pivot + 1; col < N; ++col)
      rhs(pivot) -= A[pivot * N + col] * rhs(col);
    rhs(pivot) /= A[pivot * N + pivot];
  }
}

/**
 * Add the nodal angular flux for one direction to the cell's flux moments.
 * Require first_group <= end_group <= groups. Each destination block holds groups values.
 * The blocks must use disjoint storage. The arrays phi and rhs must also use disjoint storage.
 * Keep the direction order of the sums for bitwise reproducibility.
 *
 * \tparam N Number of cell nodes.
 * \param groups Number of groups per node.
 * \param first_group First group in the block, relative to the groupset.
 * \param end_group Group index just after the block.
 * \param num_moments Number of flux moments.
 * \param moment_dof_map Offsets into phi, with N node offsets for each moment.
 * \param weights Discrete-to-moment coefficients for this direction, one per moment.
 * \param rhs Angular flux values with groups contiguous at each node.
 * \param phi Writable flux moments, valid throughout this call.
 */
template <int N>
inline void
AccumulateNodeMajorMoments(unsigned int groups,
                           unsigned int first_group,
                           unsigned int end_group,
                           unsigned int num_moments,
                           const std::size_t* moment_dof_map,
                           const double* weights,
                           const double* __restrict rhs,
                           double* __restrict phi)
{
  PRAGMA_UNROLL
  for (int i = 0; i < N; ++i)
  {
    const auto* source = rhs + static_cast<std::size_t>(i) * groups;
    for (unsigned int m = 0; m < num_moments; ++m)
    {
      const double weight = weights[m];
      auto* destination = phi + moment_dof_map[static_cast<std::size_t>(m) * N + i];
      for (unsigned int g = first_group; g < end_group; ++g)
        destination[g] += weight * source[g];
    }
  }
}

/**
 * Add a * x to y for the groups of one node: y[g] += a * x[g] for g in [0, n).
 * Full Simd::size blocks start at g = 0. Each block loads x and y and stores y.
 * Full-width stores let a subsequent full-width load forward from the store buffer on processors
 * that support it.
 *
 * \param n Number of groups.
 * \param a Scale factor.
 * \param x Values to add, n values. They must not overlap y.
 * \param y Values to update, n values.
 */
inline void
AddScaledGroups(std::size_t n, double a, const double* __restrict x, double* __restrict y)
{
  const Simd a_vec(a);
  std::size_t g = 0;
  for (; g + Simd::size <= n; g += Simd::size)
    Simd::Fma(a_vec, Simd(x + g), Simd(y + g)).StoreUnaligned(y + g);
  for (; g < n; ++g)
    y[g] = ScalarMultiplyAdd(a, x[g], y[g]);
}

/**
 * Copy the groups of one node: y[g] = x[g] for g in [0, n).
 * Full Simd::size blocks start at g = 0 and use one SIMD load and one SIMD store each.
 *
 * \param n Number of groups.
 * \param x Values to copy, n values. They must not overlap y.
 * \param y Destination, n values.
 */
inline void
CopyGroups(std::size_t n, const double* __restrict x, double* __restrict y)
{
  std::size_t g = 0;
  for (; g + Simd::size <= n; g += Simd::size)
    Simd(x + g).StoreUnaligned(y + g);
  for (; g < n; ++g)
    y[g] = x[g];
}

/**
 * Add the mass-matrix source M q to the right-hand side for the groups [g0, g1).
 * Each sum starts at zero and accumulates M(i, j) q(j, g) in increasing j.
 * Full SIMD stores match the block loads of the next solve.
 *
 * \tparam N Number of cell nodes.
 * \param mass_matrix Cell mass matrix in row-major order with N squared entries.
 * \param nodal_source Angular source with groups contiguous at each node, N * groups values.
 * \param groups Number of groups per node.
 * \param g0 First group of the block.
 * \param g1 Group index just after the block. Require g0 <= g1 <= groups.
 * \param b Right-hand side with groups contiguous at each node, N * groups values. It must not
 *   overlap nodal_source.
 */
template <int N>
inline void
AddNodeMajorMassSource(const double* mass_matrix,
                       const double* __restrict nodal_source,
                       std::size_t groups,
                       std::size_t g0,
                       std::size_t g1,
                       double* __restrict b)
{
  PRAGMA_UNROLL
  for (int i = 0; i < N; ++i)
  {
    const double* row = mass_matrix + static_cast<std::size_t>(i) * N;
    double* b_node = b + static_cast<std::size_t>(i) * groups;
    std::size_t g = g0;
    for (; g + Simd::size <= g1; g += Simd::size)
    {
      Simd temp(0.0);
      PRAGMA_UNROLL
      for (int j = 0; j < N; ++j)
        temp = Simd::Fma(Simd(row[j]), Simd(nodal_source + j * groups + g), temp);
      Simd value(b_node + g);
      value += temp;
      value.StoreUnaligned(b_node + g);
    }
    for (; g < g1; ++g)
    {
      double temp = 0.0;
      PRAGMA_UNROLL
      for (int j = 0; j < N; ++j)
        temp = ScalarMultiplyAdd(row[j], nodal_source[j * groups + g], temp);
      b_node[g] += temp;
    }
  }
}

/**
 * Apply the node-major mass source for a runtime node count.
 * This overload uses the same arithmetic and sum order as the compile-time overload.
 *
 * \param n Number of cell nodes.
 * \param mass_matrix Cell mass matrix in row-major order with n squared entries.
 * \param nodal_source Angular source with groups contiguous at each node, n * groups values.
 * \param groups Number of groups per node.
 * \param g0 First group of the block.
 * \param g1 Group index just after the block. Require g0 <= g1 <= groups.
 * \param b Right-hand side with groups contiguous at each node, n * groups values. It must not
 *   overlap nodal_source.
 */
inline void
AddNodeMajorMassSource(std::size_t n,
                       const double* mass_matrix,
                       const double* __restrict nodal_source,
                       std::size_t groups,
                       std::size_t g0,
                       std::size_t g1,
                       double* __restrict b)
{
  for (std::size_t i = 0; i < n; ++i)
  {
    const double* row = mass_matrix + i * n;
    double* b_node = b + i * groups;
    std::size_t g = g0;
    for (; g + Simd::size <= g1; g += Simd::size)
    {
      Simd temp(0.0);
      for (std::size_t j = 0; j < n; ++j)
        temp = Simd::Fma(Simd(row[j]), Simd(nodal_source + j * groups + g), temp);
      Simd value(b_node + g);
      value += temp;
      value.StoreUnaligned(b_node + g);
    }
    for (; g < g1; ++g)
    {
      double temp = 0.0;
      for (std::size_t j = 0; j < n; ++j)
        temp = ScalarMultiplyAdd(row[j], nodal_source[j * groups + g], temp);
      b_node[g] += temp;
    }
  }
}

/// Write the solved angular flux in group-major order, possibly over psi_old.
template <bool time_dependent, class GetSolution>
__attribute__((always_inline)) inline void
StoreAngularFlux(double* psi_new,
                 std::size_t num_groups,
                 std::size_t num_nodes,
                 const double* psi_old,
                 double theta,
                 const GetSolution& solution)
{
  const double inv_theta = 1.0 / theta;
  for (std::size_t g = 0; g < num_groups; ++g)
    for (std::size_t i = 0; i < num_nodes; ++i)
    {
      const auto k = g * num_nodes + i;
      const double psi_sol = solution(g, i);
      if constexpr (time_dependent)
      {
        const double psi_old_val = psi_old ? psi_old[k] : 0.0;
        psi_new[k] = inv_theta * (psi_sol + (theta - 1.0) * psi_old_val);
      }
      else
        psi_new[k] = psi_sol;
    }
}

/// Advance one angular-edge value using the scalar diamond-difference recurrence.
inline double
DiamondDifferenceEdge(double f0, double f1, double center, double edge)
{
  return f0 * center - f1 * edge;
}

/**
 * Advance the angular-edge flux of one node to the next direction.
 * The update is psi[g] = ScalarMultiplyAdd(f0, b[g], -f1 * psi[g]) for g in [0, n).
 * Full Simd::size blocks start at g = 0 and use full-width stores.
 *
 * \param n Number of groups.
 * \param f0 Factor of the cell-centered angular flux.
 * \param f1 Factor of the angular-edge flux.
 * \param b Cell-centered angular flux of the node, n values. It must not overlap psi.
 * \param psi Angular-edge flux of the node, n values. Updated in place.
 */
inline void
AdvanceAngularEdgeFlux(
  std::size_t n, double f0, double f1, const double* __restrict b, double* __restrict psi)
{
  const Simd f0_vec(f0);
  const Simd minus_f1_vec(-f1);
  std::size_t g = 0;
  for (; g + Simd::size <= n; g += Simd::size)
  {
    Simd minus_f1_psi(psi + g);
    minus_f1_psi *= minus_f1_vec;
    Simd::Fma(f0_vec, Simd(b + g), minus_f1_psi).StoreUnaligned(psi + g);
  }
  for (; g < n; ++g)
    psi[g] = f0 * b[g] - f1 * psi[g];
}

/**
 * Solve one SIMD block of cell systems with Gaussian elimination.
 * Keep the input arrays valid and separate from b. The systems must permit elimination
 * without pivoting.
 *
 * \tparam N Number of cell nodes, which is the order of both square input matrices.
 * \param Am Streaming and surface operator in row-major order with N squared entries.
 * \param Mm Cell mass matrix in row-major order with N squared entries.
 * \param sigma_t Simd::size total cross sections for contiguous energy groups.
 * \param b Right-hand sides in node order. The solver writes solutions for Simd::size groups
 * at each node.
 * \param node_stride Number of doubles between nodes, at least Simd::size.
 */
template <int N>
inline void
CBCSimdBatchSolve(const double* Am,
                  const double* Mm,
                  const double* sigma_t,
                  double* __restrict b,
                  std::size_t node_stride)
{
  Simd rhs[N];
  PRAGMA_UNROLL
  for (int row = 0; row < N; ++row)
    rhs[row] = Simd(b + row * node_stride);

  const Simd sigma(sigma_t);
  Simd A[N * N];
  PRAGMA_UNROLL
  for (int i = 0; i < N; ++i)
  {
    PRAGMA_UNROLL
    for (int j = 0; j < N; ++j)
    {
      const Simd Amij(Am[i * N + j]);
      const Simd Mmij(Mm[i * N + j]);
      A[i * N + j] = Simd::Fma(sigma, Mmij, Amij);
    }
  }

  auto Entry = [&](int i, int j) -> Simd& { return A[i * N + j]; };
  PRAGMA_UNROLL
  for (int pivot = 0; pivot < N; ++pivot)
  {
    const Simd inv = Simd(1.0) / Entry(pivot, pivot);
    PRAGMA_UNROLL
    for (int row = pivot + 1; row < N; ++row)
    {
      const Simd factor = Entry(row, pivot) * inv;
      rhs[row] = Simd::Fnma(factor, rhs[pivot], rhs[row]);
      PRAGMA_UNROLL
      for (int col = pivot + 1; col < N; ++col)
        Entry(row, col) = Simd::Fnma(factor, Entry(pivot, col), Entry(row, col));
    }
  }

  PRAGMA_UNROLL
  for (int pivot = N - 1; pivot >= 0; --pivot)
  {
    Simd rhs_vec = rhs[pivot];
    PRAGMA_UNROLL
    for (int col = pivot + 1; col < N; ++col)
      rhs_vec = Simd::Fnma(Entry(pivot, col), rhs[col], rhs_vec);
    rhs[pivot] = rhs_vec * (Simd(1.0) / Entry(pivot, pivot));
  }

  PRAGMA_UNROLL
  for (int row = 0; row < N; ++row)
    rhs[row].StoreUnaligned(b + row * node_stride);
}

/**
 * Solve the full SIMD group blocks and advance the group index.
 *
 * Use CBCSimdBatchSolve<N> for 2 to 8 nodes and SimdBatchSolveDynamic for other node counts.
 *
 * \param N Number of cell nodes.
 * \param block_len Number of groups in the group block.
 * \param k First group to solve, advanced past the last complete SIMD block.
 * \param Am Row-major streaming and face matrix.
 * \param Mm Row-major mass matrix.
 * \param sigma_block Total cross sections for the group block.
 * \param b_block Right-hand sides by node, overwritten with solutions. Group k at node i is at
 * b_block[i * node_stride + k].
 * \param node_stride Number of doubles between adjacent nodes in b_block, at least Simd::size.
 * \param A_scratch Scratch storage for N * N * Simd::size doubles on the dynamic path.
 * \param rhs_scratch Scratch storage for N * Simd::size doubles on the dynamic path.
 */
inline void
DispatchSimdGroupBlock(size_t N,
                       size_t block_len,
                       size_t& k,
                       const double* Am,
                       const double* Mm,
                       const double* sigma_block,
                       double* __restrict b_block,
                       std::size_t node_stride,
                       double* __restrict A_scratch,
                       double* __restrict rhs_scratch)
{
  DispatchFixedNodeSweepKernel(
    N,
    [&]
    {
      for (; k + Simd::size <= block_len; k += Simd::size)
        SimdBatchSolveDynamic(static_cast<int>(N),
                              Am,
                              Mm,
                              sigma_block + k,
                              b_block + k,
                              node_stride,
                              A_scratch,
                              rhs_scratch);
    },
    [&]<unsigned int NumNodes>()
    {
      for (; k + Simd::size <= block_len; k += Simd::size)
        CBCSimdBatchSolve<NumNodes>(Am, Mm, sigma_block + k, b_block + k, node_stride);
    });
}

template <int N>
inline SimdIndex
MakeGatherIndex(int row)
{
  alignas(SimdIndex::alignment) std::int64_t indices[Simd::size];
  for (std::size_t lane = 0; lane < Simd::size; ++lane)
    indices[lane] = static_cast<std::int64_t>(lane) * N + row;
  return SimdIndex(indices);
}

/**
 * Runtime-N counterpart of MakeGatherIndex<N>, for cell topologies without a compile-time
 * SimdBatchSolve<N> specialization (only covers 2-8 node cells).
 */
inline SimdIndex
MakeGatherIndexDynamic(int row, int N)
{
  alignas(SimdIndex::alignment) std::int64_t indices[Simd::size];
  for (std::size_t lane = 0; lane < Simd::size; ++lane)
    indices[lane] = static_cast<std::int64_t>(lane) * N + row;
  return SimdIndex(indices);
}

/**
 * Scalar runtime-N Gaussian elimination without pivoting, for one group's cell-local system.
 * Like SimdBatchSolve<N>, it eliminates in natural row order. Used for SIMD tail remainders
 * (group-block lengths that don't fill a whole Simd::size lane group) and for cell topologies
 * with no compile-time SimdBatchSolve<N> specialization.
 */
inline void
GaussEliminateDynamic(int N,
                      const double* Am,
                      const double* Mm,
                      double sigma_tg,
                      double* __restrict bg,
                      double* __restrict A_scratch)
{
  for (int i = 0; i < N; ++i)
    for (int j = 0; j < N; ++j)
      A_scratch[i * N + j] = Am[i * N + j] + sigma_tg * Mm[i * N + j];

  for (int pivot = 0; pivot < N; ++pivot)
  {
    const double inv = 1.0 / A_scratch[pivot * N + pivot];
    for (int row = pivot + 1; row < N; ++row)
    {
      const double factor = A_scratch[row * N + pivot] * inv;
      bg[row] -= factor * bg[pivot];
      for (int col = pivot + 1; col < N; ++col)
        A_scratch[row * N + col] -= factor * A_scratch[pivot * N + col];
    }
  }

  for (int pivot = N - 1; pivot >= 0; --pivot)
  {
    for (int col = pivot + 1; col < N; ++col)
      bg[pivot] -= A_scratch[pivot * N + col] * bg[col];
    bg[pivot] /= A_scratch[pivot * N + pivot];
  }
}

/**
 * Runtime-N counterpart of SimdBatchSolve<N>, for cell topologies without a compile-time
 * specialization (SimdBatchSolve only covers 2-8 node cells). Group-vectorizes across
 * Simd::size lanes exactly like SimdBatchSolve<N> -- one Gaussian elimination shared across
 * Simd::size groups via FMA -- only the matrix-size loop bounds are runtime rather than
 * compile-time, so this cannot be PRAGMA_UNROLL'd the way SimdBatchSolve<N> is.
 *
 * A_scratch/rhs_scratch are raw double buffers (N*N*Simd::size / N*Simd::size entries), not
 * std::vector<Simd> -- GCC emits a spurious "-Wignored-attributes" warning for
 * std::vector<__m256d>/std::vector<__m512d> (the vector-size attribute is dropped in certain
 * template-instantiation contexts), and rather than rely on std::allocator still honoring
 * alignof(T) correctly despite that warning, this avoids the aligned-vector-in-std::vector
 * question entirely by using explicit unaligned Load/Store into plain double storage.
 */
inline void
SimdBatchSolveDynamic(int N,
                      const double* Am,
                      const double* Mm,
                      const double* sigma_t,
                      double* __restrict b,
                      double* __restrict A_scratch,
                      double* __restrict rhs_scratch)
{
  auto entry = [&](int i, int j) -> double* { return A_scratch + (i * N + j) * Simd::size; };
  auto rhs = [&](int r) -> double* { return rhs_scratch + r * Simd::size; };

  for (int row = 0; row < N; ++row)
    Simd::Gather(b, MakeGatherIndexDynamic(row, N)).StoreUnaligned(rhs(row));

  const Simd sigma(sigma_t);
  for (int i = 0; i < N; ++i)
  {
    for (int j = 0; j < N; ++j)
    {
      const Simd Amij(Am[i * N + j]);
      const Simd Mmij(Mm[i * N + j]);
      Simd::Fma(sigma, Mmij, Amij).StoreUnaligned(entry(i, j));
    }
  }

  for (int pivot = 0; pivot < N; ++pivot)
  {
    const Simd inv = Simd(1.0) / Simd(entry(pivot, pivot));
    for (int row = pivot + 1; row < N; ++row)
    {
      const Simd factor = Simd(entry(row, pivot)) * inv;
      Simd::Fnma(factor, Simd(rhs(pivot)), Simd(rhs(row))).StoreUnaligned(rhs(row));
      for (int col = pivot + 1; col < N; ++col)
        Simd::Fnma(factor, Simd(entry(pivot, col)), Simd(entry(row, col)))
          .StoreUnaligned(entry(row, col));
    }
  }

  for (int pivot = N - 1; pivot >= 0; --pivot)
  {
    Simd rhs_vec(rhs(pivot));
    for (int col = pivot + 1; col < N; ++col)
      rhs_vec = Simd::Fnma(Simd(entry(pivot, col)), Simd(rhs(col)), rhs_vec);
    (rhs_vec * (Simd(1.0) / Simd(entry(pivot, pivot)))).StoreUnaligned(rhs(pivot));
  }

  for (int row = 0; row < N; ++row)
    Simd(rhs(row)).Scatter(b, MakeGatherIndexDynamic(row, N));
}

template <int N>
inline void
SimdBatchSolve(const double* Am, const double* Mm, const double* sigma_t, double* __restrict b)
{
  Simd rhs[N];
  PRAGMA_UNROLL
  for (int row = 0; row < N; ++row)
    rhs[row] = Simd::Gather(b, MakeGatherIndex<N>(row));

  const Simd sigma(sigma_t);
  Simd A[N * N];
  PRAGMA_UNROLL
  for (int i = 0; i < N; ++i)
  {
    PRAGMA_UNROLL
    for (int j = 0; j < N; ++j)
    {
      const Simd Amij(Am[i * N + j]);
      const Simd Mmij(Mm[i * N + j]);
      A[i * N + j] = Simd::Fma(sigma, Mmij, Amij);
    }
  }

  auto entry = [&](int i, int j) -> Simd& { return A[i * N + j]; };
  PRAGMA_UNROLL
  for (int pivot = 0; pivot < N; ++pivot)
  {
    const Simd inv = Simd(1.0) / entry(pivot, pivot);
    PRAGMA_UNROLL
    for (int row = pivot + 1; row < N; ++row)
    {
      const Simd factor = entry(row, pivot) * inv;
      rhs[row] = Simd::Fnma(factor, rhs[pivot], rhs[row]);
      PRAGMA_UNROLL
      for (int col = pivot + 1; col < N; ++col)
        entry(row, col) = Simd::Fnma(factor, entry(pivot, col), entry(row, col));
    }
  }

  PRAGMA_UNROLL
  for (int pivot = N - 1; pivot >= 0; --pivot)
  {
    Simd rhs_vec = rhs[pivot];
    PRAGMA_UNROLL
    for (int col = pivot + 1; col < N; ++col)
      rhs_vec = Simd::Fnma(entry(pivot, col), rhs[col], rhs_vec);
    rhs[pivot] = rhs_vec * (Simd(1.0) / entry(pivot, pivot));
  }

  PRAGMA_UNROLL
  for (int row = 0; row < N; ++row)
    rhs[row].Scatter(b, MakeGatherIndex<N>(row));
}

/**
 * Solve the cell system of one group with a compile-time node count.
 * This is the scalar counterpart of SimdBatchSolve<N>. It forms A = Am + sigma_tg * Mm and solves
 * A x = bg in place by Gaussian elimination without pivoting, in natural row order. The fixed-node
 * kernels use it for the groups of a group block that do not fill a whole Simd::size lane group.
 *
 * \tparam N Number of cell nodes.
 * \param Am Row-major N x N streaming matrix.
 * \param Mm Row-major N x N mass matrix.
 * \param sigma_tg Total cross section of the group.
 * \param bg Right-hand side of length N. On return, it holds the solution x.
 */
template <int N>
inline void
ScalarSolve(const double* Am, const double* Mm, double sigma_tg, double* __restrict bg)
{
  std::array<double, static_cast<std::size_t>(N) * N> A{};
  PRAGMA_UNROLL
  for (int i = 0; i < N; ++i)
  {
    PRAGMA_UNROLL
    for (int j = 0; j < N; ++j)
      A[i * N + j] = Am[i * N + j] + sigma_tg * Mm[i * N + j];
  }

  for (int pivot = 0; pivot < N; ++pivot)
  {
    const double inv = 1.0 / A[pivot * N + pivot];
    for (int row = pivot + 1; row < N; ++row)
    {
      const double factor = A[row * N + pivot] * inv;
      bg[row] -= factor * bg[pivot];
      PRAGMA_UNROLL
      for (int col = pivot + 1; col < N; ++col)
        A[row * N + col] -= factor * A[pivot * N + col];
    }
  }

  for (int pivot = N - 1; pivot >= 0; --pivot)
  {
    PRAGMA_UNROLL
    for (int col = pivot + 1; col < N; ++col)
      bg[pivot] -= A[pivot * N + col] * bg[col];
    bg[pivot] /= A[pivot * N + pivot];
  }
}

/**
 * Advances k over as many full Simd::size-group blocks of [k, block_len) as fit, solving each
 * via SimdBatchSolve<N> when N (this cell's node count) has a compile-time specialization
 * (2-8), else via SimdBatchSolveDynamic. b_block is the address of group-block-relative group
 * 0's row, i.e. group (g0 + k)'s row is b_block + k * N.
 */
inline void
DispatchSimdGroupBlock(size_t N,
                       size_t block_len,
                       size_t& k,
                       const double* Am,
                       const double* Mm,
                       const double* sigma_block,
                       double* __restrict b_block,
                       double* __restrict A_scratch,
                       double* __restrict rhs_scratch)
{
  switch (N)
  {
    case 2:
      for (; k + Simd::size <= block_len; k += Simd::size)
        SimdBatchSolve<2>(Am, Mm, sigma_block + k, b_block + k * N);
      break;
    case 3:
      for (; k + Simd::size <= block_len; k += Simd::size)
        SimdBatchSolve<3>(Am, Mm, sigma_block + k, b_block + k * N);
      break;
    case 4:
      for (; k + Simd::size <= block_len; k += Simd::size)
        SimdBatchSolve<4>(Am, Mm, sigma_block + k, b_block + k * N);
      break;
    case 5:
      for (; k + Simd::size <= block_len; k += Simd::size)
        SimdBatchSolve<5>(Am, Mm, sigma_block + k, b_block + k * N);
      break;
    case 6:
      for (; k + Simd::size <= block_len; k += Simd::size)
        SimdBatchSolve<6>(Am, Mm, sigma_block + k, b_block + k * N);
      break;
    case 7:
      for (; k + Simd::size <= block_len; k += Simd::size)
        SimdBatchSolve<7>(Am, Mm, sigma_block + k, b_block + k * N);
      break;
    case 8:
      for (; k + Simd::size <= block_len; k += Simd::size)
        SimdBatchSolve<8>(Am, Mm, sigma_block + k, b_block + k * N);
      break;
    default:
      for (; k + Simd::size <= block_len; k += Simd::size)
        SimdBatchSolveDynamic(
          static_cast<int>(N), Am, Mm, sigma_block + k, b_block + k * N, A_scratch, rhs_scratch);
      break;
  }
}

} // namespace detail

} // namespace opensn
