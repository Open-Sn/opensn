// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "framework/data_types/dense_matrix.h"
#include <vector>

namespace opensn
{

/**
 * A mapping calls SideCenterWeights only if a side has a measure below this fraction of the measure
 * of the element. It is larger than the tolerance of SideCenterWeights, so that this inexpensive
 * check never decides which weights an element gets.
 */
constexpr double center_check_tolerance = 1.0e-9;

/**
 * Weights of the nodes that define the center of a polygon or a polyhedron in the piecewise linear
 * basis. The basis splits the element into side simplices that share the center
 * \f$x_c = \sum_i w_i x_i\f$, with \f$w_i \ge 0\f$ and \f$\sum_i w_i = 1\f$.
 *
 * The weights are uniform if every side then has a positive measure. Otherwise some sides are
 * inverted, and the mass matrix of the element can be indefinite. The weights then maximize
 * \f$\prod_k m_k(w) \prod_i w_i\f$, where \f$m_k\f$ is the signed measure of side \f$k\f$, over
 * the weights for which every measure is positive. The maximum is unique, and it does not depend on
 * the order of the nodes and the sides, or on an affine change of coordinates.
 *
 * \param side_measures Entry (k, i) is the signed measure of side k with the center at node i. The
 *                      measure is linear in the weights. The sum over the sides is the measure of
 *                      the element, which must be positive.
 * \return The weights, or an empty vector if no center gives every side a measure above a small
 *         fraction (1e-8) of the mean. The element is then not star-shaped about any interior
 * point, or the set of such points is too small to use.
 */
std::vector<double> SideCenterWeights(const DenseMatrix<double>& side_measures);

} // namespace opensn
