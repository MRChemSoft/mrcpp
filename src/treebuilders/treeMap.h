/*
 * MRCPP, a numerical library based on multiresolution analysis and
 * the multiwavelet basis which provide low-scaling algorithms as well as
 * rigorous error control in numerical computations.
 * Copyright (C) 2021 Stig Rune Jensen, Jonas Juselius, Luca Frediani and contributors.
 *
 * This file is part of MRCPP.
 *
 * MRCPP is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * MRCPP is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with MRCPP.  If not, see <https://www.gnu.org/licenses/>.
 *
 * For information on the complete list of contributors to MRCPP, see:
 * <https://mrcpp.readthedocs.io/>
 */

#pragma once

#include "trees/FunctionTreeVector.h"

namespace mrcpp {
template <int D, typename T> class FunctionTree;

/**
 * @brief Apply a map to the values of a function on an adaptive grid, out(r) = m(f(r))
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Output function
 * @param[in,out] inp Input function f
 * @param fmap Map m
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 *
 * @details The map is applied at the quadrature points with the @ref MapCalculator. The coefficients are computed on
 * the present grid of the output tree. Nodes with a wavelet norm above the threshold are split and their children
 * computed, until no node is split or @p maxIter is reached (@ref TreeBuilder, @ref WaveletAdaptor). The conjugation
 * mark of the input function (@ref MWTree::conjugate) is not taken into account.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 * @warning The map must be defined for all values of the input function. It is evaluated by several threads at the same
 * time, and must not change common data without protection.
 *
 * @warning Nodes are generated in the input function during the calculation, and all generated nodes are deleted at the
 * end. Do not use the same input function in two calls at the same time.
 */
template <int D, typename T> void treeMap(double prec, FunctionTree<D, T> &out, FunctionTree<D, T> &inp, FMap<T, T> fmap, int maxIter = -1, bool absPrec = false);

} // namespace mrcpp
