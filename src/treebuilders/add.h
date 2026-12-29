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

namespace mrcpp {

/**
 * @brief Compute the linear combination of two functions on an adaptive grid, out = a A + b B
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Output function
 * @param a Coefficient of the first function
 * @param[in,out] tree_a First function A
 * @param b Coefficient of the second function
 * @param[in,out] tree_b Second function B
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 * @param conjugate Only for complex functions: take the complex conjugate of all input functions, not of the
 * coefficients
 *
 * @details The functions are added node by node with the @ref AdditionCalculator. The coefficients are computed on the
 * present grid of the output tree. Nodes with a wavelet norm above the threshold are split and their children computed,
 * until no node is split or @p maxIter is reached (@ref TreeBuilder, @ref WaveletAdaptor). Functions that are marked as
 * conjugated (@ref MWTree::conjugate) enter with their complex conjugate.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning Nodes are generated in the input functions during the calculation, and all generated nodes are deleted at
 * the end. Do not use the same input function in two calls at the same time.
 */
template <int D, typename T>
void add(double prec, FunctionTree<D, T> &out, T a, FunctionTree<D, T> &tree_a, T b, FunctionTree<D, T> &tree_b, int maxIter = -1, bool absPrec = false, bool conjugate = false);

/**
 * @brief Compute the linear combination of several functions on an adaptive grid
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Output function
 * @param[in,out] inp Coefficients and functions
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 * @param conjugate Only for complex functions: take the complex conjugate of all input functions, not of the
 * coefficients
 *
 * @details The functions are added node by node with the @ref AdditionCalculator. The coefficients are computed on the
 * present grid of the output tree. Nodes with a wavelet norm above the threshold are split and their children computed,
 * until no node is split or @p maxIter is reached (@ref TreeBuilder, @ref WaveletAdaptor). Functions that are marked as
 * conjugated (@ref MWTree::conjugate) enter with their complex conjugate.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning Nodes are generated in the input functions during the calculation, and all generated nodes are deleted at
 * the end. Do not use the same input function in two calls at the same time.
 */
template <int D, typename T> void add(double prec, FunctionTree<D, T> &out, FunctionTreeVector<D, T> &inp, int maxIter = -1, bool absPrec = false, bool conjugate = false);

/**
 * @brief Compute the sum of several functions on an adaptive grid
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Output function
 * @param[in,out] inp Pointers to the functions, all coefficients are 1
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 * @param conjugate Only for complex functions: take the complex conjugate of all input functions, not of the
 * coefficients
 *
 * @details The functions are added node by node with the @ref AdditionCalculator. The coefficients are computed on the
 * present grid of the output tree. Nodes with a wavelet norm above the threshold are split and their children computed,
 * until no node is split or @p maxIter is reached (@ref TreeBuilder, @ref WaveletAdaptor). Functions that are marked as
 * conjugated (@ref MWTree::conjugate) enter with their complex conjugate.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning Nodes are generated in the input functions during the calculation, and all generated nodes are deleted at
 * the end. Do not use the same input function in two calls at the same time.
 */
template <int D, typename T> void add(double prec, FunctionTree<D, T> &out, std::vector<FunctionTree<D, T> *> &inp, int maxIter = -1, bool absPrec = false, bool conjugate = false);

} // namespace mrcpp
