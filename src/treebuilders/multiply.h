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
template <int D, typename T> class RepresentableFunction;
template <int D, typename T> class FunctionTree;

/**
 * @brief Compute the inner product of two functions, \f$ \langle f | g \rangle = \int f^*(r) \, g(r) \, dr \f$
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type of the first function (e.g. double, ComplexDouble)
 * @tparam U Coefficient type of the second function
 * @tparam V Type of the result
 * @param[in] bra First function f
 * @param[in] ket Second function g
 *
 * @details The scaling functions of the root nodes and the wavelets of all nodes form an orthonormal basis. The inner
 * product is therefore the sum of the products of their coefficients, for all nodes that exist in both trees. The grids
 * can be different. A function that is marked as conjugated (@ref MWTree::conjugate) enters with its complex conjugate.
 *
 * @return The inner product
 *
 * @note The sum is computed by one thread, such that the result does not depend on the number of threads.
 */
template <int D, typename T = double, typename U = T, typename V = decltype(std::declval<T>() * std::declval<U>())> V dot(FunctionTree<D, T> &bra, FunctionTree<D, U> &ket);

/**
 * @brief Compute the dot product of two vector functions, out(r) = sum_d a_d b_d A_d(r) B_d(r)
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the products, absolute
 * @param[in,out] out Output function
 * @param[in,out] inp_a Coefficients and functions of the first vector
 * @param[in,out] inp_b Coefficients and functions of the second vector, with the same length
 * @param maxIter Maximum number of refinements of the products (negative: no limit)
 * @param absPrec Not relevant, since the refinement uses @p prec as absolute precision
 *
 * @details The components are multiplied on adaptive grids, which start from the grid of the output function. The
 * refinement is based on the norms of the factors, see @ref MultiplicationAdaptor. The products are then added on the
 * union of all grids. No complex conjugate is taken, except for functions that are marked as conjugated
 * (@ref MWTree::conjugate).
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions. The maximum norms
 * of the factors are computed and stored (@ref MWTree::makeMaxSquareNorms).
 *
 * @warning Nodes are generated in the input functions during the calculation, and all generated nodes are deleted at
 * the end. Do not use the same input function in two calls at the same time.
 */
template <int D, typename T> void dot(double prec, FunctionTree<D, T> &out, FunctionTreeVector<D, T> &inp_a, FunctionTreeVector<D, T> &inp_b, int maxIter = -1, bool absPrec = false);

/**
 * @brief Estimate the overlap of the absolute values of two functions
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in] bra First function
 * @param[in] ket Second function
 * @param exact False: use only the norms of the nodes, true: use coefficients of the squared absolute values
 *
 * @details By default this is the sum of the products of the node norms, over the end nodes of the first function. If
 * the second function has a coarser grid there, its norm is distributed uniformly within its node
 * (@ref MWNode::getNodeNorm). The result is small if the functions are large in different nodes. It does not have to be
 * zero for functions without overlap, since two functions can lie in the same node.
 *
 * With @p exact the squared absolute values of both functions are transformed to coefficients
 * (@ref FunctionNode::getAbsCoefs), and the squared products of these coefficients are added. This gives a different
 * measure, which cannot be compared with the default.
 *
 * @return A number that is not negative
 *
 * @warning With @p exact the second function must contain all end nodes of the first one, otherwise it aborts. The
 * nodes of both functions are changed temporarily, so no other thread may use them at the same time.
 */
template <int D, typename T> double node_norm_dot(FunctionTree<D, T> &bra, FunctionTree<D, T> &ket, bool exact = false);

/**
 * @brief Compute the product of two functions on an adaptive grid, out = c A B
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function
 * @param[in,out] out Output function
 * @param c Coefficient
 * @param[in,out] inp_a First factor A
 * @param[in,out] inp_b Second factor B
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 * @param useMaxNorms True: refine where the wavelet part of the product is estimated to be large from the maximum norms
 * of the factors (@ref MultiplicationAdaptor), which are computed and stored. Only for two factors, the precision is
 * then absolute
 * @param conjugate Only for complex functions: take the complex conjugate of the first factor, not of its coefficient
 *
 * @details The functions are multiplied at the quadrature points with the @ref MultiplicationCalculator. The
 * coefficients are computed on the present grid of the output tree. Nodes with a wavelet norm above the threshold
 * (@ref WaveletAdaptor), or those selected with @p useMaxNorms, are split and their children computed, until no node is
 * split or @p maxIter is reached (@ref TreeBuilder). Functions that are marked as conjugated (@ref MWTree::conjugate)
 * enter with their complex conjugate.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning Nodes are generated in the input functions during the calculation, and all generated nodes are deleted at
 * the end. Do not use the same input function in two calls at the same time.
 */
template <int D, typename T>
void multiply(double prec,
              FunctionTree<D, T> &out,
              T c,
              FunctionTree<D, T> &inp_a,
              FunctionTree<D, T> &inp_b,
              int maxIter = -1,
              bool absPrec = false,
              bool useMaxNorms = false,
              bool conjugate = false);

/**
 * @brief Compute the product of several functions on an adaptive grid
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function
 * @param[in,out] out Output function
 * @param[in,out] inp Pointers to the factors, all coefficients are 1
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 * @param useMaxNorms True: refine where the wavelet part of the product is estimated to be large from the maximum norms
 * of the factors (@ref MultiplicationAdaptor), which are computed and stored. Only for two factors, the precision is
 * then absolute
 * @param conjugate Only for complex functions: take the complex conjugate of the first factor, not of its coefficient
 *
 * @details The functions are multiplied at the quadrature points with the @ref MultiplicationCalculator. The
 * coefficients are computed on the present grid of the output tree. Nodes with a wavelet norm above the threshold
 * (@ref WaveletAdaptor), or those selected with @p useMaxNorms, are split and their children computed, until no node is
 * split or @p maxIter is reached (@ref TreeBuilder). Functions that are marked as conjugated (@ref MWTree::conjugate)
 * enter with their complex conjugate.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning Nodes are generated in the input functions during the calculation, and all generated nodes are deleted at
 * the end. Do not use the same input function in two calls at the same time.
 */
template <int D, typename T>
void multiply(double prec, FunctionTree<D, T> &out, std::vector<FunctionTree<D, T> *> &inp, int maxIter = -1, bool absPrec = false, bool useMaxNorms = false, bool conjugate = false);

/**
 * @brief Compute the product of several functions and their coefficients on an adaptive grid
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function
 * @param[in,out] out Output function
 * @param[in,out] inp Coefficients and factors
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 * @param useMaxNorms True: refine where the wavelet part of the product is estimated to be large from the maximum norms
 * of the factors (@ref MultiplicationAdaptor), which are computed and stored. Only for two factors, the precision is
 * then absolute
 * @param conjugate Only for complex functions: take the complex conjugate of the first factor, not of its coefficient
 *
 * @details The functions are multiplied at the quadrature points with the @ref MultiplicationCalculator. The
 * coefficients are computed on the present grid of the output tree. Nodes with a wavelet norm above the threshold
 * (@ref WaveletAdaptor), or those selected with @p useMaxNorms, are split and their children computed, until no node is
 * split or @p maxIter is reached (@ref TreeBuilder). Functions that are marked as conjugated (@ref MWTree::conjugate)
 * enter with their complex conjugate.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning Nodes are generated in the input functions during the calculation, and all generated nodes are deleted at
 * the end. Do not use the same input function in two calls at the same time.
 */
template <int D, typename T>
void multiply(double prec, FunctionTree<D, T> &out, FunctionTreeVector<D, T> &inp, int maxIter = -1, bool absPrec = false, bool useMaxNorms = false, bool conjugate = false);

/**
 * @brief Compute the power of a function on an adaptive grid, out(r) = f(r)^p
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Output function
 * @param[in,out] inp Input function f
 * @param p Power
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 *
 * @details The power is computed at the quadrature points with the @ref PowerCalculator. The coefficients are computed
 * on the present grid of the output tree. Nodes with a wavelet norm above the threshold are split and their children
 * computed, until no node is split or @p maxIter is reached (@ref TreeBuilder, @ref WaveletAdaptor). Aborts if the
 * function is marked as conjugated.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning The power must be defined for all values of the input function, e.g. no negative values if p is not an
 * integer.
 *
 * @warning Nodes are generated in the input functions during the calculation, and all generated nodes are deleted at
 * the end. Do not use the same input function in two calls at the same time.
 */
template <int D, typename T> void power(double prec, FunctionTree<D, T> &out, FunctionTree<D, T> &inp, double p, int maxIter = -1, bool absPrec = false);

/**
 * @brief Compute the square of a function on an adaptive grid, out(r) = f(r)^2
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Output function
 * @param[in,out] inp Input function f
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 * @param conjugate Only for complex functions: compute the squared absolute value instead of the square
 *
 * @details The square is computed at the quadrature points with the @ref SquareCalculator. The coefficients are
 * computed on the present grid of the output tree. Nodes with a wavelet norm above the threshold are split and their
 * children computed, until no node is split or @p maxIter is reached (@ref TreeBuilder, @ref WaveletAdaptor). Functions
 * that are marked as conjugated (@ref MWTree::conjugate) enter with their complex conjugate.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning Nodes are generated in the input functions during the calculation, and all generated nodes are deleted at
 * the end. Do not use the same input function in two calls at the same time.
 */
template <int D, typename T> void square(double prec, FunctionTree<D, T> &out, FunctionTree<D, T> &inp, int maxIter = -1, bool absPrec = false, bool conjugate = false);

} // namespace mrcpp
