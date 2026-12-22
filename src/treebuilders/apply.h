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
#include "utils/CompFunction.h"

namespace mrcpp {

// clang-format off

template <int D, typename T> class FunctionTree;
template <int D> class DerivativeOperator;
template <int D> class ConvolutionOperator;

/**
 * @brief Factors between the components of the input and output functions, by default the unit matrix
 *
 * @details The result for input component i enters output component j with the factor metric[i][j]. Only one input
 * component can contribute to each output component.
 */
constexpr ComplexDouble  defaultMetric [4][4] ={{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}};

/**
 * @brief Apply a convolution operator to a function on an adaptive grid
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Output function
 * @param[in,out] oper Convolution operator, its band widths are computed and deleted again
 * @param[in,out] inp Input function
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision for the refinement, false: relative to the norm of the output function
 *
 * @details The operator is applied with the @ref ConvolutionCalculator. The coefficients are computed on the present
 * grid of the output tree. Nodes with a wavelet norm above the threshold are split and their children computed, until
 * no node is split or @p maxIter is reached (@ref TreeBuilder, @ref WaveletAdaptor). The contributions of all scales
 * are added at the end. Aborts for a complex operator if the functions are real. The conjugation mark of the input
 * function (@ref MWTree::conjugate) is not taken into account.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning The band widths are stored in the operator, and nodes are generated in the input function. Do not use the
 * same operator or input function in two calls at the same time.
 */
template <int D, typename T> void apply(double prec, FunctionTree<D, T> &out, ConvolutionOperator<D> &oper, FunctionTree<D, T> &inp, int maxIter = -1, bool absPrec = false);

/**
 * @brief Apply a convolution operator to all components of a function on adaptive grids
 * @tparam D Spatial dimension (1, 2, or 3)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[out] out Output function, not the same object as @p inp. It gets new trees: a grid that is present is not
 * used, and shallow copies keep the old trees
 * @param[in,out] oper Convolution operator, its band widths are computed and deleted again
 * @param[in] inp Input function
 * @param[in] metric Array with 4 x 4 factors between the components of input and output, see @ref defaultMetric.
 * Complex factors require complex functions
 * @param maxIter Maximum number of refinements, starting from the root nodes (negative: no limit)
 * @param absPrec True: absolute precision for the refinement, false: relative to the norm of the output function
 *
 * @details Each component is computed as in the function for a single @ref FunctionTree. The metadata of the input
 * function are copied. If the operator is complex, the result is complex, and a real input function is converted first.
 *
 * @warning Not for functions in shared memory: the output is then shared as well, and its allocation is collective over
 * `mpi::comm_share`.
 *
 * @warning The band widths are stored in the operator, and nodes are generated in the input function. Do not use the
 * same operator or input function in two calls at the same time.
 */
template <int D> void apply(double prec, CompFunction<D> &out, ConvolutionOperator<D> &oper, const CompFunction<D> &inp, const ComplexDouble (*metric)[4] = defaultMetric, int maxIter = -1, bool absPrec = false);

/**
 * @brief Apply a convolution operator to a function on an adaptive grid, with a precision that depends on the position
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Output function
 * @param[in,out] oper Convolution operator, its band widths are computed and deleted again
 * @param[in,out] inp Input function
 * @param[in,out] precTrees Functions that determine the local precision. Their maximum norms are computed and nodes are
 * generated in them, so they must not be used in another call at the same time
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision for the refinement, false: relative to the norm of the output function
 *
 * @details The operator is applied with the @ref ConvolutionCalculator. The coefficients are computed on the present
 * grid of the output tree. Nodes with a wavelet norm above the threshold are split and their children computed, until
 * no node is split or @p maxIter is reached (@ref TreeBuilder, @ref WaveletAdaptor). The contributions of all scales
 * are added at the end.
 *
 * For each node the precision is divided by the largest maximum norm (square root of @ref MWNode::getMaxSquareNorm) of
 * the functions in @p precTrees. This is useful if the result is multiplied by these functions afterwards: less
 * accuracy is needed where they are small. Without any function the precision is not changed. The conjugation mark of
 * the input function (@ref MWTree::conjugate) is not taken into account.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning The band widths are stored in the operator, and nodes are generated in the input function. Do not use the
 * same operator or input function in two calls at the same time.
 */
template <int D, typename T> void apply(double prec, FunctionTree<D, T> &out, ConvolutionOperator<D> &oper, FunctionTree<D, T> &inp, FunctionTreeVector<D, T> &precTrees, int maxIter = -1, bool absPrec = false);

/**
 * @brief Apply a convolution operator to all components of a function, with a precision that depends on the position
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[out] out Output function, not the same object as @p inp. It gets new trees: a grid that is present is not
 * used, and shallow copies keep the old trees
 * @param[in,out] oper Convolution operator, its band widths are computed and deleted again
 * @param[in,out] inp Input function
 * @param[in,out] precTrees Array with one vector of functions for each input component, see the function for a single
 * @ref FunctionTree
 * @param[in] metric Array with 4 x 4 factors between the components of input and output, see @ref defaultMetric.
 * Complex factors require complex functions
 * @param maxIter Maximum number of refinements, starting from the root nodes (negative: no limit)
 * @param absPrec True: absolute precision for the refinement, false: relative to the norm of the output function
 *
 * @warning This method is currently not available.
 */
template <int D, typename T> void apply(double prec, CompFunction<D> &out, ConvolutionOperator<D> &oper, CompFunction<D> &inp, FunctionTreeVector<D, T> *precTrees, ComplexDouble (*metric)[4] = nullptr, int maxIter = -1, bool absPrec = false);

/**
 * @brief Apply a convolution operator, without the contributions from inside of the unit cell
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Output function
 * @param[in,out] oper Convolution operator, its band widths are computed and deleted again
 * @param[in,out] inp Input function
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision for the refinement, false: relative to the norm of the output function
 *
 * @details For periodic systems: only the periodic images of the function outside of the unit cell are used (the box
 * from -1 to 1 in each direction, times the scaling factor), which gives the far field. The output is built in the same
 * way as by the function `apply`. Aborts if the root scale of the operator is not zero.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning The band widths are stored in the operator, and nodes are generated in the input function. Do not use the
 * same operator or input function in two calls at the same time.
 */
template <int D, typename T> void apply_far_field(double prec, FunctionTree<D, T> &out, ConvolutionOperator<D> &oper, FunctionTree<D, T> &inp, int maxIter = -1, bool absPrec = false);

/**
 * @brief Apply a convolution operator to all components, without the contributions from inside of the unit cell
 * @tparam D Spatial dimension (1, 2, or 3)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[out] out Output function
 * @param[in,out] oper Convolution operator, its band widths are computed and deleted again
 * @param[in,out] inp Input function
 * @param[in] metric Array with 4 x 4 factors between the components of input and output, see @ref defaultMetric.
 * Complex factors require complex functions
 * @param maxIter Maximum number of refinements, starting from the root nodes (negative: no limit)
 * @param absPrec True: absolute precision for the refinement, false: relative to the norm of the output function
 *
 * @warning This method is currently not available.
 */
template <int D> void apply_far_field(double prec, CompFunction<D> &out, ConvolutionOperator<D> &oper, CompFunction<D> &inp, const ComplexDouble (*metric)[4] = defaultMetric, int maxIter = -1, bool absPrec = false);

/**
 * @brief Apply a convolution operator, without the contributions from outside of the unit cell
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Output function
 * @param[in,out] oper Convolution operator, its band widths are computed and deleted again
 * @param[in,out] inp Input function
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision for the refinement, false: relative to the norm of the output function
 *
 * @details For periodic systems: only the function inside of the unit cell is used (the box from -1 to 1 in each
 * direction, times the scaling factor), without its periodic images, which gives the near field. The output is built in
 * the same way as by the function `apply`. Aborts if the root scale of the operator is positive.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning The band widths are stored in the operator, and nodes are generated in the input function. Do not use the
 * same operator or input function in two calls at the same time.
 */
template <int D, typename T> void apply_near_field(double prec, FunctionTree<D, T> &out, ConvolutionOperator<D> &oper, FunctionTree<D, T> &inp, int maxIter = -1, bool absPrec = false);

/**
 * @brief Apply a convolution operator to all components, without the contributions from outside of the unit cell
 * @tparam D Spatial dimension (1, 2, or 3)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[out] out Output function
 * @param[in,out] oper Convolution operator, its band widths are computed and deleted again
 * @param[in,out] inp Input function
 * @param[in] metric Array with 4 x 4 factors between the components of input and output, see @ref defaultMetric.
 * Complex factors require complex functions
 * @param maxIter Maximum number of refinements, starting from the root nodes (negative: no limit)
 * @param absPrec True: absolute precision for the refinement, false: relative to the norm of the output function
 *
 * @warning This method is currently not available.
 */
template <int D> void apply_near_field(double prec, CompFunction<D> &out, ConvolutionOperator<D> &oper, CompFunction<D> &inp, const ComplexDouble (*metric)[4] = defaultMetric, int maxIter = -1, bool absPrec = false);

/**
 * @brief Compute the derivative of a function in one direction
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Output function, should contain only empty root nodes
 * @param[in,out] oper Derivative operator, its band widths are computed and deleted again
 * @param[in,out] inp Input function
 * @param dir Direction of the derivative (0, 1 or 2, smaller than D), must always be given
 *
 * @details The grid of the result is not adaptive, it follows from that of the input function. For strictly local
 * operators, e.g. @ref ABGVOperator with a = b = 0, it is a copy of it. For operators that couple neighbouring nodes it
 * is extended by one node on each side in the direction of the derivative. The operator is applied with the
 * @ref DerivativeCalculator. The conjugation mark of the input function (@ref MWTree::conjugate) is not taken into
 * account.
 *
 * @warning The band widths are stored in the operator, and nodes are generated in the input function. Do not use the
 * same operator or input function in two calls at the same time.
 */
template <int D, typename T> void apply(FunctionTree<D, T> &out, DerivativeOperator<D> &oper, FunctionTree<D, T> &inp, int dir = -1);

/**
 * @brief Compute the derivative of all components of a function in one direction
 * @tparam D Spatial dimension (1, 2, or 3)
 * @param[out] out Output function, not the same object as @p inp. It gets new trees: a grid that is present is not
 * used, and shallow copies keep the old trees
 * @param[in,out] oper Derivative operator, its band widths are computed and deleted again
 * @param[in,out] inp Input function
 * @param dir Direction of the derivative (0, 1 or 2, smaller than D), must always be given
 * @param[in] metric Array with 4 x 4 factors between the components of input and output, see @ref defaultMetric
 *
 * @details Each component is computed as in the function for a single @ref FunctionTree. The metadata of the input
 * function are copied.
 *
 * @note Only available for D = 3.
 *
 * @warning Not for functions in shared memory: the output is then shared as well, and its allocation is collective over
 * `mpi::comm_share`.
 *
 * @warning The band widths are stored in the operator, and nodes are generated in the input function. Do not use the
 * same operator or input function in two calls at the same time.
 */
template <int D> void apply(CompFunction<D> &out, DerivativeOperator<D> &oper, CompFunction<D> &inp, int dir = -1, const ComplexDouble (*metric)[4] = defaultMetric);

/**
 * @brief Compute the divergence of a vector function, the sum over d of the derivative of component d in direction d
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Output function, should contain only empty root nodes
 * @param[in,out] oper Derivative operator, its band widths are computed and deleted again
 * @param[in,out] inp Coefficients and functions, one for each of the D directions
 *
 * @details The derivatives are computed separately and added on the union of their grids. Aborts if the length of the
 * vector is not D.
 *
 * @warning The band widths are stored in the operator, and nodes are generated in the input function. Do not use the
 * same operator or input function in two calls at the same time.
 */
template <int D, typename T> void divergence(FunctionTree<D, T> &out, DerivativeOperator<D> &oper, FunctionTreeVector<D, T> &inp);

/**
 * @brief Compute the divergence of a vector function
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[out] out Output function
 * @param[in] oper Derivative operator
 * @param[in,out] inp Input functions
 * @param[in] metric Factors between the components of input and output
 *
 * @warning This method is currently not implemented.
 */
template <int D, typename T> void divergence(CompFunction<D> &out, DerivativeOperator<D> &oper, FunctionTreeVector<D, T> *inp, const ComplexDouble (*metric)[4] = defaultMetric);

/**
 * @brief Compute the divergence of a vector function, the sum over d of the derivative of component d in direction d
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Output function, should contain only empty root nodes
 * @param[in,out] oper Derivative operator, its band widths are computed and deleted again
 * @param[in,out] inp Pointers to the functions, one for each of the D directions
 *
 * @details The derivatives are computed separately and added on the union of their grids. Aborts if the length of the
 * vector is not D.
 *
 * @warning The band widths are stored in the operator, and nodes are generated in the input function. Do not use the
 * same operator or input function in two calls at the same time.
 */
template <int D, typename T> void divergence(FunctionTree<D, T> &out, DerivativeOperator<D> &oper, std::vector<FunctionTree<D, T> *> &inp);

/**
 * @brief Compute the divergence of a vector function
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[out] out Output function
 * @param[in] oper Derivative operator
 * @param[in,out] inp Input functions
 * @param[in] metric Factors between the components of input and output
 *
 * @warning This method is currently not implemented.
 */
template <int D, typename T> void divergence(CompFunction<D> &out, DerivativeOperator<D> &oper, std::vector<FunctionTree<D, T> *> *inp, const ComplexDouble (*metric)[4]  = defaultMetric);

/**
 * @brief Compute the gradient of a function
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type, only available for double
 * @param[in,out] oper Derivative operator, its band widths are computed and deleted again
 * @param[in,out] inp Input function
 *
 * @return Vector with the derivatives in all D directions, with the coefficients 1. The trees are allocated here and
 * must be deleted by the caller, e.g. with `clear(vec, true)`
 *
 * @warning The band widths are stored in the operator, and nodes are generated in the input function. Do not use the
 * same operator or input function in two calls at the same time.
 */
template <int D, typename T> FunctionTreeVector<D, T> gradient(DerivativeOperator<D> &oper, FunctionTree<D, T> &inp);

/**
 * @brief Compute the gradient of all components of a function in three dimensions
 * @param[in,out] oper Derivative operator, its band widths are computed and deleted again
 * @param[in,out] inp Input function
 * @param[in] metric Array with 4 x 4 factors between the components of input and output, see @ref defaultMetric.
 * Complex factors require complex functions
 *
 * @details The metadata of the input function are not copied, e.g. a prefactor is not included.
 *
 * @return Vector with pointers to the derivatives in the directions 0, 1 and 2. The functions are allocated here and
 * must be deleted by the caller
 *
 * @warning The band widths are stored in the operator, and nodes are generated in the input function. Do not use the
 * same operator or input function in two calls at the same time.
 */
std::vector<CompFunction<3>*> gradient(DerivativeOperator<3> &oper, CompFunction<3> &inp, const ComplexDouble  (*metric)[4] = defaultMetric);
// clang-format on

} // namespace mrcpp
