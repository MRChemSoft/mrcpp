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

#include "functions/RepresentableFunction.h"
#include "trees/FunctionTree.h"
#include "trees/FunctionTreeVector.h"
#include "utils/CompFunction.h"

namespace mrcpp {

/**
 * @brief Extend a grid uniformly, without coefficients
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Tree whose grid is extended
 * @param scales Number of times that all end nodes are split, up to the maximum scale
 *
 * @details The coefficients of the present end nodes are discarded, and the new nodes have no coefficients.
 */
template <int D, typename T> void build_grid(FunctionTree<D, T> &out, int scales);

/**
 * @brief Extend a grid such that it can resolve a Gaussian expansion, without coefficients
 * @tparam D Spatial dimension (1, 2, or 3)
 * @param[in,out] out Tree whose grid is extended
 * @param[in] inp Gaussian expansion
 * @param maxIter Maximum number of refinements for each Gaussian (negative: no limit)
 *
 * @details The grid is extended for one Gaussian after the other, depending on its position and exponent
 * (@ref AnalyticAdaptor). Narrow Gaussians lead to a finer grid. The coefficients of the present end nodes are
 * discarded, and the new nodes have no coefficients.
 */
template <int D> void build_grid(FunctionTree<D> &out, const GaussExp<D> &inp, int maxIter = -1);

/**
 * @brief Extend a grid such that it can resolve an analytic function, without coefficients
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Tree whose grid is extended
 * @param[in] inp Analytic function
 * @param maxIter Maximum number of refinements (negative: no limit)
 *
 * @details A node is split if the function is too narrow for its scale, unless it is zero in this node
 * (@ref AnalyticAdaptor). The coefficients of the present end nodes are discarded, and the new nodes have no
 * coefficients.
 *
 * @note The grid is only extended for functions that implement `isVisibleAtScale`, e.g. Gaussians.
 */
template <int D, typename T> void build_grid(FunctionTree<D, T> &out, const RepresentableFunction<D, T> &inp, int maxIter = -1);

/**
 * @brief Extend a grid such that it contains the grid of another function, without coefficients
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Tree whose grid is extended
 * @param[in] inp Function with the grid to be included
 * @param maxIter Maximum number of refinements (negative: no limit)
 *
 * @details All nodes of the other function are included, unless @p maxIter is reached (@ref CopyAdaptor). Nodes that
 * are already present are kept. The coefficients of the present end nodes are discarded, and the new nodes have no
 * coefficients.
 */
template <int D, typename T> void build_grid(FunctionTree<D, T> &out, FunctionTree<D, T> &inp, int maxIter = -1);

/**
 * @brief Extend a grid such that it contains the grids of several functions, without coefficients
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Tree whose grid is extended
 * @param[in] inp Functions with the grids to be included, the numerical coefficients are not used
 * @param maxIter Maximum number of refinements (negative: no limit)
 *
 * @details The result contains the union of all grids, unless @p maxIter is reached (@ref CopyAdaptor). Nodes that are
 * already present are kept. The coefficients of the present end nodes are discarded, and the new nodes have no
 * coefficients.
 */
template <int D, typename T> void build_grid(FunctionTree<D, T> &out, FunctionTreeVector<D, T> &inp, int maxIter = -1);

/**
 * @brief Extend a grid such that it contains the grids of several functions, without coefficients
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Tree whose grid is extended
 * @param[in] inp Pointers to the functions with the grids to be included
 * @param maxIter Maximum number of refinements (negative: no limit)
 *
 * @details The result contains the union of all grids, unless @p maxIter is reached (@ref CopyAdaptor). Nodes that are
 * already present are kept. The coefficients of the present end nodes are discarded, and the new nodes have no
 * coefficients.
 */
template <int D, typename T> void build_grid(FunctionTree<D, T> &out, std::vector<FunctionTree<D, T> *> &inp, int maxIter = -1);

/**
 * @brief Compute the representation of a function on the present grid of another tree
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Output function, the grid is kept and all coefficients are overwritten
 * @param[in,out] inp Input function
 *
 * @details The result is an exact copy only if the grid of the output function contains that of the input function. Use
 * @ref copy_grid before to get an identical function. For a function that is marked as conjugated
 * (@ref MWTree::conjugate) the result is its complex conjugate, without the mark.
 *
 * @warning Nodes are generated in the input function during the calculation, and all generated nodes are deleted at the
 * end. Do not use the same input function in two calls at the same time.
 */
template <int D, typename T> void copy_func(FunctionTree<D, T> &out, FunctionTree<D, T> &inp);

/**
 * @brief Replace a grid by that of another function, without coefficients
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Tree whose grid is replaced
 * @param[in] inp Function with the grid to be copied
 *
 * @details Unlike with `build_grid`, the present grid is removed first.
 */
template <int D, typename T> void copy_grid(FunctionTree<D, T> &out, FunctionTree<D, T> &inp);

/**
 * @brief Replace the grids of all components by those of another function, without coefficients
 * @tparam D Spatial dimension (1, 2, or 3)
 * @param[in,out] out Function to be replaced
 * @param[in] inp Function with the grids to be copied
 *
 * @details The present trees are deleted, also for shallow copies of the output function. The metadata, i.e. the type,
 * the number of components etc., are also copied. The two functions must be different objects.
 */
template <int D> void copy_grid(CompFunction<D> &out, CompFunction<D> &inp);

/**
 * @brief Remove the coefficients of a function, but keep its grid
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Function to be cleared
 *
 * @details The coefficients are marked as not computed, the memory is kept. Use @ref FunctionTree::clear to remove the
 * grid as well.
 */
template <int D, typename T> void clear_grid(FunctionTree<D, T> &out);

/**
 * @brief Refine the grid of a function uniformly
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Function to be refined
 * @param scales Number of times that all end nodes are split, up to the maximum scale
 *
 * @details The function is not changed, since the coefficients are transformed to the new nodes. Aborts if a node to be
 * split has no coefficients, use `build_grid` in this case.
 *
 * @return Number of new nodes, i.e. all children of the nodes that were split
 *
 * @warning End nodes with generated children are not split, see @ref FunctionTree::deleteGenerated.
 */
template <int D, typename T> int refine_grid(FunctionTree<D, T> &out, int scales);

/**
 * @brief Refine the grid of a function once where its wavelet norm is large
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Function to be refined
 * @param prec Precision (zero or negative: no refinement)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the function
 *
 * @details End nodes with a wavelet norm above the threshold are split (@ref WaveletAdaptor). The function is not
 * changed, since the coefficients are transformed to the new nodes.
 *
 * @return Number of new nodes, i.e. all children of the nodes that were split
 *
 * @warning End nodes with generated children are not split, see @ref FunctionTree::deleteGenerated.
 */
template <int D, typename T> int refine_grid(FunctionTree<D, T> &out, double prec, bool absPrec = false);

/**
 * @brief Refine the grid of a function once where another function has a finer grid
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Function to be refined
 * @param[in] inp Function with the finer grid
 *
 * @details End nodes are split if the other function has nodes below them (@ref CopyAdaptor). This is done for one
 * scale only, so several calls can be necessary to include the whole grid. The function is not changed, since the
 * coefficients are transformed to the new nodes. Aborts if a node to be split has no coefficients, use `build_grid` in
 * this case.
 *
 * @return Number of new nodes, i.e. all children of the nodes that were split
 *
 * @warning End nodes with generated children are not split, see @ref FunctionTree::deleteGenerated.
 */
template <int D, typename T> int refine_grid(FunctionTree<D, T> &out, FunctionTree<D, T> &inp);

/**
 * @brief Refine the grid of a function once where it is too coarse for an analytic function
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Function to be refined
 * @param[in] inp Analytic function
 *
 * @details End nodes are split if the analytic function is too narrow for their scale, unless it is zero there
 * (@ref AnalyticAdaptor). This is done for one scale only. The function is not changed, since the coefficients are
 * transformed to the new nodes. Aborts if a node to be split has no coefficients, use `build_grid` in this case.
 *
 * @return Number of new nodes, i.e. all children of the nodes that were split
 *
 * @note The grid is only refined for functions that implement `isVisibleAtScale`, e.g. Gaussians.
 *
 * @warning End nodes with generated children are not split, see @ref FunctionTree::deleteGenerated.
 */
template <int D, typename T> int refine_grid(FunctionTree<D, T> &out, const RepresentableFunction<D, T> &inp);
} // namespace mrcpp
