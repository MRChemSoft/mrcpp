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

#include "MRCPP/mrcpp_declarations.h"

/**
 * @namespace mrcpp
 * @brief All classes and functions of the MRCPP library
 */
namespace mrcpp {

/**
 * @class TreeBuilder
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Algorithms for the construction and refinement of trees
 *
 * @details Almost all functions and operators are constructed with the function @ref build, which repeats these steps:
 * - A @ref TreeCalculator computes the coefficients of the nodes. It defines what is computed, e.g. the projection of
 *   an analytic function, a sum or product of trees, or the application of an operator.
 * - A @ref TreeAdaptor decides which of these nodes are split. It defines how accurate the result is.
 * - The new nodes are computed in the next iteration, until no node is split.
 *
 * The free functions, e.g. `project`, `add`, `multiply` and `apply`, select the calculator and the adaptor, and do the
 * necessary transforms afterwards.
 *
 * Only the computation of the coefficients uses several threads. There is no MPI communication.
 *
 * @warning Nodes can be generated temporarily in the input trees of a calculator. Do not use the same tree in two
 * builds at the same time.
 */
template <int D, typename T> class TreeBuilder final {
public:
    /**
     * @brief Build a tree by computing nodes and splitting them, until the adaptor does not split any more
     * @param[in,out] tree Tree to be built, the present grid is the starting point
     * @param[in,out] calculator Computes the coefficients
     * @param[in] adaptor Decides which nodes are split
     * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
     *
     * @details The first iteration computes the nodes given by the calculator, normally the end nodes of the tree. Each
     * further iteration computes the children of the nodes that were split.
     *
     * The squared norm of the tree is estimated after each iteration, as it is needed for a relative precision: the
     * squared scaling norms of the first nodes plus the squared wavelet norms of all nodes computed so far. It is
     * undefined if the calculator does not compute norms.
     *
     * Prints at print level 10 how many nodes were not split because of the maximum scale, if the adaptor counts them
     * (@ref TreeAdaptor::splitNodeVector) and the number is not zero. Each MPI rank counts and prints for itself.
     *
     * @note The nodes are computed separately, so a node that was split does not agree with its children yet. In most
     * cases the tree must be transformed afterwards with @ref MWTree::mwTransform, and the norm computed with
     * @ref MWTree::calcSquareNorm. For convolution operators the contributions of the coarser scales must be added
     * before.
     *
     * @warning End nodes with generated children are not split. Delete these first with
     * @ref FunctionTree::deleteGenerated.
     */
    void build(MWTree<D, T> &tree, TreeCalculator<D, T> &calculator, TreeAdaptor<D, T> &adaptor, int maxIter) const;

    /**
     * @brief Clear the nodes of a tree with the given calculator, and set the norm of the tree to undefined
     * @param[in,out] tree Tree to be cleared, the grid is kept
     * @param[in,out] calculator Clears the nodes, normally a @ref DefaultCalculator
     *
     * @details The calculator is applied to all nodes except generated ones.
     */
    void clear(MWTree<D, T> &tree, TreeCalculator<D, T> &calculator) const;

    /**
     * @brief Compute the coefficients on the present grid, and the norm of the tree
     * @param[in,out] tree Tree to be computed
     * @param[in,out] calculator Computes the coefficients
     *
     * @note Currently not used.
     */
    void calc(MWTree<D, T> &tree, TreeCalculator<D, T> &calculator) const;

    /**
     * @brief Split the end nodes of a tree once, as decided by the adaptor
     * @param[in,out] tree Tree to be refined
     * @param[in] adaptor Decides which nodes are split
     * @param passCoefs If true, the coefficients of the split nodes are transformed to the children, which leaves the
     * function unchanged. Aborts if a split node has no coefficients. If false, the coefficients of the children are
     * not computed
     *
     * @details Prints at print level 10 how many nodes were not split because of the maximum scale, if the adaptor
     * counts them (@ref TreeAdaptor::splitNodeVector) and the number is not zero. Each MPI rank counts and prints for
     * itself.
     *
     * @return Number of new nodes
     *
     * @warning End nodes with generated children are not split. Delete these first with
     * @ref FunctionTree::deleteGenerated.
     */
    int split(MWTree<D, T> &tree, TreeAdaptor<D, T> &adaptor, bool passCoefs) const;

private:
    /**
     * @brief Sum up the squared scaling norms of the given nodes
     * @param[in] vec Nodes, those coarser than the root scale are skipped
     * @return Sum of the squared norms, negative if they are undefined
     */
    double calcScalingNorm(const MWNodeVector<D, T> &vec) const;

    /**
     * @brief Sum up the squared wavelet norms of the given nodes
     * @param[in] vec Nodes, those coarser than the root scale are skipped
     * @return Sum of the squared norms, negative if they are undefined
     */
    double calcWaveletNorm(const MWNodeVector<D, T> &vec) const;
};

} // namespace mrcpp
