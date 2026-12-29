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

#include "TreeCalculator.h"
#include "core/CrossCorrelationCache.h"

namespace mrcpp {

/**
 * @class CrossCorrelationCalculator
 *
 * @brief Calculator for the operator tree of a convolution with a one-dimensional kernel
 *
 * @details The matrix elements of the convolution between the scaling functions of two boxes at the same scale n are
 * \f[
 *   \int \int \phi^n_{i, l_1}(x) \, K(x - y) \, \phi^n_{j, l_0}(y) \, dx \, dy
 * \f]
 * where \f$ l_1 \f$ is the box of the output function (direction 1 of the operator tree) and \f$ l_0 \f$ that of the
 * input function (direction 0). They depend only on \f$ l_1 - l_0 \f$. The kernel is given as a @ref FunctionTree, with
 * scaling functions of order 2k+1. The integrals of products of three scaling functions are tabulated in
 * @ref CrossCorrelation. The matrix elements are therefore obtained by multiplying these matrices with the scaling
 * coefficients of two neighbouring nodes of the kernel. The result is transformed to the components T, B, C and A of
 * the operator node.
 *
 * The calculator is used by the @ref ConvolutionOperator for each term of the kernel.
 *
 * @note Only implemented for uniform scaling factors.
 */
class CrossCorrelationCalculator final : public TreeCalculator<2> {
public:
    /**
     * @brief Construct the calculator for a given kernel
     * @param[in,out] k Kernel, must exist as long as the calculator. Missing nodes are generated
     */
    CrossCorrelationCalculator(FunctionTree<1> &k)
            : kernel(&k) {}

private:
    FunctionTree<1> *kernel; ///< Kernel of the convolution

    /**
     * @brief Compute one node of the operator tree
     * @param[in,out] node Operator node
     */
    void calcNode(MWNode<2> &node) override;

    /**
     * @brief Compute the matrix elements for the four children of a node
     * @param[in,out] node Operator node
     * @param[in,out] ccc Cache with the cross-correlation matrices for the type of the scaling basis, which are loaded
     * if necessary
     *
     * @details The matrix elements are stored as scaling coefficients of the children, before the transform to the node
     * itself.
     */
    template <int T> void applyCcc(MWNode<2> &node, CrossCorrelationCache<T> &ccc);
};

} // namespace mrcpp
