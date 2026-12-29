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

#include "TreeAdaptor.h"
#include "trees/FunctionTreeVector.h"
#include "utils/Printer.h"

namespace mrcpp {

/**
 * @class MultiplicationAdaptor
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Adaptor that splits nodes for the product of two functions, based on the maximum norms of the factors
 *
 * @details The wavelet part of the product is estimated from the largest scaled norms of the two factors, taken over
 * the node at the same position and all its descendants:
 * \f[
 *   w = W_0 S_1 + W_1 S_0 + W_0 W_1
 * \f]
 * where S is the square root of @ref MWNode::getMaxSquareNorm and W that of @ref MWNode::getMaxWSquareNorm. The node is
 * split if w is larger than the precision, unless both factors have a leaf node there. Without generated nodes in the
 * factors the grid does not become finer than theirs.
 *
 * It is used by the function `multiply` if the maximum norms are requested. It does not use the coefficients of the
 * product.
 *
 * @warning Call @ref MWTree::makeMaxSquareNorms for both trees before, as `multiply` does. Otherwise only the node
 * itself is considered, and details below it can be missed.
 */
template <int D, typename T> class MultiplicationAdaptor : public TreeAdaptor<D, T> {
public:
    /**
     * @brief Construct the adaptor for two given factors
     * @param pr Precision, absolute
     * @param ms Maximum scale of the tree, see @ref TreeAdaptor
     * @param[in] t Vector with exactly two trees. The vector is copied, the trees must exist as long as the adaptor
     */
    MultiplicationAdaptor(double pr, int ms, FunctionTreeVector<D, T> &t)
            : TreeAdaptor<D, T>(ms)
            , prec(pr)
            , trees(t) {}
    ~MultiplicationAdaptor() override = default;

protected:
    double prec;                            ///< Precision, absolute
    mutable FunctionTreeVector<D, T> trees; ///< The two factors

    /**
     * @brief Check if the estimated wavelet part of the product is larger than the precision
     * @param[in] node Node of the product
     * @return True if the node must be split
     *
     * @details Missing nodes of the two factors are generated. They stay in these trees until the caller deletes them
     * with @ref FunctionTree::deleteGenerated, as `multiply` does.
     */
    bool splitNode(const MWNode<D, T> &node) const override {
        if (this->trees.size() != 2) MSG_ERROR("Invalid tree vec size: " << this->trees.size());
        auto &pNode0 = get_func(trees, 0).getNode(node.getNodeIndex());
        auto &pNode1 = get_func(trees, 1).getNode(node.getNodeIndex());
        double maxW0 = std::sqrt(pNode0.getMaxWSquareNorm());
        double maxW1 = std::sqrt(pNode1.getMaxWSquareNorm());
        double maxS0 = std::sqrt(pNode0.getMaxSquareNorm());
        double maxS1 = std::sqrt(pNode1.getMaxSquareNorm());

        // The wavelet contribution (in the product of node0 and node1) can be approximated as
        double multNorm = maxW0 * maxS1 + maxW1 * maxS0 + maxW0 * maxW1;

        // Note: this never refine deeper than one scale more than input tree grids, because when wavelets are zero
        // for both input trees, multPrec=0 In addition, we force not to refine deeper than input tree grids
        if (multNorm > this->prec and not(pNode0.isLeafNode() and pNode1.isLeafNode())) {
            return true;
        } else {
            return false;
        }
    }
};

} // namespace mrcpp
