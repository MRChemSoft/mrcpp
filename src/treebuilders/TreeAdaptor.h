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
#include "trees/MWNode.h"

namespace mrcpp {

/**
 * @class TreeAdaptor
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Base class for the refinement of a tree
 *
 * @details The derived classes define the criterion for a single node, in the function @ref splitNode. The
 * @ref TreeBuilder calls @ref splitNodeVector for all nodes of one iteration.
 *
 * The maximum scale limits the refinement, independent of the criterion. The finest new nodes have scale maxScale - 1,
 * since their wavelets already have the resolution of the maximum scale.
 */
template <int D, typename T> class TreeAdaptor {
public:
    /**
     * @brief Construct the adaptor for a given maximum scale
     * @param ms Maximum scale, nodes are split only if their scale is at most ms - 2
     */
    TreeAdaptor(int ms)
            : maxScale(ms) {}
    virtual ~TreeAdaptor() = default;

    void setMaxScale(int ms) { this->maxScale = ms; } ///< @brief Set the maximum scale

    /**
     * @brief Split the nodes that fulfill the criterion
     * @param[in,out] out The new nodes are appended to this vector
     * @param[in,out] inp Nodes to be tested
     *
     * @details The nodes are tested one after the other by the calling thread. The children are created with memory for
     * the coefficients, but without values. Nodes that already have children, also generated ones, are skipped. The end
     * node table of the tree is not updated, see @ref MWTree::resetEndNodeTable.
     *
     * Nodes with a scale above maxScale - 2 are never split. If @ref reportMaxScaleReached is true, the criterion is
     * tested for them as well, and those that fulfill it are counted.
     *
     * @return Number of nodes that fulfill the criterion, but were not split because of the maximum scale. Zero if
     * @ref reportMaxScaleReached is false
     *
     * @warning Must not be called by several threads for the same tree.
     */
    int splitNodeVector(MWNodeVector<D, T> &out, MWNodeVector<D, T> &inp) const {
        int nRefused = 0;
        for (size_t n = 0; n < inp.size(); n++) {
            MWNode<D, T> &node = *inp[n];
            // Can be BranchNode in operator application
            if (node.isBranchNode()) continue;
            if (node.getScale() + 2 > this->maxScale) {
                if (reportMaxScaleReached() and splitNode(node)) nRefused++;
                continue;
            }
            if (splitNode(node)) {
                node.createChildren(true);
                for (int i = 0; i < node.getNChildren(); i++) out.push_back(&node.getMWChild(i));
            }
        }
        return nRefused;
    }

protected:
    int maxScale; ///< Maximum scale, nodes are split only if their scale is at most maxScale - 2

    /**
     * @brief Check if a node must be split
     * @param[in] node Node to be tested
     * @return True if the node must be split
     */
    virtual bool splitNode(const MWNode<D, T> &node) const = 0;

    /**
     * @brief Tell if the nodes that cannot be split because of the maximum scale are counted
     *
     * @details Meant for adaptors with a criterion that depends on the function, where such a node means that the
     * requested precision is not reached. @ref splitNode is then also called for nodes that are not split, so it must
     * not change the tree that is built.
     *
     * @return True if @ref splitNodeVector counts these nodes, false in this base class
     */
    virtual bool reportMaxScaleReached() const { return false; }
};

} // namespace mrcpp
