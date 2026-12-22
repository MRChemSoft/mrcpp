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

#include "trees/MWNode.h"

namespace mrcpp {

/**
 * @class TreeCalculator
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Base class for the calculation of the coefficients of a tree
 *
 * @details The derived classes define how the coefficients of a single node are computed, in the function @ref calcNode. The
 * @ref TreeBuilder calls @ref calcNodeVector for all nodes of one iteration.
 *
 * @warning @ref calcNode is called by several threads at the same time, each with its own node. It must not change common
 * data without protection.
 */
template <int D, typename T> class TreeCalculator {
public:
    TreeCalculator() = default;
    virtual ~TreeCalculator() = default;

    /**
     * @brief Get the nodes that are computed in the first iteration
     * @param[in] tree Tree to be built
     *
     * @return New vector with the end nodes of the tree, must be deleted by the caller
     */
    virtual MWNodeVector<D, T> *getInitialWorkVector(MWTree<D, T> &tree) const { return tree.copyEndNodeTable(); }

    /**
     * @brief Compute the coefficients of all given nodes with several threads, and call `postProcess`
     * @param[in,out] nodeVec Nodes to be computed
     */
    virtual void calcNodeVector(MWNodeVector<D, T> &nodeVec) {
#pragma omp parallel shared(nodeVec) num_threads(mrcpp_get_num_threads())
        {
            int nNodes = nodeVec.size();
#pragma omp for schedule(guided)
            for (int n = 0; n < nNodes; n++) {
                MWNode<D, T> &node = *nodeVec[n];
                calcNode(node);
            }
        }
        postProcess();
    }

protected:
    /**
     * @brief Compute the coefficients of one node
     * @param[in,out] node Node to be computed
     */
    virtual void calcNode(MWNode<D, T> &node) = 0;
    /// @brief Called once after each iteration, does nothing by default
    virtual void postProcess() {}
};

} // namespace mrcpp
