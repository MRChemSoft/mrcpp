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

namespace mrcpp {

/**
 * @class DefaultCalculator
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Calculator that marks the nodes as empty
 *
 * @details It is used to build grids without coefficients, and to clear a tree (`build_grid`, `clear_grid`). The
 * memory of the coefficients is kept.
 */
template <int D, typename T> class DefaultCalculator final : public TreeCalculator<D, T> {
public:
    /**
     * @brief Clear all given nodes one after the other, without OpenMP
     * @param[in,out] nodeVec Nodes to be cleared
     */
    void calcNodeVector(MWNodeVector<D, T> &nodeVec) override {
        int nNodes = nodeVec.size();
        for (int n = 0; n < nNodes; n++) { calcNode(*nodeVec[n]); }
    }

private:
    /**
     * @brief Mark the coefficients of a node as not computed, and its square norm and component norms as undefined
     * @param[in,out] node Node to be cleared
     */
    void calcNode(MWNode<D, T> &node) override {
        node.clearHasCoefs();
        node.clearNorms();
    }
};

} // namespace mrcpp
