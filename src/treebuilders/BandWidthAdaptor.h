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

#include "MRCPP/constants.h"
#include "TreeAdaptor.h"

namespace mrcpp {

/**
 * @class BandWidthAdaptor
 *
 * @brief Splits the nodes of an operator tree that lie within a known band width
 *
 * @details Used for the derivative operators, where the largest distance between two coupled boxes is known. Since the operators
 * are translation invariant, only nodes with the first translation equal to zero are split.
 */
class BandWidthAdaptor final : public TreeAdaptor<2> {
public:
    /**
     * @brief Construct the adaptor for a given band width
     * @param bw Band width, the largest distance to the diagonal
     * @param ms Maximum scale of the tree, see @ref TreeAdaptor
     */
    BandWidthAdaptor(int bw, int ms)
            : TreeAdaptor<2>(ms)
            , bandWidth(bw) {}

private:
    const int bandWidth; ///< Largest distance to the diagonal

    /**
     * @brief Check if the children of a node lie within the band width
     * @param[in] node Node to be tested
     * @return True if the first translation is zero, and twice the distance to the diagonal is at most the band width
     */
    bool splitNode(const MWNode<2> &node) const override {
        const auto &idx = node.getNodeIndex();
        int dl = std::abs(idx[0] - idx[1]);
        // Within band width on NEXT scale
        return ((idx[0] == 0) and (2 * dl <= this->bandWidth));
    }
};

} // namespace mrcpp
