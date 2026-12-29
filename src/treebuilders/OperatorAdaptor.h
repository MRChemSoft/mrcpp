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

#include "WaveletAdaptor.h"

namespace mrcpp {

/**
 * @class OperatorAdaptor
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Adaptor that splits the nodes of an operator tree that have wavelet components
 *
 * @details Used for the convolution operators. Since these are translation invariant, only nodes with at least one
 * translation equal to zero are split. The precision enters only through the component norms (@ref OperatorNode). They
 * are set to zero below a threshold given by the precision of the tree and the depth of the node.
 */
template <typename T = double> class OperatorAdaptor final : public WaveletAdaptor<2, T> {
public:
    /**
     * @brief Construct the adaptor
     * @param pr Precision, not used in the criterion
     * @param ms Maximum scale of the tree, see @ref TreeAdaptor
     * @param ap True: absolute precision, not used in the criterion
     */
    OperatorAdaptor(double pr, int ms, bool ap = false)
            : WaveletAdaptor<2, T>(pr, ms, ap) {}

protected:
    /**
     * @brief Check if a node must be split
     * @param[in] node Node to be tested
     * @return True if one of the translations is zero, and at least one of the components A, B and C has a nonzero norm
     */
    bool splitNode(const MWNode<2, T> &node) const override {
        const auto &idx = node.getNodeIndex();
        bool chkTransl = (idx[0] == 0 or idx[1] == 0);

        bool chkCompNorm = false;
        for (int i = 1; i < 4; i++) {
            if (node.getComponentNorm(i) > 0.0) chkCompNorm = true;
        }

        return chkTransl and chkCompNorm;
    }
    bool reportMaxScaleReached() const override { return false; } ///< @return False: operator trees reach the maximum scale by design
};

} // namespace mrcpp
