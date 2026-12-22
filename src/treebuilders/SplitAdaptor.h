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

namespace mrcpp {

/**
 * @class SplitAdaptor
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Adaptor that splits either all nodes or none
 *
 * @details Used for uniform refinement, and for calculations on a fixed grid.
 */
template <int D, typename T = double> class SplitAdaptor final : public TreeAdaptor<D, T> {
public:
    /**
     * @brief Construct the adaptor
     * @param ms Maximum scale of the tree, see @ref TreeAdaptor
     * @param sp True: split all nodes, false: split no nodes
     */
    SplitAdaptor(int ms, bool sp)
            : TreeAdaptor<D, T>(ms)
            , split(sp) {}

private:
    bool split; ///< True if all nodes are split

    /**
     * @brief Give the same answer for all nodes
     * @param[in] node Not used
     * @return True if all nodes are split
     */
    bool splitNode(const MWNode<D, T> &node) const override { (void)node; return this->split; }
};

} // namespace mrcpp
