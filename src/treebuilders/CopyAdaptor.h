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

namespace mrcpp {

/**
 * @class CopyAdaptor
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Adaptor that splits nodes such that the grid contains the grids of one or several other trees
 *
 * @details The criterion uses only the grids of the other trees, not their coefficients. With a band width the grid is
 * extended to the neighbours of their nodes along each axis, but not to the diagonal ones. This is used for the
 * derivative operators, where the result can be nonzero in the boxes next to those of the input function.
 */
template <int D, typename T> class CopyAdaptor final : public TreeAdaptor<D, T> {
public:
    /**
     * @brief Construct the adaptor for the grid of one tree
     * @param[in] t Tree with the grid, must exist as long as the adaptor
     * @param ms Maximum scale of the tree, see @ref TreeAdaptor
     * @param[in] bw Band width in each direction, D values are copied (`nullptr`: zero)
     */
    CopyAdaptor(FunctionTree<D, T> &t, int ms, int *bw);

    /**
     * @brief Construct the adaptor for the union of the grids of several trees
     * @param[in] t Trees with the grids. The vector is copied, the trees must exist as long as the adaptor
     * @param ms Maximum scale of the tree, see @ref TreeAdaptor
     * @param[in] bw Band width in each direction, D values are copied (`nullptr`: zero)
     */
    CopyAdaptor(FunctionTreeVector<D, T> &t, int ms, int *bw);

private:
    int bandWidth[D];                  ///< Band width in each direction
    FunctionTreeVector<D, T> tree_vec; ///< Trees with the grids

    /**
     * @brief Store the band width
     * @param[in] bw Band width in each direction (`nullptr`: zero)
     */
    void setBandWidth(int *bw);

    /**
     * @brief Check if a child of the node exists in one of the other trees
     * @param[in] node Node to be tested
     * @return True if one of the trees has a node at the position of one of the children, or shifted from it along one
     * axis by at most the band width
     */
    bool splitNode(const MWNode<D, T> &node) const override;
};

} // namespace mrcpp
