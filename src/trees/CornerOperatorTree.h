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

#include "OperatorTree.h"

namespace mrcpp {

/** @class CornerOperatorTree
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Special case of the OperatorTree class
 *
 * @details Tree structure of operators having corner matrices
 * \f$ A, B, C \f$ in the non-standard form.
 */
template <typename T = double> class CornerOperatorTree final : public OperatorTree<T> {
public:
    /// Inherit the valid constructor from OperatorTree.
    using OperatorTree<T>::OperatorTree;

    CornerOperatorTree(const CornerOperatorTree<T> &tree) = delete;
    CornerOperatorTree<T> &operator=(const CornerOperatorTree<T> &tree) = delete;
    ~CornerOperatorTree() override = default;

    /** 
     * @brief Calculates band widths of the non-standard form matrices
     * @param prec Precision used for thresholding (negative: the norm precision of the tree)
     *
     * @details For each depth and each matrix \f$ T, A, B \f$ and \f$ C \f$ two distances to the diagonal
     * are stored: the largest one with a considerable value as the band width, and the smallest one as the inner
     * edge, below which the corner matrices vanish. Considerable means a component norm above prec/10, but
     * at least above `MachinePrec`, at every depth.
     *
     * @note Call @ref setupOperNodeCache first.
     */
    void calcBandWidth(double prec = -1.0) override;

    /** 
     * @brief Checks if the distance to diagonal lies outside the band of considerable values
     * @param oTransl distance to diagonal
     * @param o_depth depth in the operator tree, counted from its root scale
     * @param idx index corresponding to one of the matrices \f$ A, B, C \f$ or \f$ T \f$,
     * from 0 for \f$ T \f$ to 3 for \f$ A \f$ (see @ref OperatorNode::getComponent)
     *
     * @returns True if @p oTransl is larger than the band width or, for \f$ A, B, C \f$, smaller than
     * the inner edge (close to diagonal), and False otherwise.
     */
    bool isOutsideBand(int oTransl, int o_depth, int idx) override;

private:
    /// Smallest distance to the diagonal with a considerable value, per depth and component
    Eigen::MatrixXi innerWidth;
};

} // namespace mrcpp
