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

#pragma GCC system_header
#include <Eigen/Core>

#include "TreeCalculator.h"

namespace mrcpp {

/**
 * @class BSCalculator
 *
 * @brief Calculator for the operator tree of the B-spline derivative
 *
 * @details The matrix elements between the scaling functions of two boxes are nonzero only for the same box and the two
 * neighbours. They are tabulated for boxes of size one, separately for each available polynomial order, and are read
 * from file. For a node of the operator tree at scale n they are multiplied by \f$ 2^{p(n+1)} \f$, where p is the order
 * of the derivative. The result is transformed to the components T, B, C and A of the operator node.
 *
 * The calculator is used by the @ref BSOperator.
 */
class BSCalculator final : public TreeCalculator<2> {
public:
    /**
     * @brief Construct the calculator, and read the matrix elements
     * @param[in] basis Scaling basis of the functions
     * @param n Order of the derivative (1, 2 or 3), aborts for other values
     */
    explicit BSCalculator(const ScalingBasis &basis, int n);

private:
    const int diff_order; ///< Order of the derivative
    Eigen::MatrixXd S_m1; ///< Matrix elements for the input box to the right of the output box
    Eigen::MatrixXd S_0;  ///< Matrix elements within the same box
    Eigen::MatrixXd S_p1; ///< Matrix elements for the input box to the left of the output box

    /**
     * @brief Compute one node of the operator tree
     * @param[in,out] node Operator node
     */
    void calcNode(MWNode<2> &node);

    /**
     * @brief Read the matrix elements for the type and order of the scaling basis from file
     * @param[in] basis Scaling basis
     * @param n Order of the derivative as character, part of the file name
     *
     * @details The files are in the same directory as those of @ref MWFilter.
     */
    void readSMatrix(const ScalingBasis &basis, char n);
};

} // namespace mrcpp
