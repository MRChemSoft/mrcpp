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
 * @class ABGVCalculator
 *
 * @brief Calculator for the operator tree of the derivative operator by Alpert, Beylkin, Gines and Vozovoi
 *
 * @details The derivative in a box [0,1] is defined by integration by parts with the scaling functions:
 * \f[
 *   \int_0^1 \phi_i(x) \, f'(x) \, dx = \phi_i(1) \, f(1) - \phi_i(0) \, f(0) - \int_0^1 \phi_i'(x) \, f(x) \, dx
 * \f]
 * The boundary value f(1) is the weighted average of the values from this box and from its right neighbour, with the weights
 * 1-a and a. The value f(0) is that from this box and from its left neighbour, with the weights 1-b and b.
 *
 * For a node of the operator tree at scale n the matrix elements are multiplied by \f$ 2^{n+1} \f$, and transformed to the
 * components T, B, C and A of the operator node. The calculator is used by the @ref ABGVOperator.
 */
class ABGVCalculator final : public TreeCalculator<2> {
public:
    /**
     * @brief Construct the calculator for given boundary parameters
     * @param[in] basis Scaling basis of the functions
     * @param a Weight of the right neighbour for the value at the right boundary
     * @param b Weight of the left neighbour for the value at the left boundary
     */
    ABGVCalculator(const ScalingBasis &basis, double a, double b);

private:
    const double A;            ///< Weight a of the right neighbour for the value at the right boundary
    const double B;            ///< Weight b of the left neighbour for the value at the left boundary
    Eigen::MatrixXd K;         ///< Integrals \f$ \int_0^1 \phi_i'(x) \, \phi_j(x) \, dx \f$
    Eigen::VectorXd valueZero; ///< Values of the scaling functions at x = 0
    Eigen::VectorXd valueOne;  ///< Values of the scaling functions at x = 1

    /**
     * @brief Compute one node of the operator tree
     * @param[in,out] node Operator node
     */
    void calcNode(MWNode<2> &node) override;

    /**
     * @brief Compute the matrix @ref K
     * @param[in] basis Scaling basis of the functions
     */
    void calcKMatrix(const ScalingBasis &basis);

    /**
     * @brief Compute the values of the scaling functions at the boundaries
     * @param[in] basis Scaling basis of the functions
     */
    void calcValueVectors(const ScalingBasis &basis);
};

} // namespace mrcpp
