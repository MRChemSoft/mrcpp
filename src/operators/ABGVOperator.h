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

#include "DerivativeOperator.h"

namespace mrcpp {

/**
 * @class ABGVOperator
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief Derivative operator as defined by Alpert, Beylkin, Gines and Vozovoi, J Comp Phys 182, 149-190 (2002)
 *
 * @details The first derivative is defined by integration by parts in each box. This requires the values of the function at
 * the boundaries of the box. Since the multiwavelet representation is discontinuous there, the value can be taken from the
 * box itself, from the neighbour, or as an average of the two. This is chosen with the parameters a and b:
 * \f[
 *   f(x_{right}) = (1-a) \, f_{box} + a \, f_{neighbour} , \qquad f(x_{left}) = (1-b) \, f_{box} + b \, f_{neighbour}
 * \f]
 * At the edge of a non-periodic world the missing neighbour counts as zero, in a periodic world it is the periodic image. The
 * matrix elements are computed by the @ref ABGVCalculator.
 *
 * @note This is the recommended derivative operator for functions with cusps or discontinuities. The @ref BSOperator is
 * recommended for smooth functions.
 */
template <int D> class ABGVOperator final : public DerivativeOperator<D> {
public:
    /**
     * @brief Construct the operator for given boundary parameters
     * @param[in] mra MRA of the functions the operator is applied to
     * @param a Weight of the neighbour for the value at the right boundary of a box
     * @param b Weight of the neighbour for the value at the left boundary of a box
     *
     * @details Common choices are:
     * - a = 0.0, b = 0.0: strictly local, only the box itself is used
     * - a = 0.5, b = 0.5: semi-local central difference
     * - a = 1.0, b = 0.0: semi-local forward difference
     */
    ABGVOperator(const MultiResolutionAnalysis<D> &mra, double a, double b);
    ABGVOperator(const ABGVOperator &oper) = delete;
    ABGVOperator &operator=(const ABGVOperator &oper) = delete;

protected:
    /**
     * @brief Construct the operator tree
     * @param a Weight of the neighbour for the value at the right boundary of a box
     * @param b Weight of the neighbour for the value at the left boundary of a box
     */
    void initialize(double a, double b);
};

} // namespace mrcpp
