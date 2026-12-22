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
 * @class BSOperator
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief B-spline derivative operator as defined by Anderson et al., J Comp Phys X 4, 100033 (2019)
 *
 * @details Derivative operator of order one, two or three. The function is projected onto B-splines before the derivative is
 * taken, which removes the discontinuities between the boxes. Each box couples to its two neighbours in the direction of the
 * derivative. At the edge
 * of a non-periodic world the missing neighbour counts as zero, in a periodic world it is the periodic image.
 * The matrix elements are read from file by the @ref BSCalculator.
 *
 * @note Recommended for smooth functions only. Use the @ref ABGVOperator for functions with cusps or discontinuities.
 */
template <int D> class BSOperator final : public DerivativeOperator<D> {
public:
    /**
     * @brief Construct the operator for a given order of the derivative
     * @param[in] mra MRA of the functions the operator is applied to
     * @param order Order of the derivative (1, 2 or 3), aborts for other values
     */
    explicit BSOperator(const MultiResolutionAnalysis<D> &mra, int order);
    explicit BSOperator(const BSOperator &oper) = delete;
    BSOperator &operator=(const BSOperator &oper) = delete;

protected:
    void initialize(); ///< @brief Construct the operator tree
};

} // namespace mrcpp
