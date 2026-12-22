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
 * @class PHOperator
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief Derivative operator based on the smoothing derivative of
 * <a href="http://www.holoborodko.com/pavel/numerical-methods/numerical-derivative/smooth-low-noise-differentiators/">
 * Pavel Holoborodko</a>
 *
 * @details Derivative operator of order one or two. Each box couples to its two neighbours in the direction of the
 * derivative. At the edge
 * of a non-periodic world the missing neighbour counts as zero, in a periodic world it is the periodic image.
 * The matrix elements are read from file by the @ref PHCalculator.
 *
 * @note This is a proof of concept, not recommended for practical calculations. Use the @ref ABGVOperator for functions with
 * cusps and the @ref BSOperator for smooth functions.
 */
template <int D> class PHOperator final : public DerivativeOperator<D> {
public:
    /**
     * @brief Construct the operator for a given order of the derivative
     * @param[in] mra MRA of the functions the operator is applied to
     * @param order Order of the derivative (1 or 2), aborts for other values
     */
    PHOperator(const MultiResolutionAnalysis<D> &mra, int order);
    PHOperator(const PHOperator &oper) = delete;
    PHOperator &operator=(const PHOperator &oper) = delete;

protected:
    void initialize(); ///< @brief Construct the operator tree
};

} // namespace mrcpp
