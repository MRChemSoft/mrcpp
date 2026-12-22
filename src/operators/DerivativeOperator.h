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

#include "MWOperator.h"

namespace mrcpp {

/**
 * @class DerivativeOperator
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief Base class for the derivative operators
 *
 * @details A derivative operator consists of a single @ref OperatorTree, which represents the derivative in one dimension. The
 * direction is chosen when the operator is applied with `mrcpp::apply`. In the other directions the function is not changed.
 *
 * The derived classes construct the operator tree in different ways:
 * - @ref ABGVOperator by integration by parts with boundary values, for the first derivative of functions with discontinuities
 *   or cusps
 * - @ref BSOperator from tabulated matrices, for smooth functions and also for higher derivatives
 * - @ref PHOperator from tabulated matrices, as proof of concept
 *
 * @note Unlike for the @ref ConvolutionOperator, no precision is needed to apply these operators: the grid of the result follows
 * from the grid of the input function.
 *
 * @warning Construct operators outside of parallel regions. The constructors use OpenMP themselves and load caches.
 */
template <int D> class DerivativeOperator : public MWOperator<D> {
public:
    /**
     * @brief Construct an operator without operator tree
     * @param[in] mra MRA of the functions the operator is applied to
     * @param root Root scale of the operator
     * @param reach Largest distance at the root scale in number of boxes (-10: determined by the world box)
     */
    DerivativeOperator(const MultiResolutionAnalysis<D> &mra, int root, int reach = 1)
            : MWOperator<D>(mra, root, reach) {}

    DerivativeOperator(const DerivativeOperator &oper) = delete;
    DerivativeOperator &operator=(const DerivativeOperator &oper) = delete;
    ~DerivativeOperator() override = default;

    int getOrder() const { return order; } ///< @return Order of the derivative

protected:
    int order{1}; ///< Order of the derivative, changed by derived classes for higher derivatives
};

} // namespace mrcpp
