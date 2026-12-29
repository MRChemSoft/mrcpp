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

#include "ConvolutionOperator.h"

namespace mrcpp {

/**
 * @class HeatOperator
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief Convolution with the heat kernel
 *
 * @details The operator \f$ \exp ( t \nabla^2 ) \f$ gives the solution of the heat equation
 * \f$ \partial_t u = \nabla^2 u \f$ at the time t from the function at the time 0. It is a convolution with a single Gaussian
 * (@ref HeatKernel):
 * \f[
 *   \exp \left( t \nabla^2 \right) f(r) = \frac{1}{(4 \pi t)^{D/2}}
 *   \int \exp \left( - \frac{|r-r'|^2}{4t} \right) f(r') \, dr' , \qquad t > 0
 * \f]
 */
template <int D> class HeatOperator final : public ConvolutionOperator<D> {
public:
    /**
     * @brief Construct the operator for a given time
     * @param[in] mra MRA of the functions the operator is applied to
     * @param t Time, larger than zero
     * @param prec Build precision
     *
     * @details The Gaussian is projected with the precision @p prec / 10, the operator tree is built with @p prec.
     *
     * @warning Not for periodic worlds. Use the constructor with @p root and @p reach there.
     */
    HeatOperator(const MultiResolutionAnalysis<D> &mra, double t, double prec);

    /**
     * @brief Construct the operator for a given time, with given root scale and reach
     * @param[in] mra MRA of the functions the operator is applied to
     * @param t Time, larger than zero
     * @param prec Build precision
     * @param root Root scale of the operator
     * @param reach Largest distance at the root scale in number of boxes
     *
     * @details Used for periodic worlds. The input function is taken from the world box and its periodic images, within the world
     * box enlarged by the factor @p reach at the scale @p root. A larger reach or a coarser root scale includes more images.
     *
     * The Gaussian is projected with the precision @p prec / 100, the operator tree is built with @p prec.
     */
    HeatOperator(const MultiResolutionAnalysis<D> &mra, double t, double prec, int root, int reach = 1);
    HeatOperator(const HeatOperator &oper) = delete;
    HeatOperator &operator=(const HeatOperator &oper) = delete;
};

} // namespace mrcpp
