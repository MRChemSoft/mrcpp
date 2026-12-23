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
 * @class DerivativeConvolution
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief Convolution with an approximation of the derivative of the delta function
 *
 * @details The derivative of a function of one variable can be written as a convolution, with the derivative of the delta function as
 * kernel. The @ref DerivativeKernel approximates the delta function by a narrow Gaussian:
 * \f[
 *   \frac{d}{dx} \delta(x-x') \approx \frac{d}{dx} \sqrt{\frac{\beta}{\pi}} \exp \left( -\beta (x-x')^2 \right)
 * \f]
 *
 * @note This is NOT the recommended derivative operator for practical calculations, it is a proof-of-concept operator. Use
 * the @ref ABGVOperator for functions with cusps and the @ref BSOperator for smooth functions.
 */
template <int D> class DerivativeConvolution final : public ConvolutionOperator<D> {
public:
    /**
     * @brief Construct the operator with the exponent \f$ \beta = 10/prec \f$
     * @param[in] mra MRA of the functions the operator is applied to
     * @param prec Build precision
     *
     * @warning Not for periodic worlds. Use the constructor with @p root and @p reach there.
     */
    DerivativeConvolution(const MultiResolutionAnalysis<D> &mra, double prec);

    /**
     * @brief Construct the operator with the exponent \f$ \beta = 100/prec \f$, and given root scale and reach
     * @param[in] mra MRA of the functions the operator is applied to
     * @param prec Build precision
     * @param root Root scale of the operator
     * @param reach Largest distance at the root scale in number of boxes
     *
     * @details Used for periodic worlds, where the root scale can be coarser than that of the world.
     */
    DerivativeConvolution(const MultiResolutionAnalysis<D> &mra, double prec, int root, int reach);
    DerivativeConvolution(const DerivativeConvolution &oper) = delete;
    DerivativeConvolution &operator=(const DerivativeConvolution &oper) = delete;
};

} // namespace mrcpp
