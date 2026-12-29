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
 * @class IdentityConvolution
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief Convolution with an approximation of the delta function
 *
 * @details The kernel of the identity operator is the delta function. The @ref IdentityKernel approximates it
 * by a single narrow Gaussian with the integral 1:
 * \f[
 *   \delta(r-r') \approx \left( \frac{\beta}{\pi} \right)^{D/2} \exp \left( -\beta |r-r'|^2 \right)
 * \f]
 * The operator thus smooths a function slightly, and approaches the identity when the exponent \f$ \beta \f$ increases. The
 * exponent is determined by the build precision.
 */
template <int D> class IdentityConvolution final : public ConvolutionOperator<D> {
public:
    /**
     * @brief Construct the operator with the exponent \f$ \beta = \sqrt{10/prec} \f$
     * @param[in] mra MRA of the functions the operator is applied to
     * @param prec Build precision
     *
     * @warning Not for periodic worlds. Use the constructor with @p root and @p reach there.
     */
    IdentityConvolution(const MultiResolutionAnalysis<D> &mra, double prec);

    /**
     * @brief Construct the operator with the exponent \f$ \beta = \sqrt{100/prec} \f$, and given root scale and reach
     * @param[in] mra MRA of the functions the operator is applied to
     * @param prec Build precision
     * @param root Root scale of the operator
     * @param reach Largest distance at the root scale in number of boxes
     *
     * @details Used for periodic worlds, where the root scale can be coarser than that of the world.
     */
    IdentityConvolution(const MultiResolutionAnalysis<D> &mra, double prec, int root, int reach = 1);
    IdentityConvolution(const IdentityConvolution &oper) = delete;
    IdentityConvolution &operator=(const IdentityConvolution &oper) = delete;
};

} // namespace mrcpp
