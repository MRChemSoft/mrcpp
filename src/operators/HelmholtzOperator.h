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
 * @class HelmholtzOperator
 *
 * @brief Convolution with the Green's function of the bound-state Helmholtz equation
 *
 * @details The operator computes the convolution
 * \f[
 *   g(r) = \int \frac{e^{-\mu |r-r'|}}{|r-r'|} \, f(r') \, dr'
 * \f]
 * This is the solution of the equation \f$ (-\nabla^2 + \mu^2) g = 4 \pi f \f$. To make the operator separable in the
 * Cartesian directions, the kernel is approximated by a sum of Gaussians (@ref HelmholtzKernel):
 * \f[
 *   \frac{e^{-\mu |r-r'|}}{|r-r'|} \approx \sum_{m=1}^M \alpha_m \exp \left( - \beta_m |r-r'|^2 \right)
 * \f]
 *
 * @note The factor \f$ 1/(4\pi) \f$ is not included in the kernel.
 */
class HelmholtzOperator final : public ConvolutionOperator<3> {
public:
    /**
     * @brief Construct the operator for distances up to the diagonal of the world box
     * @param[in] mra MRA of the functions the operator is applied to
     * @param m Exponential parameter \f$ \mu > 0 \f$
     * @param prec Build precision
     *
     * @details The Gaussian expansion is constructed with the precision @p prec / 10, the operator trees with @p prec.
     * Aborts if @p m is not positive and finite, or if the number of Gaussians is not between 1 and `MaxSepRank`
     * (@ref HelmholtzKernel).
     *
     * @warning Not for periodic worlds. Use the constructor with @p root and @p reach there.
     */
    HelmholtzOperator(const MultiResolutionAnalysis<3> &mra, double m, double prec);

    /**
     * @brief Construct the operator with given root scale and reach
     * @param[in] mra MRA of the functions the operator is applied to
     * @param m Exponential parameter \f$ \mu > 0 \f$
     * @param prec Build precision
     * @param root Root scale of the operator
     * @param reach Largest distance at the root scale in number of boxes
     *
     * @details Used for periodic worlds. The input function is taken from the world box and its periodic images, within the world
     * box enlarged by the factor @p reach at the scale @p root. A larger reach or a coarser root scale includes more images.
     *
     * The Gaussian expansion is constructed with the precision @p prec / 100, the operator trees with @p prec.
     * Aborts if @p m is not positive and finite, or if the number of Gaussians is not between 1 and `MaxSepRank`
     * (@ref HelmholtzKernel).
     */
    HelmholtzOperator(const MultiResolutionAnalysis<3> &mra, double m, double prec, int root, int reach = 1);
    HelmholtzOperator(const HelmholtzOperator &oper) = delete;
    HelmholtzOperator &operator=(const HelmholtzOperator &oper) = delete;
};

} // namespace mrcpp
