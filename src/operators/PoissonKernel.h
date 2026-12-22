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

#include "functions/GaussExp.h"

namespace mrcpp {

/**
 * @class PoissonKernel
 *
 * @brief Gaussian expansion of the kernel 1/r in three dimensions
 *
 * @details The expansion is obtained from an integral over Gaussians:
 * \f[
 *   \frac{1}{r} = \frac{2}{\sqrt{\pi}} \int_0^\infty e^{-r^2 t^2} \, dt , \qquad t = 2 \ln \left( 1 + e^{\sinh s} \right)
 * \f]
 * With the new variable s the integrand decays fast in both directions. The integral is truncated and evaluated with the
 * trapezoidal rule. Each point \f$ s_m \f$ gives one Gaussian with the exponent \f$ \beta_m = t_m^2 \f$ and the coefficient
 * \f[
 *   \alpha_m = h \, \frac{4}{\sqrt{\pi}} \, \frac{\cosh s_m}{1 + e^{-\sinh s_m}}
 * \f]
 * where h is the distance between the points. The first and the last coefficient are divided by two. These values hold for
 * distances in units of the largest distance r_max. The stored exponents are divided by r_max^2 and the coefficients by r_max.
 *
 * The expansion approximates 1/r only between the smallest and the largest distance, and it is finite at r = 0. The kernel is
 * used by the @ref PoissonOperator. It is stored as a one-dimensional
 * expansion in r, as required by the @ref ConvolutionOperator.
 */
class PoissonKernel final : public GaussExp<1> {
public:
    /**
     * @brief Construct the expansion for a given range of distances
     * @param epsilon Precision, determines the integration limits and the distance between the points
     * @param r_min Smallest distance, larger than zero
     * @param r_max Largest distance
     *
     * @details The expansion is constructed for the range from r_min/r_max to 1 and then scaled. The number of
     * Gaussians increases when the precision becomes tighter or the range becomes larger. Aborts if it exceeds
     * `MaxSepRank`.
     */
    PoissonKernel(double epsilon, double r_min, double r_max);
};

} // namespace mrcpp
