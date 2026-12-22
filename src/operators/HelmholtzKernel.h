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
 * @class HelmholtzKernel
 *
 * @brief Gaussian expansion of the kernel exp(-mu r)/r in three dimensions
 *
 * @details The expansion is obtained from an integral over Gaussians:
 * \f[
 *   \frac{e^{-\mu r}}{r} = \frac{2}{\sqrt{\pi}} \int_{-\infty}^\infty
 *   \exp \left( -r^2 e^{2s} - \frac{\mu^2}{4} e^{-2s} + s \right) ds
 * \f]
 * The integral is truncated and evaluated with the trapezoidal rule. Each point \f$ s_m \f$ gives one Gaussian with the
 * exponent \f$ \beta_m = e^{2 s_m} \f$ and the coefficient
 * \f[
 *   \alpha_m = h \, \frac{2}{\sqrt{\pi}} \, \exp \left( - \frac{\mu^2}{4} e^{-2 s_m} + s_m \right)
 * \f]
 * where h is the distance between the points. The first and the last coefficient are divided by two. The kernel is used by
 * the @ref HelmholtzOperator.
 */
class HelmholtzKernel final : public GaussExp<1> {
public:
    /**
     * @brief Construct the expansion for a given range of distances
     * @param mu Exponential parameter \f$ \mu > 0 \f$
     * @param epsilon Precision, determines the integration limits and the distance between the points
     * @param r_min Smallest distance
     * @param r_max Largest distance
     *
     * @details The expansion is constructed for the range from r_min/r_max to 1 and then scaled with @p r_max. The number of
     * Gaussians increases when the precision becomes tighter or the range becomes larger. Aborts if it exceeds
     * `MaxSepRank`.
     */
    HelmholtzKernel(double mu, double epsilon, double r_min, double r_max);
};

} // namespace mrcpp
