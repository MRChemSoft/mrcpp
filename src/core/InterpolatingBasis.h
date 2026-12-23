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

#include "ScalingBasis.h"

namespace mrcpp {

/**
 * @class InterpolatingBasis
 *
 * @brief Interpolating scaling functions as defined by Alpert et al., J Comp Phys 182, 149-190 (2002)
 *
 * @details Each scaling function belongs to one of the K = k+1 Gauss-Legendre points \f$ x_j \f$ on the unit interval,
 * and vanishes in all the others:
 * \f[
 *   \phi_j(x) = \sqrt{w_j} \sum_{m=0}^k \phi^L_m(x_j) \phi^L_m(x) , \quad x \in [0,1] , \quad j = 0, \ldots, k ,
 *   \qquad \phi_j(x_i) = \frac{\delta_{ij}}{\sqrt{w_j}}
 * \f]
 * where \f$ w_j \f$ are the quadrature weights and \f$ \phi^L_m \f$ the functions of the @ref LegendreBasis. The
 * functions span the same space as the Legendre basis, and all of them have degree k. A coefficient is the function
 * value in the corresponding point times \f$ \sqrt{w_j} \f$, so the transformations between coefficients and values
 * are diagonal matrices.
 *
 * This is the basis of a @ref MultiResolutionAnalysis that is constructed from a polynomial order.
 */
class InterpolatingBasis final : public ScalingBasis {
public:
    /**
     * @brief Construct the basis and its transformation matrices
     * @param k Polynomial order, aborts if negative
     *
     * @details Also loads the quadrature rule with k+1 points into the @ref QuadratureCache.
     *
     * @warning Not thread safe: fills the global caches of Legendre polynomials and quadrature rules. Construct the
     * basis outside parallel regions.
     */
    InterpolatingBasis(int k)
            : ScalingBasis(k, Interpol) {
        initScalingBasis();
        calcQuadratureValues();
        calcCVMaps();
    }

private:
    void initScalingBasis();     ///< @brief Create the interpolating polynomials as sums of Legendre polynomials
    void calcQuadratureValues(); ///< @brief Set @ref quadVals to the identity matrix
    void calcCVMaps();           ///< @brief Set the diagonals of @ref cvMap (\f$ 1/\sqrt{w_j} \f$) and @ref vcMap (\f$ \sqrt{w_j} \f$)
};

} // namespace mrcpp
