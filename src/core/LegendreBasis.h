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

#include <Eigen/Dense>

#include "ScalingBasis.h"

namespace mrcpp {

/**
 * @class LegendreBasis
 *
 * @brief Legendre scaling functions as defined by Alpert, SIAM J Math Anal 24 (1), 246 (1993)
 *
 * @details The scaling functions are the normalized Legendre polynomials, shifted to the unit interval:
 * \f[
 *   \phi_j(x) = \sqrt{2j+1} \, P_j(2x-1) , \quad x \in [0,1] , \quad j = 0, \ldots, k
 * \f]
 * where \f$ P_j \f$ are the standard Legendre polynomials. Function j has degree j. Only the first one has a nonzero
 * integral. The transformations between coefficients and values in the quadrature points are dense matrices.
 *
 * This is the only basis supported by the @ref TimeEvolutionOperator. The integral of a function over a node is given by
 * a single coefficient, see @ref FunctionNode::integrate.
 */
class LegendreBasis final : public ScalingBasis {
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
    LegendreBasis(int k)
            : ScalingBasis(k, Legendre) {
        initScalingBasis();
        calcQuadratureValues();
        calcCVMaps();
    }

private:
    void initScalingBasis();     ///< @brief Create the normalized Legendre polynomials
    void calcQuadratureValues(); ///< @brief Evaluate the scaling functions in the quadrature points, sets @ref quadVals
    void calcCVMaps();           ///< @brief Set @ref vcMap from the quadrature rule, and @ref cvMap as its numerical inverse
};

} // namespace mrcpp
