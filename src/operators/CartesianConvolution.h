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
 * @class CartesianConvolution
 *
 * @brief Convolution defined by a Gaussian expansion times powers of the Cartesian coordinates
 *
 * @details Represents the operators
 * \f[
 *   (T f)(r) = \int K(r - r') f(r') \, dr' , \qquad
 *   K(r) = x^a y^b z^c \sum_{m=1}^M \alpha_m \exp \left( - \beta_m |r|^2 \right) , \qquad a, b, c = 0, 1, 2
 * \f]
 * in three dimensions. The operator trees for all three powers of a coordinate are constructed once. The powers a, b and c can
 * then be changed with @ref setCartesianComponents, without constructing a new operator.
 */
class CartesianConvolution : public ConvolutionOperator<3> {
public:
    /**
     * @brief Construct the operator from a Gaussian expansion, with all powers equal to zero
     * @param[in] mra MRA of the functions the operator is applied to
     * @param[in,out] kernel Gaussian expansion without the powers of the coordinates, the powers of its Gaussians are overwritten
     * @param prec Build precision
     *
     * @details The operator trees are built with the precision @p prec, the Gaussians are projected with @p prec / 10.
     *
     * @warning Not for periodic worlds.
     */
    CartesianConvolution(const MultiResolutionAnalysis<3> &mra, GaussExp<1> &kernel, double prec);
    CartesianConvolution(const CartesianConvolution &oper) = delete;
    CartesianConvolution &operator=(const CartesianConvolution &oper) = delete;
    virtual ~CartesianConvolution() = default;

    /**
     * @brief Choose the powers of the coordinates in the kernel
     * @param x Power a of the x coordinate (0, 1 or 2)
     * @param y Power b of the y coordinate (0, 1 or 2)
     * @param z Power c of the z coordinate (0, 1 or 2)
     *
     * @warning The powers are stored in the operator. Do not change them while the operator is applied.
     */
    void setCartesianComponents(int x, int y, int z);

protected:
    int sep_rank; ///< Number of Gaussians M, the trees for power p start at index p M
};

} // namespace mrcpp
