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

#include <vector>

#include "MRCPP/constants.h"

#include "functions/Polynomial.h"

namespace mrcpp {

/**
 * @class ScalingBasis
 *
 * @brief Base class for the scaling functions on the unit interval
 *
 * @details A scaling basis of order k consists of K = k+1 polynomials \f$ \phi_0, \ldots, \phi_k \f$ of degree up to
 * k, which are orthonormal on [0,1] and zero outside. The scaling functions at scale n and translation l are
 * \f$ \phi^n_{jl}(x) = 2^{n/2} \phi_j(2^n x - l) \f$ (for a world without scaling factors).
 *
 * The class stores the polynomials and the two matrices C (@ref cvMap) and V (@ref vcMap), which transform between
 * the coefficients \f$ s_j \f$ of a function and its values \f$ v_i \f$ in the K Gauss-Legendre points \f$ x_i \f$
 * on [0,1]:
 * \f[
 *   v_i = \sum_{j=0}^k s_j \, C_{ji} , \quad C_{ji} = \phi_j(x_i) , \qquad
 *   s_j = \sum_{i=0}^k v_i \, V_{ij} , \quad V_{ij} = w_i \phi_j(x_i)
 * \f]
 * with the quadrature weights \f$ w_i \f$. The matrices are inverses of each other. They are used by
 * @ref MWNode::cvTransform, which also applies the factor for the scale of the child nodes.
 *
 * The derived classes @ref LegendreBasis and @ref InterpolatingBasis fill the polynomials and matrices in their
 * constructors. The user creates one of them and passes it to a @ref MultiResolutionAnalysis, which keeps its own copy
 * and selects the @ref MWFilter of the same type and order (at most `MaxOrder`). The wavelet functions are never
 * constructed, they enter only through this filter.
 */
class ScalingBasis {
public:
    /**
     * @brief Construct a basis without polynomials, all matrices are zero
     * @param k Polynomial order, aborts if negative
     * @param t Type of scaling basis (`Legendre` or `Interpol`)
     */
    ScalingBasis(int k, int t);
    virtual ~ScalingBasis() = default;

    /**
     * @brief Evaluate all scaling functions in a set of points
     * @param[in] r Points, one for each column of @p vals
     * @param[in,out] vals Matrix with K rows, set to \f$ \mathrm{vals}(j,d) = \phi_j(r_d) \f$
     *
     * @details The number of columns of @p vals determines the number of points.
     *
     * @warning @p vals must have K rows. Otherwise an error is printed, but the evaluation continues.
     */
    void evalf(const double *r, Eigen::MatrixXd &vals) const;

    Polynomial &getFunc(int k) { return this->funcs[k]; }               ///< @return Scaling function number k (starting from 0)
    const Polynomial &getFunc(int k) const { return this->funcs[k]; }   ///< @return Scaling function number k (starting from 0)

    int getScalingType() const { return this->type; }           ///< @return Type of scaling basis (`Legendre` or `Interpol`)
    int getScalingOrder() const { return this->order; }         ///< @return Polynomial order k
    int getQuadratureOrder() const { return this->order + 1; }  ///< @return Number of quadrature points, K = k+1

    /**
     * @return The matrix @ref quadVals
     * @note Currently not used. The function values in the quadrature points are given by @ref getCVMap for both bases.
     */
    const Eigen::MatrixXd &getQuadratureValues() const { return this->quadVals; }

    /**
     * @brief Get the matrix that transforms between coefficients and values in the quadrature points
     * @param operation `Forward` (coefficients to values), otherwise values to coefficients
     *
     * @details The input vector stands to the left of the matrix, see the class description and
     * @ref math_utils::apply_filter.
     *
     * @return The K x K matrix @ref cvMap for `Forward`, otherwise @ref vcMap
     */
    const Eigen::MatrixXd &getCVMap(int operation) const;

    bool operator==(const ScalingBasis &basis) const; ///< @return True if type and order are equal
    bool operator!=(const ScalingBasis &basis) const; ///< @return True if type or order differ

    /// @brief Print order and type of the basis
    friend std::ostream &operator<<(std::ostream &o, const ScalingBasis &bas) { return bas.print(o); }

protected:
    const int type;                ///< Type of scaling basis (`Legendre` or `Interpol`)
    const int order;               ///< Polynomial order k
    Eigen::MatrixXd quadVals;      ///< Legendre basis: \f$ \phi_j(x_i) \f$ in row i and column j; interpolating basis: identity
    Eigen::MatrixXd cvMap;         ///< Coefficients to values: \f$ \phi_j(x_i) \f$ in row j and column i
    Eigen::MatrixXd vcMap;         ///< Values to coefficients: \f$ w_i \phi_j(x_i) \f$ in row i and column j
    std::vector<Polynomial> funcs; ///< The K scaling functions, bounded to [0,1]

    /// @brief Print order and type of the basis, returns the output stream
    std::ostream &print(std::ostream &o) const;
};

} // namespace mrcpp
