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

#include <Eigen/Core>

#include "functions/RepresentableFunction.h"

namespace mrcpp {

const int MaxGaussOrder = 42;          ///< Maximum number of quadrature points per interval
static const double EPS = 3.0e-12;     ///< Convergence threshold for the Newton steps towards a quadrature point
static const int NewtonMaxIter = 10;   ///< Maximum number of Newton iterations for a quadrature point
static const int MaxQuadratureDim = 7; ///< Maximum dimension for @ref GaussQuadrature::integrate_nd, currently not used

/**
 * @class GaussQuadrature
 *
 * @brief Gauss-Legendre quadrature rule on a finite interval
 *
 * @details The interval [A,B] is divided into m intervals of equal length, with the same number K of quadrature points
 * in each of them. Integrals are approximated as
 * \f[
 *   \int_A^B f(x) \, dx \approx \sum_{i=1}^{mK} w_i f(x_i)
 * \f]
 * The Gauss-Legendre formula is exact if f is a polynomial of degree up to 2K-1 in each interval. All points lie
 * inside the intervals, in ascending order.
 *
 * The points and weights for [-1,1] are computed once in the constructor and kept, so that bounds and number of
 * intervals can be changed later. The rules used for the scaling basis, on [0,1] with a single interval, are kept in
 * the @ref QuadratureCache. MRCPP itself uses only the points and weights, the integrate functions are meant for
 * direct use.
 *
 * @note The order of a quadrature rule is the number of points K. A scaling basis of polynomial order k uses the rule
 * of order k+1.
 */
class GaussQuadrature final {
public:
    /**
     * @brief Construct a quadrature rule
     * @param k Number of quadrature points per interval, from 1 to @ref MaxGaussOrder
     * @param a Lower bound A
     * @param b Upper bound B, must be larger than @p a
     * @param inter Number of intervals, at least 1
     *
     * @warning Invalid arguments are not rejected: an error is printed, but the object must not be used.
     *
     * @warning Not thread safe, see the constructor of @ref LegendrePoly.
     */
    GaussQuadrature(int k, double a = -1.0, double b = 1.0, int inter = 1);

    /**
     * @brief Integrate a function over [A,B]
     * @param[in] func Function to integrate
     * @return The sum \f$ \sum_i w_i f(x_i) \f$
     */
    double integrate(RepresentableFunction<1> &func) const;

    /**
     * @brief Integrate a function over the square [A,B] x [A,B]
     * @param[in] func Function to integrate
     * @return The sum \f$ \sum_{ij} w_i w_j f(x_i, x_j) \f$
     */
    double integrate(RepresentableFunction<2> &func) const;

    /**
     * @brief Integrate a function over the cube [A,B] x [A,B] x [A,B]
     * @param[in] func Function to integrate
     * @return The sum \f$ \sum_{ijk} w_i w_j w_k f(x_i, x_j, x_k) \f$
     */
    double integrate(RepresentableFunction<3> &func) const;

    /**
     * @brief Change the number of intervals and recompute points and weights
     * @param i New number of intervals, at least 1 (otherwise an error is printed)
     */
    void setIntervals(int i);

    /**
     * @brief Change the bounds and recompute points and weights
     * @param a New lower bound A
     * @param b New upper bound B, must be larger than @p a (otherwise an error is printed)
     */
    void setBounds(double a, double b);

    int getIntervals() const { return this->intervals; } ///< @return Number of intervals
    double getUpperBound() const { return this->B; }     ///< @return Upper bound B
    double getLowerBound() const { return this->A; }     ///< @return Lower bound A

    const Eigen::VectorXd &getRoots() const { return this->roots; }                     ///< @return All quadrature points on [A,B]
    const Eigen::VectorXd &getWeights() const { return this->weights; }                 ///< @return The weights of all points on [A,B]
    const Eigen::VectorXd &getUnscaledRoots() const { return this->unscaledRoots; }     ///< @return The K quadrature points on [-1,1]
    const Eigen::VectorXd &getUnscaledWeights() const { return this->unscaledWeights; } ///< @return The K weights on [-1,1]

protected:
    int order;                       ///< Number of quadrature points per interval, K
    double A;                        ///< Lower bound
    double B;                        ///< Upper bound
    int intervals;                   ///< Number of intervals
    int npts;                        ///< Total number of quadrature points
    Eigen::VectorXd roots;           ///< All quadrature points on [A,B]
    Eigen::VectorXd weights;         ///< The weights of all points on [A,B]
    Eigen::VectorXd unscaledRoots;   ///< Quadrature points on [-1,1]
    Eigen::VectorXd unscaledWeights; ///< Weights on [-1,1]

    /**
     * @brief Compute the quadrature points for another interval
     * @param[out] rts Quadrature points, must have room for all points
     * @param a Lower bound
     * @param b Upper bound
     * @param inter Number of intervals
     *
     * @note Currently not used. The points of this object are computed by @ref calcScaledPtsWgts.
     */
    void rescaleRoots(Eigen::VectorXd &rts, double a, double b, int inter = 1) const;

    /// @note Currently not used. The weights of this object are computed by @ref calcScaledPtsWgts.
    void rescaleWeights(Eigen::VectorXd &wgts, double a, double b, int inter = 1) const;

    /// @brief Compute points and weights on [A,B] from those on [-1,1]
    void calcScaledPtsWgts();

    /**
     * @brief Compute points and weights on [-1,1]
     *
     * @details The points are the roots of the Legendre polynomial of degree K. The first half of them is found by
     * Newton iterations, the others follow by symmetry.
     *
     * @return 1 on success, 0 if the iteration does not converge for one of the points
     */
    int calcGaussPtsWgts();

    /// @warning This method is currently not implemented.
    double integrate_nd(RepresentableFunction<3> &func, int axis = 0) const;
};

} // namespace mrcpp
