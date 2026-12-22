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

#include "TreeCalculator.h"
#include "core/CrossCorrelationCache.h"
#include "core/SchrodingerEvolution_CrossCorrelation.h"
#include "functions/JpowerIntegrals.h"

#include <vector>

namespace mrcpp {

/**
 * @class TimeEvolution_CrossCorrelationCalculator
 *
 * @brief Calculator for the operator tree of the free-particle time evolution operator
 *
 * @details The matrix elements between the scaling functions of two boxes of size h (the children of the operator node)
 * with distance l are the same integrals as in the @ref CrossCorrelationCalculator, but with the kernel
 * \f[
 *   g(u) = \frac{1}{\sqrt{4 \pi i a}} \exp \left( \frac{i u^2}{4a} \right) , \qquad a = \frac{t}{h^2}
 * \f]
 * in units of the box size. They are computed in one of two ways, depending on how fast the phase of the kernel
 * changes:
 * - If it changes by at most one radian per box, \f$ (|l|+1)/(2a) \leq 1 \f$, with a series of power integrals. The
 *   coefficients are those of @ref SchrodingerEvolution_CrossCorrelation, the power integrals are computed by
 *   @ref JpowerIntegrals.
 * - Otherwise the kernel is projected onto scaling functions of order 2k+1 by quadrature. The matrix elements are then
 *   computed with the matrices of @ref CrossCorrelation, as for the other convolution operators.
 *
 * The calculator is used by the @ref TimeEvolutionOperator.
 *
 * @note Implemented for Legendre scaling functions only.
 */
class TimeEvolution_CrossCorrelationCalculator final : public TreeCalculator<2, ComplexDouble> {
public:
    /**
     * @brief Construct the calculator for a given time
     * @param time Time t of the operator
     * @param max_Jpower Largest order of the power integrals in the series
     * @param[in] cross_correlation Coefficients of the series, must exist as long as the calculator
     *
     * @details Loads the cross-correlation matrices, and computes the quadrature rule for the projection of the kernel.
     */
    TimeEvolution_CrossCorrelationCalculator(double time, int max_Jpower, SchrodingerEvolution_CrossCorrelation *cross_correlation);

    /**
     * @brief Compute one node of the operator tree
     * @param[in,out] node Operator node
     */
    void calcNode(MWNode<2, ComplexDouble> &node) override;

    // template <int T>
    /**
     * @brief Compute the matrix elements for the four children of a node
     * @param[in,out] node Operator node
     *
     * @details The matrix elements are stored as scaling coefficients of the children, before the transform to the node
     * itself.
     */
    void applyCcc(MWNode<2, ComplexDouble> &node);

private:
    double time;    ///< Time t of the operator
    int max_Jpower; ///< Largest order of the power integrals in the series
    SchrodingerEvolution_CrossCorrelation *cross_correlation; ///< Coefficients of the series

    Eigen::MatrixXcd lMat;           ///< Left cross-correlation matrix of the scaling basis
    Eigen::MatrixXcd rMat;           ///< Right cross-correlation matrix of the scaling basis
    std::vector<double> quadRoots;   ///< Gauss-Legendre points on [0, 1] for @ref calcKernelCoefs
    std::vector<double> quadWeights; ///< Gauss-Legendre weights on [0, 1] for @ref calcKernelCoefs

    /**
     * @brief Compute the scaling coefficients of the kernel in one box
     * @param m Translation of the box [m, m+1] in units of the box size
     * @param a Dimensionless time \f$ a = t / h^2 \f$, where h is the box size
     *
     * @details The phase of the kernel changes by at most \f$ (|m|+1)/(2a) \f$ within the box. The box is divided into
     * intervals where it changes by at most 6 radians. Each of them is integrated with the quadrature rule of the
     * constructor.
     *
     * @return Coefficients of the 2k+2 Legendre scaling functions of order 2k+1
     */
    Eigen::VectorXcd calcKernelCoefs(int m, double a) const;
    // template <int T> void applyCcc(MWNode<2, ComplexDouble> &node, CrossCorrelationCache<T> &ccc);
};

} // namespace mrcpp
