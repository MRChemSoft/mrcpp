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

#include "MWOperator.h"

namespace mrcpp {

/**
 * @class ConvolutionOperator
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief Convolution defined by a Gaussian expansion
 *
 * @details Represents the operator
 * \f[
 *   (T f)(r) = \int K(r - r') f(r') \, dr' , \qquad
 *   K(r) = \sum_{m=1}^M \alpha_m \exp \left( - \beta_m |r|^2 \right)
 * \f]
 * The kernel is passed to the constructor as a one-dimensional Gaussian expansion with the coefficients \f$ \alpha_m \f$ and
 * exponents \f$ \beta_m \f$. Since a Gaussian is a product of functions of one coordinate, the operator is separable:
 * \f[
 *   T = \sum_{m=1}^M \bigotimes_{d=1}^D T_d \left( \beta_m, a_m \right) , \qquad a_m^D = \alpha_m , \quad a_m \; \text{real}
 * \f]
 * where each \f$ T_d ( \beta, \alpha ) \f$ is the convolution operator with the one-dimensional kernel
 * \f$ \alpha \exp ( - \beta x_d^2 ) \f$. This is the same operator for all directions, so there is one operator tree for each
 * Gaussian.
 *
 * To construct an operator tree, the Gaussian is projected onto a @ref FunctionTree with scaling functions of order 2k+1. The
 * @ref CrossCorrelationCalculator then computes the matrix elements from the scaling coefficients of this tree.
 *
 * The derived classes, e.g. @ref PoissonOperator and @ref HelmholtzOperator, define the kernels. An operator with any other kernel
 * can be constructed directly from its Gaussian expansion. The @ref TimeEvolutionOperator is an exception, it has a single
 * complex tree and no Gaussian expansion.
 *
 * @note The operator has its own precision, which is given in the constructor. It determines the accuracy of the kernel
 * and the operator trees, and is independent of the precision that is used when the operator is applied.
 *
 * @warning Construct operators outside of parallel regions. The constructors use OpenMP themselves, load caches and change the
 * global print level for a while.
 */
template <int D> class ConvolutionOperator : public MWOperator<D> {
public:
    /**
     * @brief Construct the operator from a Gaussian expansion
     * @param[in] mra MRA of the functions the operator is applied to
     * @param[in] kernel Kernel as one-dimensional Gaussian expansion
     * @param prec Build precision
     *
     * @details The operator covers the whole world box. The operator trees are built with the precision @p prec, the Gaussians
     * are projected with @p prec / 10.
     *
     * @warning Not for periodic worlds. Use the constructor with @p root and @p reach there.
     */
    ConvolutionOperator(const MultiResolutionAnalysis<D> &mra, GaussExp<1> &kernel, double prec);

    /**
     * @brief Construct the operator from a Gaussian expansion, with given root scale and reach
     * @param[in] mra MRA of the functions the operator is applied to
     * @param[in] kernel Kernel as one-dimensional Gaussian expansion
     * @param prec Build precision
     * @param root Root scale of the operator
     * @param reach Largest distance at the root scale in number of boxes
     *
     * @details Used for periodic worlds. The input function is taken from the world box and its periodic images, within the world
     * box enlarged by the factor @p reach at the scale @p root. A larger reach or a coarser root scale includes more images.
     *
     * The operator trees are built with the precision @p prec, the Gaussians are projected with @p prec / 100.
     */
    ConvolutionOperator(const MultiResolutionAnalysis<D> &mra, GaussExp<1> &kernel, double prec, int root, int reach);
    ConvolutionOperator(const ConvolutionOperator &oper) = delete;
    ConvolutionOperator &operator=(const ConvolutionOperator &oper) = delete;
    virtual ~ConvolutionOperator() = default;

    double getBuildPrec() const { return this->build_prec; } ///< @return Build precision, as given to the constructor

protected:
    /**
     * @brief Construct an operator without terms, which covers the whole world box
     * @param[in] mra MRA of the functions the operator is applied to
     *
     * @details The derived class must construct the operator trees, normally from a kernel with @ref initialize, and then call
     * @ref initOperExp. It should also store the build precision.
     */
    ConvolutionOperator(const MultiResolutionAnalysis<D> &mra)
            : MWOperator<D>(mra, mra.getRootScale(), -10) {}

    /**
     * @brief Construct an operator without terms, with given root scale and reach
     * @param[in] mra MRA of the functions the operator is applied to
     * @param root Root scale of the operator
     * @param reach Largest distance at the root scale in number of boxes
     *
     * @details The derived class must construct the operator trees, normally from a kernel with @ref initialize, and then call
     * @ref initOperExp. It should also store the build precision.
     */
    ConvolutionOperator(const MultiResolutionAnalysis<D> &mra, int root, int reach)
            : MWOperator<D>(mra, root, reach) {}

    /**
     * @brief Construct one operator tree for each Gaussian of the kernel
     * @param[in] kernel Kernel as one-dimensional Gaussian expansion
     * @param k_prec Precision for the projection of the Gaussians
     * @param o_prec Precision for the construction of the operator trees
     *
     * @details The coefficient of each Gaussian is replaced by the D-th root of its absolute value with the original sign,
     * since the Gaussian is used once in each direction. The Gaussian is then projected onto the MRA given by
     * @ref getKernelMRA, and transformed to an adaptive operator tree. The trees are added to those that are already
     * present. The table of terms is not changed, it must be set up with @ref initOperExp afterwards.
     */
    void initialize(GaussExp<1> &kernel, double k_prec, double o_prec);
    void setBuildPrec(double prec) { this->build_prec = prec; } ///< @brief Store the build precision

    /**
     * @brief Construct the one-dimensional MRA for the projection of the kernel
     *
     * @details The scaling functions have order 2k+1 and the same type as those of the functions. The world is an interval at
     * the root scale of the operator, with reach + 1 boxes on each side of the origin. If the reach is determined by the
     * world box, the number of boxes on each side is the largest number of root boxes in any direction.
     *
     * @return The MRA of the kernel
     *
     * @note Only implemented for uniform scaling factors, the one of the first direction is used.
     */
    MultiResolutionAnalysis<1> getKernelMRA() const;

    double build_prec{-1.0}; ///< Build precision (-1: not set)
};

} // namespace mrcpp
