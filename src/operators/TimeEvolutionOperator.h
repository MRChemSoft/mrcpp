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

#include <limits>

#include "ConvolutionOperator.h"
#include "MWOperator.h"
#include "core/SchrodingerEvolution_CrossCorrelation.h"

namespace mrcpp {

/**
 * @class TimeEvolutionOperator
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief Time evolution operator of the free-particle Schrodinger equation
 *
 * @details Represents the operator
 * \f[
 *   \exp \left( i t \nabla^2 \right) = \bigotimes_{d=1}^D \exp \left( i t \partial_{x_d}^2 \right)
 * \f]
 * which gives the solution of \f$ \partial_t u = i \nabla^2 u \f$ at the time t from the function at the time 0. It is a convolution
 * with the kernel
 * \f[
 *   K_t(r) = \frac{1}{(4 \pi i t)^{D/2}} \exp \left( \frac{i |r|^2}{4t} \right)
 * \f]
 * There is one separable term, with the same complex @ref CornerOperatorTree in every direction. Unlike in the other
 * convolution operators it is not constructed from a Gaussian expansion, but directly from the kernel by the
 * @ref TimeEvolution_CrossCorrelationCalculator.
 *
 * The time has units of length squared in the coordinates of the world box: for \f$ H = -\frac 12 \nabla^2 \f$ a time step
 * \f$ \Delta t \f$ corresponds to \f$ t = \Delta t / 2 \f$.
 *
 * @note Implemented for Legendre scaling functions only, and for non-periodic worlds with the same scaling factor in every
 * direction.
 */
template <int D>
class TimeEvolutionOperator : public ConvolutionOperator<D> // One can use ConvolutionOperator instead as well
{
public:
    /// @brief Value of `finest_scale` for adaptive instead of uniform refinement, lies below every scale
    static constexpr int Adaptive = std::numeric_limits<int>::min();

    /**
     * @brief Construct the operator for a given time
     * @param[in] mra MRA of the functions the operator is applied to
     * @param prec Build precision
     * @param time Time t
     * @param finest_scale Scale down to which the operator tree is refined uniformly (`Adaptive`: adaptive refinement)
     * @param max_Jpower Largest order of the power integrals in the series expansion of the matrix elements
     *
     * @details With adaptive refinement the operator tree has at most 18 scales below the root scale. The series expansion
     * is only used for blocks where the phase of the kernel changes by at most one radian per box. The other blocks are
     * integrated directly. Aborts if @p finest_scale is coarser than the root scale, or if the world or the scaling basis is
     * not supported.
     *
     * @note The operator cannot be applied to a real @ref FunctionTree. Project the function as `ComplexDouble`, or use a
     * @ref CompFunction, which is converted.
     */
    TimeEvolutionOperator(const MultiResolutionAnalysis<D> &mra, double prec, double time, int finest_scale = Adaptive, int max_Jpower = 30);

    /// @brief Former constructors with the removed argument `imaginary`, deleted such that old calls do not compile
    TimeEvolutionOperator(const MultiResolutionAnalysis<D> &mra, double prec, double time, bool imaginary, int max_Jpower = 30) = delete;
    TimeEvolutionOperator(const MultiResolutionAnalysis<D> &mra, double prec, double time, int finest_scale, bool imaginary, int max_Jpower = 30) = delete;
    TimeEvolutionOperator(const TimeEvolutionOperator &oper) = delete;
    TimeEvolutionOperator &operator=(const TimeEvolutionOperator &oper) = delete;
    virtual ~TimeEvolutionOperator() = default;

    double getBuildPrec() const { return this->build_prec; } ///< @return Build precision

protected:
    /**
     * @brief Construct the operator tree with uniform refinement
     * @param time Time t
     * @param finest_scale Scale of the finest nodes
     * @param max_Jpower Largest order of the power integrals in the series expansion
     */
    void initialize(double time, int finest_scale, int max_Jpower);

    /**
     * @brief Construct the operator tree with adaptive refinement, at most 18 scales below the root scale
     * @param time Time t
     * @param max_Jpower Largest order of the power integrals in the series expansion
     *
     * @details The scales down to depth 10 are cleaned up with @ref OperatorTree::removeRoughScaleNoise.
     */
    void initialize(double time, int max_Jpower);

    /**
     * @brief Construct the operator tree with uniform refinement at first and adaptive refinement afterwards
     * @param time Time t
     * @param max_Jpower Largest order of the power integrals in the series expansion
     *
     * @warning This method is currently not implemented.
     */
    void initializeSemiUniformly(double time, int max_Jpower);

    void setBuildPrec(double prec) { this->build_prec = prec; } ///< @brief Store the build precision

    double build_prec{-1.0};                                           ///< Build precision, as given to the constructor
    SchrodingerEvolution_CrossCorrelation *cross_correlation{nullptr}; ///< Coefficients of the series, only set during the construction
};

} // namespace mrcpp
