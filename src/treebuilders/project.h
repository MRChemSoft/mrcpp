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

#include "MRCPP/mrcpp_declarations.h"
#include "trees/FunctionTreeVector.h"
#include <functional>

namespace mrcpp {

/**
 * @brief Project an analytic function onto the multiwavelet basis on an adaptive grid
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Output function
 * @param[in] inp Analytic function
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 *
 * @details The function is evaluated at the quadrature points with the @ref ProjectionCalculator. The coefficients are
 * computed on the present grid of the output tree. Nodes with a wavelet norm above the threshold are split and their
 * children computed, until no node is split or @p maxIter is reached (@ref TreeBuilder, @ref WaveletAdaptor).
 *
 * @note The output tree should not contain coefficients. For narrow functions, e.g. Gaussians with a large exponent, a
 * suitable grid should be constructed first with `build_grid`, since the refinement can miss them otherwise.
 *
 * @warning The function is evaluated by several threads at the same time. It must not change common data without
 * protection.
 */
template <int D, typename T = double> void project(double prec, FunctionTree<D, T> &out, RepresentableFunction<D, T> &inp, int maxIter = -1, bool absPrec = false);

/**
 * @brief Project a function given as `std::function` onto the multiwavelet basis on an adaptive grid
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Output function
 * @param func Function of the coordinates
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 *
 * @details The function is evaluated at the quadrature points with the @ref ProjectionCalculator. The coefficients are
 * computed on the present grid of the output tree. Nodes with a wavelet norm above the threshold are split and their
 * children computed, until no node is split or @p maxIter is reached (@ref TreeBuilder, @ref WaveletAdaptor).
 *
 * @note The output tree should not contain coefficients. For narrow functions a suitable grid should be constructed first
 * with `build_grid`, since the refinement can miss them otherwise.
 *
 * @warning The function is evaluated by several threads at the same time. It must not change common data without
 * protection.
 */
template <int D, typename T = double> void project(double prec, FunctionTree<D, T> &out, std::function<T(const Coord<D> &r)> func, int maxIter = -1, bool absPrec = false);

/**
 * @brief Project a vector function with D components onto the multiwavelet basis, each on its own adaptive grid
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Vector with D output functions
 * @param maxIter Maximum number of refinements (0: only the present grid, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 *
 * @details The components are projected one after the other. The argument `func` is a vector with D functions of the
 * coordinates. The numerical coefficients of the output vector are not changed. Aborts if the two vectors have
 * different lengths.
 *
 * @note The output tree should not contain coefficients. For narrow functions a suitable grid should be constructed first
 * with `build_grid`, since the refinement can miss them otherwise.
 *
 * @warning The functions are evaluated by several threads at the same time. They must not change common data without
 * protection.
 */
template <int D, typename T = double> void project(double prec, FunctionTreeVector<D, T> &out, std::vector<std::function<T(const Coord<D> &r)>> func, int maxIter = -1, bool absPrec = false);
} // namespace mrcpp
