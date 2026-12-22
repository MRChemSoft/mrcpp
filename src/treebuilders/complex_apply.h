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

#include "trees/FunctionTreeVector.h"

namespace mrcpp {

/**
 * @class ComplexObject
 * @tparam MWClass Class of the two parts, e.g. @ref FunctionTree or @ref ConvolutionOperator
 *
 * @brief Pointers to the real and imaginary part of a function or operator
 *
 * @details The two parts are not owned. This is only used by the function `apply` for complex objects that are stored
 * in two real parts.
 */
template <typename MWClass> struct ComplexObject {
    MWClass *real;      ///< Real part
    MWClass *imaginary; ///< Imaginary part

    /**
     * @brief Construct the object from two existing parts
     * @param[in] realPart Real part, must exist as long as this object
     * @param[in] imaginaryPart Imaginary part, must exist as long as this object
     */
    ComplexObject(MWClass &realPart, MWClass &imaginaryPart)
            : real(&realPart)
            , imaginary(&imaginaryPart) {}
};

// clang-format off
//template <int D> class FunctionTree;
//template <int D> class ConvolutionOperator;

/**
 * @brief Apply a complex convolution operator, given as real and imaginary part, to a complex function
 * @tparam D Spatial dimension (1, 2, or 3)
 * @param prec Precision of the output function (zero or negative: no refinement)
 * @param[in,out] out Real and imaginary part of the output function
 * @param[in,out] oper Real and imaginary part of the operator, their band widths are computed and deleted again
 * @param[in,out] inp Real and imaginary part of the input function
 * @param maxIter Maximum number of refinements in each application of the operator (negative: no limit)
 * @param absPrec True: absolute precision for the refinement, false: relative to the norm of the output function
 *
 * @details Computes the four combinations of real and imaginary parts, and adds them:
 * - real part: (real operator) (real input) - (imaginary operator) (imaginary input)
 * - imaginary part: (imaginary operator) (real input) + (real operator) (imaginary input)
 *
 * The grids of the output functions are not used for the application of the operator. Only the two additions start from
 * them, without the limits given by @p maxIter and @p absPrec.
 *
 * @note Only available for D = 1. Operators with complex trees, e.g. @ref TimeEvolutionOperator, are applied with the
 * function for a single operator and a complex @ref FunctionTree instead.
 *
 * @note The output tree should not contain coefficients, and must not be one of the input functions.
 *
 * @warning The band widths are stored in the operator, and nodes are generated in the input function. Do not use the
 * same operator or input function in two calls at the same time.
 */
template <int D>
void apply
(
    double prec, ComplexObject< FunctionTree<D> > &out,
    ComplexObject< ConvolutionOperator<D> > &oper, ComplexObject< FunctionTree<D> > &inp,
    int maxIter = -1, bool absPrec = false
);
// clang-format on

} // namespace mrcpp
