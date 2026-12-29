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

namespace mrcpp {

/**
 * @class ProjectionCalculator
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Calculator for the projection of an analytic function onto the multiwavelet basis
 *
 * @details The function is evaluated at the quadrature points of the children of a node, which gives the scaling
 * coefficients of the children. These are transformed to the scaling and wavelet coefficients of the node itself. The
 * calculator is used by the function `project`.
 *
 * @warning The function is evaluated by several threads at the same time. It must not change common data without
 * protection.
 */
template <int D, typename T> class ProjectionCalculator final : public TreeCalculator<D, T> {
public:
    /**
     * @brief Construct the calculator for a given function
     * @param[in] inp_func Function to be projected, must exist as long as the calculator
     * @param[in] sf Scaling factor of the world box in each direction
     */
    ProjectionCalculator(const RepresentableFunction<D, T> &inp_func, const std::array<double, D> &sf)
            : func(&inp_func)
            , scaling_factor(sf) {}

private:
    const RepresentableFunction<D, T> *func;    ///< Function to be projected
    const std::array<double, D> scaling_factor; ///< Scaling factors, transform the points of the tree to the arguments of the function

    /**
     * @brief Compute one node of the output function
     * @param[in,out] node Output node
     */
    void calcNode(MWNode<D, T> &node) override;
};

} // namespace mrcpp
