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

#include "MRCPP/constants.h"
#include "TreeAdaptor.h"

namespace mrcpp {

/**
 * @class AnalyticAdaptor
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Adaptor that splits nodes that are too coarse for a given analytic function
 *
 * @details The criterion uses only the analytic function, not the coefficients of the tree. A node is split unless one
 * of these is true:
 * - the function is visible at this scale, i.e. it is not so narrow that the quadrature could miss it
 *   (@ref RepresentableFunction::isVisibleAtScale)
 * - the function can be treated as zero in the box of the node (@ref RepresentableFunction::isZeroOnInterval)
 *
 * It is used by the functions `build_grid` and `refine_grid`, e.g. for narrow Gaussians. Functions that do not override
 * the two tests are never refined.
 */
template <int D, typename T> class AnalyticAdaptor final : public TreeAdaptor<D, T> {
public:
    /**
     * @brief Construct the adaptor for a given function
     * @param[in] f Analytic function, must exist as long as the adaptor
     * @param ms Maximum scale of the tree, see @ref TreeAdaptor
     */
    AnalyticAdaptor(const RepresentableFunction<D, T> &f, int ms)
            : TreeAdaptor<D, T>(ms)
            , func(&f) {}

private:
    const RepresentableFunction<D, T> *func; ///< Analytic function

    /**
     * @brief Check if the node is too coarse for the function
     * @param[in] node Node to be tested
     * @return True if the function is neither visible at this scale nor negligible in this box
     */
    bool splitNode(const MWNode<D, T> &node) const override {
        int scale = node.getScale();
        int nQuadPts = node.getKp1();
        if (this->func->isVisibleAtScale(scale, nQuadPts)) return false;
        auto ub = node.getUpperBounds();
        auto lb = node.getLowerBounds();
        if (this->func->isZeroOnInterval(lb.data(), ub.data())) return false;
        return true;
    }
    bool reportMaxScaleReached() const override { return true; } ///< @return True: nodes that cannot be split because of the maximum scale are counted
};

} // namespace mrcpp
