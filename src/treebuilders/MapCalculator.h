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
 * @class MapCalculator
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Calculator for a function of the values of another function, g(r) = m(f(r))
 *
 * @details The input function is evaluated at the quadrature points of the children of a node. The map m is applied to
 * these values, and the result is transformed back to the scaling and wavelet coefficients of the node.
 * The calculator is used by the function `treeMap`.
 *
 * @warning The map is evaluated by several threads at the same time. It must not change common data without protection.
 */
template <int D, typename T> class MapCalculator final : public TreeCalculator<D, T> {
public:
    /**
     * @brief Construct the calculator for a given map and input function
     * @param fm Map m, data that it refers to must exist as long as the calculator
     * @param[in,out] inp Input function, must exist as long as the calculator. Missing nodes are generated
     */
    MapCalculator(FMap<T, T> fm, FunctionTree<D, T> &inp)
            : func(&inp)
            , fmap(std::move(fm)) {}

private:
    FunctionTree<D, T> *func; ///< Input function
    FMap<T, T> fmap;          ///< Map m

    /**
     * @brief Compute one node of the output function
     * @param[in,out] node_o Output node
     */
    void calcNode(MWNode<D, T> &node_o) override {
        const NodeIndex<D> &idx = node_o.getNodeIndex();
        int n_coefs = node_o.getNCoefs();
        T *coefs_o = node_o.getCoefs();
        // This generates missing nodes
        MWNode<D, T> node_i = func->getNode(idx); // Copy node
        node_i.mwTransform(Reconstruction);
        node_i.cvTransform(Forward);
        const T *coefs_i = node_i.getCoefs();
        for (int j = 0; j < n_coefs; j++) { coefs_o[j] = fmap(coefs_i[j]); }
        node_o.cvTransform(Backward);
        node_o.mwTransform(Compression);
        node_o.setHasCoefs();
        node_o.calcNorms();
    }
};

} // namespace mrcpp
