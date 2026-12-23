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
#include "trees/FunctionTreeVector.h"

namespace mrcpp {

/**
 * @class MultiplicationCalculator
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Calculator for the product of any number of functions
 *
 * @details Computes the product
 * \f[
 *   g(r) = \prod_i c_i f_i(r)
 * \f]
 * The input functions are evaluated at the quadrature points of the children of a node. The values are multiplied, and
 * the result is transformed back to the scaling and wavelet coefficients of the node. The calculator is used by the
 * function `multiply`.
 *
 * Complex functions that are marked as conjugated (@ref MWTree::conjugate) enter with their complex conjugate. The
 * coefficients \f$ c_i \f$ are never conjugated.
 */
template <int D, typename T> class MultiplicationCalculator final : public TreeCalculator<D, T> {
public:
    /**
     * @brief Construct the calculator for given factors
     * @param[in] inp Coefficients and functions. The vector is copied, the trees must exist as long as the calculator.
     * Missing nodes are generated
     * @param conjugate If true, the complex conjugate of the first function is taken (in addition to its own mark, two
     * conjugations cancel)
     */
    MultiplicationCalculator(const FunctionTreeVector<D, T> &inp, bool conjugate = false)
            : prod_vec(inp)
            , conj(conjugate) {}

private:
    FunctionTreeVector<D, T> prod_vec; ///< Coefficients and functions to be multiplied
    bool conj;                         ///< True if the first function is conjugated

    /**
     * @brief Compute one node of the output function
     * @param[in,out] node_o Output node
     */
    void calcNode(MWNode<D, T> &node_o) {
        const NodeIndex<D> &idx = node_o.getNodeIndex();
        T *coefs_o = node_o.getCoefs();
        for (int j = 0; j < node_o.getNCoefs(); j++) { coefs_o[j] = 1.0; }
        for (size_t i = 0; i < this->prod_vec.size(); i++) {
            T c_i = get_coef(this->prod_vec, i);
            FunctionTree<D, T> &func_i = get_func(this->prod_vec, i);
            // This generates missing nodes
            MWNode<D, T> node_i = func_i.getNode(idx); // Copy node
            node_i.mwTransform(Reconstruction);
            node_i.cvTransform(Forward);
            const T *coefs_i = node_i.getCoefs();
            int n_coefs = node_i.getNCoefs();
            if constexpr (std::is_same<T, ComplexDouble>::value) {
                if (func_i.conjugate() xor (conj and i == 0)) { // NB: take complex conjugate of "bra"
                    for (int j = 0; j < n_coefs; j++) { coefs_o[j] *= c_i * std::conj(coefs_i[j]); }
                } else {
                    for (int j = 0; j < n_coefs; j++) { coefs_o[j] *= c_i * coefs_i[j]; }
                }
            } else {
                for (int j = 0; j < n_coefs; j++) { coefs_o[j] *= c_i * coefs_i[j]; }
            }
        }
        node_o.cvTransform(Backward);
        node_o.mwTransform(Compression);
        node_o.setHasCoefs();
        node_o.calcNorms();
    }
};

} // namespace mrcpp
