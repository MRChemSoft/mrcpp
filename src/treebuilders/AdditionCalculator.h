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
 * @class AdditionCalculator
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Calculator for summing over multiple FunctionTrees
 *
 * @details Computes the linear combination
 * \f[
 *   g(r) = \sum_i c_i f_i(r)
 * \f]
 * by adding the scaling and wavelet coefficients of the corresponding nodes. No evaluation at quadrature points is needed. The
 * calculator is used by the function `add`.
 *
 * Complex functions that are marked as conjugated (@ref MWTree::conjugate) enter with their complex conjugate. The
 * coefficients \f$ c_i \f$ are never conjugated.
 */
template <int D, typename T> class AdditionCalculator final : public TreeCalculator<D, T> {
public:
    /**
     * @brief Construct an addition calculator over a set of input trees
     * @param[in] inp Vector of (coefficient, tree) pairs to be summed, the trees must exist as long as the calculator. Missing
     * nodes are generated
     * @param conjugate If true, the complex conjugate of all functions is taken (in addition to their own mark, two
     * conjugations cancel)
     */
    AdditionCalculator(const FunctionTreeVector<D, T> &inp, bool conjugate = false)
            : sum_vec(inp)
            , conj(conjugate) {}

private:
    FunctionTreeVector<D, T> sum_vec; ///< FunctionTrees to sum over
    bool conj;                        ///< Conjugation flag for complex types

    /**
     * @brief Accumulate coefficients for a single output node
     * @param[in,out] node_o Target node whose coefficients are replaced by the sum of the matching input nodes
     */
    void calcNode(MWNode<D, T> &node_o) override {
        node_o.zeroCoefs();
        const NodeIndex<D> &idx = node_o.getNodeIndex();
        T *coefs_o = node_o.getCoefs();
        for (size_t i = 0; i < this->sum_vec.size(); i++) {
            T c_i = get_coef(this->sum_vec, i);
            FunctionTree<D, T> &func_i = get_func(this->sum_vec, i);
            // This generates missing nodes
            const MWNode<D, T> &node_i = func_i.getNode(idx);
            const T *coefs_i = node_i.getCoefs();
            int n_coefs = node_i.getNCoefs();
            if constexpr (std::is_same<T, ComplexDouble>::value) {
                if (func_i.conjugate() xor conj) {
                    for (int j = 0; j < n_coefs; j++) { coefs_o[j] += c_i * std::conj(coefs_i[j]); }
                } else {
                    for (int j = 0; j < n_coefs; j++) { coefs_o[j] += c_i * coefs_i[j]; }
                }
            } else {
                for (int j = 0; j < n_coefs; j++) { coefs_o[j] += c_i * coefs_i[j]; }
            }
        }
        node_o.setHasCoefs();
        node_o.calcNorms();
    }
};

} // namespace mrcpp
