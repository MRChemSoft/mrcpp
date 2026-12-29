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

#include "TreeAdaptor.h"
#include "utils/Printer.h"
#include "utils/tree_utils.h"

namespace mrcpp {

/**
 * @class WaveletAdaptor
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Adaptor that splits nodes with a wavelet norm above a threshold
 *
 * @details This is the standard criterion for adaptive refinement. A node at scale n is split if the norm of its
 * wavelet coefficients fulfills
 * \f[
 *   \| w \| > \epsilon \, N \, 2^{-f(n+1)/2}
 * \f]
 * where \f$ \epsilon \f$ is the precision and N the norm of the function, or 1 for absolute precision. While a tree is
 * built, N is the approximate norm of the @ref TreeBuilder. With the split factor f larger than zero the threshold
 * becomes tighter at finer scales. The threshold is at least 2 N times `MachinePrec` (@ref tree_utils::split_check).
 *
 * The precision can depend on the position, see @ref setPrecFunction.
 */
template <int D, typename T> class WaveletAdaptor : public TreeAdaptor<D, T> {
public:
    /**
     * @brief Construct the adaptor for a given precision
     * @param pr Precision (zero or negative: no node is split)
     * @param ms Maximum scale of the tree, see @ref TreeAdaptor
     * @param ap True: absolute precision, false: precision relative to the norm of the function
     * @param sf Split factor f, the threshold does not depend on the scale if it is zero
     */
    WaveletAdaptor(double pr, int ms, bool ap = false, double sf = 1.0)
            : TreeAdaptor<D, T>(ms)
            , absPrec(ap)
            , prec(pr)
            , splitFac(sf) {}
    ~WaveletAdaptor() override = default;

    /**
     * @brief Set a function that scales the precision for each node
     * @param[in] prec_func Function that returns the factor for a given node index. It is copied, data that it refers
     * to must exist as long as the adaptor
     */
    void setPrecFunction(const std::function<double(const NodeIndex<D> &idx)> &prec_func) { this->precFunc = prec_func; }

protected:
    bool absPrec;    ///< True if the precision is absolute
    double prec;     ///< Precision
    double splitFac; ///< Split factor f
    /// Factor for the precision as a function of the node index, 1 by default
    std::function<double(const NodeIndex<D> &idx)> precFunc = [](const NodeIndex<D> &idx) { (void)idx; return 1.0; };

    /**
     * @brief Check if the wavelet norm of a node is above the threshold
     * @param[in] node Node to be tested
     * @return True if the node must be split
     */
    bool splitNode(const MWNode<D, T> &node) const override {
        auto precFac = this->precFunc(node.getNodeIndex()); // returns 1.0 by default
        return tree_utils::split_check(node, this->prec * precFac, this->splitFac, this->absPrec);
    }
    bool reportMaxScaleReached() const override { return true; } ///< @return True: the criterion depends on the function
};

} // namespace mrcpp
