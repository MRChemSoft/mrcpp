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
#include "trees/MWNode.h"

namespace mrcpp {

template <int D, typename T> class TreeAdaptor {
public:
    TreeAdaptor(int ms)
            : maxScale(ms) {}
    virtual ~TreeAdaptor() = default;

    void setMaxScale(int ms) { this->maxScale = ms; }

    /** @brief Split the nodes of inp, collecting the new children in out
     *
     * Nodes at scale maxScale-1 are never split (their wavelets already resolve maxScale).
     * Returns the number of such nodes the adaptor would have split (only counted if reportCeiling()).
     * TreeBuilder prints the count at print level 10 (printing rank only); Copy-, Multiplication-, Split-,
     * BandWidth- and OperatorAdaptor builds are not counted.
     */
    int splitNodeVector(MWNodeVector<D, T> &out, MWNodeVector<D, T> &inp) const {
        int nRefused = 0;
        for (size_t n = 0; n < inp.size(); n++) {
            MWNode<D, T> &node = *inp[n];
            // Can be BranchNode in operator application
            if (node.isBranchNode()) continue;
            if (node.getScale() + 2 > this->maxScale) {
                if (reportCeiling() and splitNode(node)) nRefused++;
                continue;
            }
            if (splitNode(node)) {
                node.createChildren(true);
                for (int i = 0; i < node.getNChildren(); i++) out.push_back(&node.getMWChild(i));
            }
        }
        return nRefused;
    }

protected:
    int maxScale;

    virtual bool splitNode(const MWNode<D, T> &node) const = 0;
    // Adaptors whose split depends on the function report splits refused at the max scale; splitNode must be free of side effects for them.
    virtual bool reportCeiling() const { return false; }
};

} // namespace mrcpp
