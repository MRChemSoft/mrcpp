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

#include "MWOperator.h"
#include "trees/BandWidth.h"
#include "utils/Printer.h"
#include "utils/Timer.h"
#include "trees/MWNode.h"
#include "trees/TreeIterator.h"

#include <sstream>
#include <stdexcept>

using namespace Eigen;

namespace mrcpp {

template <int D> void MWOperator<D>::initOperExp(int M) {
    // The expansion is held in one scalar or the other, never both.
    if (not this->raw_exp.empty() and not this->raw_exp_cplx.empty()) MSG_ABORT("Both a real and a complex raw expansion");

    if (iscomplex()) {
        if (this->raw_exp_cplx.size() < static_cast<size_t>(M)) MSG_ABORT("Incompatible raw expansion");
        this->oper_exp_cplx.clear();
        this->oper_exp.clear();
        for (int m = 0; m < M; m++) {
            std::array<OperatorTree<ComplexDouble> *, D> otrees;
            otrees.fill(nullptr);
            this->oper_exp_cplx.push_back(otrees);
        }
        for (int i = 0; i < M; i++)
            for (int d = 0; d < D; d++) assign(i, d, this->raw_exp_cplx[i].get());
    } else {
        if (this->raw_exp.size() < static_cast<size_t>(M)) MSG_ABORT("Incompatible raw expansion");
        this->oper_exp.clear();
        this->oper_exp_cplx.clear();
        for (int m = 0; m < M; m++) {
            std::array<OperatorTree<double> *, D> otrees;
            otrees.fill(nullptr);
            this->oper_exp.push_back(otrees);
        }
        for (int i = 0; i < M; i++)
            for (int d = 0; d < D; d++) assign(i, d, this->raw_exp[i].get());
    }
}

template <int D> const BandWidth &MWOperator<D>::getBandWidth(int i, int d) const {
    if (iscomplex()) return getComponentCplx(i, d).getBandWidth();
    if (isIdentity(i, d)) return *this->identity_bw;
    return getComponent(i, d).getBandWidth();
}

template <int D> void MWOperator<D>::assignIdentity(int i, int d) {
    if (iscomplex()) MSG_ABORT("Identity directions are only implemented for real operators");
    if (this->identity_bw == nullptr) {
        this->identity_bw = std::make_unique<BandWidth>(MaxDepth);
        for (int n = 0; n < this->identity_bw->getDepth(); n++) {
            this->identity_bw->setWidth(n, 0, 0); // T
            this->identity_bw->setWidth(n, 3, 0); // A
        }
    }
    this->oper_exp[i][d] = nullptr;
}

template <int D> OperatorTree<ComplexDouble> &MWOperator<D>::getComponentCplx(int i, int d) {
    if (i < 0 or static_cast<size_t>(i) >= this->oper_exp_cplx.size()) MSG_ABORT("Index out of bounds");
    if (d < 0 or d >= D) MSG_ABORT("Index out of bounds");
    if (this->oper_exp_cplx[i][d] == nullptr) MSG_ABORT("Invalid component");
    return *this->oper_exp_cplx[i][d];
}

template <int D> const OperatorTree<ComplexDouble> &MWOperator<D>::getComponentCplx(int i, int d) const {
    if (i < 0 or static_cast<size_t>(i) >= this->oper_exp_cplx.size()) MSG_ABORT("Index out of bounds");
    if (d < 0 or d >= D) MSG_ABORT("Index out of bounds");
    if (this->oper_exp_cplx[i][d] == nullptr) MSG_ABORT("Invalid component");
    return *this->oper_exp_cplx[i][d];
}

template <int D> OperatorTree<double> &MWOperator<D>::getComponent(int i, int d) {
    if (i < 0 or static_cast<size_t>(i) >= this->oper_exp.size()) MSG_ABORT("Index out of bounds");
    if (d < 0 or d >= D) MSG_ABORT("Dimension out of bounds");
    if (this->oper_exp[i][d] == nullptr) MSG_ABORT("Invalid component");
    return *this->oper_exp[i][d];
}

template <int D> const OperatorTree<double> &MWOperator<D>::getComponent(int i, int d) const {
    if (i < 0 or static_cast<size_t>(i) >= this->oper_exp.size()) MSG_ABORT("Index out of bounds");
    if (d < 0 or d >= D) MSG_ABORT("Dimension out of bounds");
    if (this->oper_exp[i][d] == nullptr) MSG_ABORT("Invalid component");
    return *this->oper_exp[i][d];
}

template <int D> int MWOperator<D>::getMaxBandWidth(int depth) const {
    int maxWidth = -1;
    if (depth < 0) {
        maxWidth = *std::max_element(this->band_max.begin(), this->band_max.end());
    } else if (static_cast<size_t>(depth) < this->band_max.size()) {
        maxWidth = this->band_max[depth];
    }
    return maxWidth;
}

template <int D> int MWOperator<D>::getMaxBandWidth(int depth, int d) const {
    if (d < 0 or d >= D) MSG_ABORT("Dimension out of bounds");
    if (depth < 0 or static_cast<size_t>(depth) >= this->band_max_dir.size()) return -1;
    return this->band_max_dir[depth][d];
}

template <int D> void MWOperator<D>::clearBandWidths() {
    for (auto &i : this->oper_exp)
        for (int d = 0; d < D; d++)
            if (i[d] != nullptr) i[d]->clearBandWidth();
    for (auto &i : this->oper_exp_cplx)
        for (int d = 0; d < D; d++) i[d]->clearBandWidth();
}

template <int D> void MWOperator<D>::calcBandWidths(double prec) {
    int maxDepth = 0;
    // First compute BandWidths and find depth of the deepest component
    auto calc_depth = [&](auto &exp) {
        for (auto &i : exp) {
            for (int d = 0; d < D; d++) {
                if (i[d] == nullptr) continue; // identity direction
                auto &oTree = *i[d];
                oTree.calcBandWidth(prec);
                const BandWidth &bw = oTree.getBandWidth();
                int depth = bw.getDepth();
                if (depth > maxDepth) maxDepth = depth;
            }
        }
    };
    calc_depth(this->oper_exp);
    calc_depth(this->oper_exp_cplx);
    if (this->identity_bw != nullptr) maxDepth = std::max(maxDepth, this->identity_bw->getDepth());

    this->band_max = std::vector<int>(maxDepth + 1, -1);
    std::array<int, D> none;
    none.fill(-1);
    this->band_max_dir = std::vector<std::array<int, D>>(maxDepth + 1, none);

    // Find the largest effective bandwidth at each scale, overall and per direction
    auto fold_widths = [&](const auto &exp) {
        for (const auto &i : exp) {
            for (int d = 0; d < D; d++) {
                const BandWidth &bw = (i[d] == nullptr) ? *this->identity_bw : i[d]->getBandWidth();
                for (int n = 0; n <= bw.getDepth(); n++) { // scale loop
                    for (int j = 0; j < 4; j++) {          // component loop
                        int w = bw.getWidth(n, j);
                        if (w > this->band_max[n]) this->band_max[n] = w;
                        if (w > this->band_max_dir[n][d]) this->band_max_dir[n][d] = w;
                    }
                }
            }
        }
    };
    fold_widths(this->oper_exp);
    fold_widths(this->oper_exp_cplx);
    println(20, "  Maximum bandwidths:");
    for (auto bw : this->band_max) println(20, bw);
    println(20, std::endl);
}

template <int D> MultiResolutionAnalysis<2> MWOperator<D>::getOperatorMRA() const {
    const BoundingBox<D> &box = this->MRA.getWorldBox();
    const ScalingBasis &basis = this->MRA.getScalingBasis();

    int reach = this->oper_reach + 1;
    if (reach < 0) {
        for (int i = 0; i < D; i++) {
            if (box.size(i) > reach) reach = box.size(i);
        }
    }
    auto l = std::array<int, 2>{};
    auto nbox = std::array<int, 2>{reach, reach};
    // Zero in argument since operators are only implemented
    // for uniform scaling factor
    auto sf = std::array<double, 2>{box.getScalingFactor(0), box.getScalingFactor(0)};

    BoundingBox<2> oper_box(this->oper_root, l, nbox, sf);
    auto oper_mra = MultiResolutionAnalysis<2>(oper_box, basis);
    return oper_mra;
}

template <int D> template <typename T> void MWOperator<D>::checkIdentityInput(MWTree<D, T> &inp, double tol) const {
    if (this->identity_bw == nullptr) return;
    double inp_norm = std::sqrt(inp.getSquareNorm());
    for (size_t i = 0; i < this->oper_exp.size(); i++) {
        int id_mask = 0;
        for (int d = 0; d < D; d++)
            if (isIdentity(i, d)) id_mask |= (1 << d);
        if (id_mask == 0) continue;
        int allowed = getIdentityDepth(i);
        double lost2 = 0.0;
        int deepest = -1;
        TreeIterator<D, T> it(inp);
        while (it.next()) {
            MWNode<D, T> &node = it.getNode();
            if (not node.isBranchNode() or node.isGenNode() or not node.hasCoefs()) continue;
            int depth = node.getScale() - this->oper_root;
            if (depth < allowed) continue;
            const T *c = node.getCoefs();
            int size = node.getKp1_d();
            double node_lost2 = 0.0;
            for (int comp = 1; comp < node.getTDim(); comp++) {
                if ((comp & id_mask) == 0) continue;
                for (int k = comp * size; k < (comp + 1) * size; k++) node_lost2 += std::norm(c[k]);
            }
            if (node_lost2 > 0.0) deepest = std::max(deepest, depth);
            lost2 += node_lost2;
        }
        if (std::sqrt(lost2) > tol * inp_norm) {
            std::ostringstream msg;
            msg << "Separable term " << i << ": the input has wavelet content in an identity direction down to depth "
                << deepest << " (scales below the operator root), but identity_depth is " << allowed
                << " (relative norm of the unresolved part " << std::sqrt(lost2) / inp_norm << " > " << tol
                << "). Build the operator with identity_depth >= " << deepest + 1 << ".";
            throw std::runtime_error(msg.str());
        }
    }
}

template void MWOperator<1>::checkIdentityInput<double>(MWTree<1, double> &, double) const;
template void MWOperator<2>::checkIdentityInput<double>(MWTree<2, double> &, double) const;
template void MWOperator<3>::checkIdentityInput<double>(MWTree<3, double> &, double) const;
template void MWOperator<1>::checkIdentityInput<ComplexDouble>(MWTree<1, ComplexDouble> &, double) const;
template void MWOperator<2>::checkIdentityInput<ComplexDouble>(MWTree<2, ComplexDouble> &, double) const;
template void MWOperator<3>::checkIdentityInput<ComplexDouble>(MWTree<3, ComplexDouble> &, double) const;

template class MWOperator<1>;
template class MWOperator<2>;
template class MWOperator<3>;

} // namespace mrcpp
