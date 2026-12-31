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

#include "SeparableConvolution.h"

#include <algorithm>
#include <cmath>
#include <memory>

#include "core/InterpolatingBasis.h"
#include "core/LegendreBasis.h"
#include "functions/Gaussian.h"
#include "treebuilders/CrossCorrelationCalculator.h"
#include "treebuilders/OperatorAdaptor.h"
#include "treebuilders/TreeAdaptor.h"
#include "treebuilders/TreeBuilder.h"
#include "treebuilders/grid.h"
#include "treebuilders/project.h"
#include "trees/OperatorTree.h"
#include "utils/Printer.h"
#include "utils/math_utils.h"

namespace mrcpp {

namespace {
/// A unit Gaussian of width w at 0, only for build_grid (grid hint of a general kernel)
GaussExp<1> width_gauss(double w) {
    GaussExp<1> g;
    g.append(GaussFunc<1>(1.0 / (w * w), 1.0));
    return g;
}

/* Operator adaptor that, besides the usual OperatorAdaptor rule (split row/column 0
 * nodes with non-zero wavelet parts), keeps splitting row/column 0 nodes down to a
 * minimum depth wherever the scaling-scaling (T) block is above the band threshold
 * prec / (8 * 2^depth) used by OperatorTree::calcBandWidth. */
class DepthOperatorAdaptor final : public TreeAdaptor<2, double> {
public:
    DepthOperatorAdaptor(double prec, int maxScale, int minDepth)
            : TreeAdaptor<2, double>(maxScale)
            , prec(prec)
            , minDepth(minDepth) {}

protected:
    double prec;
    int minDepth;

    bool splitNode(const MWNode<2, double> &node) const override {
        const auto &idx = node.getNodeIndex();
        if (idx[0] != 0 and idx[1] != 0) return false;
        for (int i = 1; i < 4; i++)
            if (node.getComponentNorm(i) > 0.0) return true;
        int depth = node.getDepth();
        if (depth + 1 >= this->minDepth) return false;
        double thrs = std::max(MachinePrec, this->prec / (8.0 * (1 << depth)));
        return node.getComponentNorm(0) > thrs;
    }
};
} // namespace

template <int D>
SeparableConvolution<D>::SeparableConvolution(const MultiResolutionAnalysis<D> &mra, const SeparableKernel<D> &kernel, double prec, int identity_depth)
        : ConvolutionOperator<D>(mra)
        , identityDepth(identity_depth) {
    int oldlevel = Printer::setPrintLevel(0);
    this->setBuildPrec(prec);
    initializeSeparable(kernel, prec / 10.0, prec);
    Printer::setPrintLevel(oldlevel);
}

template <int D>
SeparableConvolution<D>::SeparableConvolution(const MultiResolutionAnalysis<D> &mra, const SeparableKernel<D> &kernel, double prec, int root, int reach, int identity_depth)
        : ConvolutionOperator<D>(mra, root, reach)
        , identityDepth(identity_depth) {
    int oldlevel = Printer::setPrintLevel(0);
    this->setBuildPrec(prec);
    initializeSeparable(kernel, prec / 100.0, prec);
    Printer::setPrintLevel(oldlevel);
}

template <int D> void SeparableConvolution<D>::initializeSeparable(const SeparableKernel<D> &kernel, double k_prec, double o_prec) {
    if (kernel.empty()) MSG_ABORT("Empty separable kernel");
    if (this->identityDepth > MaxDepth) MSG_ABORT("identity_depth beyond MaxDepth");
    auto k_mra = this->getKernelMRA();
    auto o_mra = this->getOperatorMRA();

    TreeBuilder<2> builder;
    OperatorAdaptor<double> adaptor(o_prec, o_mra.getMaxScale());

    int M = static_cast<int>(kernel.size());
    std::vector<std::array<OperatorTree<double> *, D>> trees(M);
    std::vector<int> id_depths(M, -1);
    for (int t = 0; t < M; t++) {
        const auto &term = kernel[t];
        if (term.coef == 0.0) MSG_ABORT("Separable term with zero coefficient");
        int nOper = 0, first = -1;
        for (int d = 0; d < D; d++)
            if (not term.identity[d]) {
                nOper++;
                if (first < 0) first = d;
            }
        if (nOper == 0) MSG_ABORT("Separable term with the identity in every direction");

        // Balance the non-identity factors by their L1 norms; sign on the first of them
        std::array<double, D> nu{};
        double prod = std::abs(term.coef);
        for (int d = 0; d < D; d++) {
            if (term.identity[d]) continue;
            if (term.funcs[d]) {
                // General kernel: L1 norm from the projection of |f|
                const auto &f = term.funcs[d];
                FunctionTree<1> abs_tree(k_mra);
                if (term.widths[d] > 0.0) mrcpp::build_grid(abs_tree, width_gauss(term.widths[d]));
                std::function<double(const Coord<1> &)> af = [&f](const Coord<1> &r) { return std::abs(f(r[0])); };
                mrcpp::project<1, double>(k_prec, abs_tree, af);
                nu[d] = abs_tree.integrate();
                if (not(nu[d] > 0.0)) MSG_ABORT("General kernel factor with zero L1 norm (not resolved by the projection? give a width)");
                prod *= nu[d];
                continue;
            }
            const auto &F = term.factors[d];
            if (F.size() == 0) MSG_ABORT("Empty factor in separable term");
            for (size_t k = 0; k < F.size(); k++) nu[d] += std::abs(F.getCoef(k)) * std::sqrt(pi / F.getFunc(k).getExp()[0]);
            prod *= nu[d];
        }
        double G = std::pow(prod, 1.0 / nOper);

        // Project the balanced factors and expand each into an operator tree
        std::array<std::unique_ptr<FunctionTree<1>>, D> k_trees;
        std::array<std::unique_ptr<OperatorTree<double>>, D> o_trees;
        for (int d = 0; d < D; d++) {
            if (term.identity[d]) continue;
            double s = G / nu[d];
            if (d == first) s = std::copysign(s, term.coef);
            k_trees[d] = std::make_unique<FunctionTree<1>>(k_mra);
            if (term.funcs[d]) {
                const auto &f = term.funcs[d];
                if (term.widths[d] > 0.0) mrcpp::build_grid(*k_trees[d], width_gauss(term.widths[d]));
                std::function<double(const Coord<1> &)> sf = [&f, s](const Coord<1> &r) { return s * f(r[0]); };
                mrcpp::project<1, double>(k_prec, *k_trees[d], sf);
            } else {
                GaussExp<1> k_func = term.factors[d];
                k_func *= s;
                mrcpp::build_grid(*k_trees[d], k_func);      // Empty grid adapted to each Gaussian's width
                mrcpp::project(k_prec, *k_trees[d], k_func); // The whole factor as one 1D kernel
            }

            CrossCorrelationCalculator calculator(*k_trees[d]);
            o_trees[d] = std::make_unique<OperatorTree<double>>(o_mra, o_prec);
            builder.build(*o_trees[d], calculator, adaptor, -1);
        }

        // Common depth. An operator tree ends where the wavelet blocks of its factor
        // vanish: in 1D, the non-standard form needs the scaling-scaling (T) block
        // only at the coarsest scale. In D dimensions, a component with wavelets in
        // one direction uses the T blocks of the other directions at the same scale,
        // for every translation in their band. Without this, a smooth (wide) factor
        // combined with a narrow one, or the smooth tail of a factor that is deep only
        // near the diagonal (a cusp), loses those components at the finer scales.
        // So each factor is rebuilt with its T blocks down to the largest depth of the
        // other directions of the term (where they still have wavelet blocks).
        // An identity direction has wavelet blocks at every depth; it stands for
        // identity_depth, by default the depth of the deepest other factor.
        int id_depth = this->identityDepth;
        if (id_depth < 0) {
            id_depth = 0;
            for (int d = 0; d < D; d++)
                if (not term.identity[d]) id_depth = std::max(id_depth, o_trees[d]->getDepth());
        }
        if (nOper < D) id_depths[t] = id_depth;
        std::array<int, D> depths;
        for (int d = 0; d < D; d++) depths[d] = term.identity[d] ? id_depth : o_trees[d]->getDepth();
        for (int d = 0; D > 1 and d < D; d++) {
            if (term.identity[d]) continue;
            int depth = 0;
            for (int e = 0; e < D; e++)
                if (e != d) depth = std::max(depth, depths[e]);
            DepthOperatorAdaptor d_adaptor(o_prec, o_mra.getMaxScale(), depth);
            CrossCorrelationCalculator calculator(*k_trees[d]);
            o_trees[d] = std::make_unique<OperatorTree<double>>(o_mra, o_prec);
            builder.build(*o_trees[d], calculator, d_adaptor, -1);
        }

        for (int d = 0; d < D; d++) {
            trees[t][d] = nullptr;
            if (term.identity[d]) continue;
            o_trees[d]->mwTransform(BottomUp);
            o_trees[d]->calcSquareNorm();
            o_trees[d]->setupOperNodeCache();
            trees[t][d] = o_trees[d].get();
            this->raw_exp.push_back(std::move(o_trees[d]));
        }
    }

    this->initOperExp(M);
    for (int t = 0; t < M; t++) this->setIdentityDepth(t, id_depths[t]);
    for (int t = 0; t < M; t++)
        for (int d = 0; d < D; d++) {
            if (trees[t][d] == nullptr)
                this->assignIdentity(t, d);
            else
                this->assign(t, d, trees[t][d]);
        }
}

std::function<double(double)> kernel_from_tree(const FunctionTree<1> &tree) {
    const auto &box = tree.getMRA().getWorldBox();
    double lo = box.getLowerBound(0), hi = box.getUpperBound(0);
    return [&tree, lo, hi](double x) { return (x > lo and x < hi) ? tree.evalf({x}) : 0.0; };
}

template class SeparableConvolution<1>;
template class SeparableConvolution<2>;
template class SeparableConvolution<3>;

} // namespace mrcpp
