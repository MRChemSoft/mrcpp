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
 * For information on how to get additional information about MRCPP:
 * <https://mrcpp.readthedocs.io/>
 */

#include "partial_products.h"

#include <map>
#include <memory>
#include <utility>

#include "TreeBuilder.h"
#include "TreeCalculator.h"
#include "WaveletAdaptor.h"
#include "grid.h"
#include "trees/FunctionNode.h"
#include "trees/MultiResolutionAnalysis.h"
#include "utils/Printer.h"
#include "utils/math_utils.h"
#include "utils/tree_utils.h"

namespace mrcpp {

namespace {

template <typename T> inline T conj_of(const T &x) {
    if constexpr (std::is_same_v<T, ComplexDouble>) {
        return std::conj(x);
    } else {
        return x;
    }
}

/// The two in-plane directions a < b of the 3D direction dir
inline std::pair<int, int> plane_dirs(int dir) {
    if (dir < 0 or dir > 2) MSG_ABORT("dir must be 0, 1 or 2");
    int a = (dir == 0) ? 1 : 0;
    int b = (dir == 2) ? 1 : 2;
    return {a, b};
}

/// Same order, root scale, root boxes and scaling factors in the corresponding directions
template <int D> void check_compatible(const MultiResolutionAnalysis<3> &mra3, const MultiResolutionAnalysis<D> &mra, const std::array<int, D> &map, const char *what) {
    const auto &b3 = mra3.getWorldBox();
    const auto &b = mra.getWorldBox();
    bool ok = (mra.getOrder() == mra3.getOrder()) and (mra.getRootScale() == mra3.getRootScale());
    ok = ok and (mra.getScalingBasis().getScalingType() == mra3.getScalingBasis().getScalingType());
    for (int d = 0; d < D; d++) {
        int e = map[d];
        ok = ok and (b.size(d) == b3.size(e));
        ok = ok and (b.getCornerIndex().getTranslation(d) == b3.getCornerIndex().getTranslation(e));
        ok = ok and (std::abs(b.getScalingFactor(d) - b3.getScalingFactor(e)) < 1.0e-14 * b3.getScalingFactor(e));
    }
    if (not ok) MSG_ABORT("Incompatible " << what << " tree: order, root scale, root boxes and scaling factors must match the 3D tree");
}

template <int D, typename T> void check_empty(const FunctionTree<D, T> &tree, const char *what) {
    if (tree.getNNodes() != tree.getRootBox().size()) MSG_ABORT(what << " tree must be empty (root nodes only)");
}

} // namespace

/*
 * partial_dot
 */
template <typename T> void partial_dot(std::vector<FunctionTree<1, T> *> &out, std::vector<FunctionTree<2, T> *> &chi, FunctionTree<3, T> &phi, int dir) {
    const int M = static_cast<int>(chi.size());
    if (static_cast<int>(out.size()) != M) MSG_ABORT("partial_dot: out and chi differ in length");
    if (M == 0) return;
    auto [a, b] = plane_dirs(dir);
    const auto &mra3 = phi.getMRA();
    for (int m = 0; m < M; m++) {
        check_compatible<2>(mra3, chi[m]->getMRA(), {a, b}, "2D");
        check_compatible<1>(mra3, out[m]->getMRA(), {dir}, "1D output");
        check_empty(*out[m], "partial_dot: output");
    }

    const int kp1 = phi.getKp1();
    const int kp1_2 = kp1 * kp1;
    const int kp1_3 = kp1_2 * kp1;
    int st[3] = {1, kp1, kp1_2};

    // End nodes of phi; each stands for its 8 children (scaling coefficients from its s and w)
    const int nLeaves = phi.getNEndNodes();
    std::vector<MWNode<3, T> *> leaves(nLeaves);
    for (int i = 0; i < nLeaves; i++) leaves[i] = &phi.getEndMWNode(i);

    // Scaling coefficients of every chi at the four xy cells of each leaf's children
    // (getNode generates nodes where chi is coarser; serial, it modifies the trees)
    std::vector<const T *> chiCoefs(static_cast<size_t>(nLeaves) * 4 * M, nullptr);
    for (int i = 0; i < nLeaves; i++) {
        const auto &idx = leaves[i]->getNodeIndex();
        int n1 = idx.getScale() + 1;
        for (int c = 0; c < 4; c++) {
            NodeIndex<2> idx2(n1, {2 * idx.getTranslation(a) + (c & 1), 2 * idx.getTranslation(b) + ((c >> 1) & 1)});
            for (int m = 0; m < M; m++) chiCoefs[(static_cast<size_t>(i) * 4 + c) * M + m] = chi[m]->getNode(idx2).getCoefs();
        }
    }

    // Contributions per 1D node (scale, translation): M blocks of kp1 scaling coefficients
    using Key = std::pair<int, int>;
    std::map<Key, std::vector<T>> acc;

#pragma omp parallel num_threads(mrcpp_get_num_threads())
    {
        std::map<Key, std::vector<T>> loc;
        std::vector<T> sc(8 * kp1_3);
#pragma omp for schedule(guided)
        for (int i = 0; i < nLeaves; i++) {
            MWNode<3, T> &leaf = *leaves[i];
            tree_utils::mw_transform(phi, leaf.getCoefs(), sc.data(), false, kp1_3, true);
            const auto &idx = leaf.getNodeIndex();
            int n1 = idx.getScale() + 1;
            for (int gt = 0; gt < 8; gt++) {
                int c = ((gt >> a) & 1) + 2 * ((gt >> b) & 1);
                Key key{n1, 2 * idx.getTranslation(dir) + ((gt >> dir) & 1)};
                auto &v = loc[key];
                if (v.empty()) v.assign(static_cast<size_t>(M) * kp1, T(0));
                const T *s = sc.data() + gt * kp1_3;
                for (int m = 0; m < M; m++) {
                    const T *t = chiCoefs[(static_cast<size_t>(i) * 4 + c) * M + m];
                    T *vm = v.data() + static_cast<size_t>(m) * kp1;
                    for (int ib = 0; ib < kp1; ib++) {
                        for (int ia = 0; ia < kp1; ia++) {
                            T tc = conj_of(t[ia + kp1 * ib]);
                            if (tc == T(0)) continue;
                            const T *sp = s + ia * st[a] + ib * st[b];
                            for (int k = 0; k < kp1; k++) vm[k] += tc * sp[k * st[dir]];
                        }
                    }
                }
            }
        }
#pragma omp critical(partial_dot_merge)
        for (auto &[key, v] : loc) {
            auto &w = acc[key];
            if (w.empty()) {
                w = std::move(v);
            } else {
                for (size_t j = 0; j < v.size(); j++) w[j] += v[j];
            }
        }
    }
    for (int m = 0; m < M; m++) chi[m]->deleteGenerated();

    // Assemble each 1D tree: grid = union of the cells; coarse contributions are
    // pushed down (exact two-scale relation, no wavelets) to the end nodes
    std::vector<T> in(2 * kp1), ch(2 * kp1);
    for (int m = 0; m < M; m++) {
        FunctionTree<1, T> &f = *out[m];
        for (size_t r = 0; r < f.getRootBox().size(); r++) {
            MWNode<1, T> &root = f.getRootMWNode(r);
            root.zeroCoefs();
            root.setHasCoefs();
        }
        for (auto &kv : acc) f.getNode(NodeIndex<1>(kv.first.first, {kv.first.second}), true);

        std::map<Key, std::vector<T>> work;
        for (auto &kv : acc) work[kv.first].assign(kv.second.begin() + static_cast<size_t>(m) * kp1, kv.second.begin() + static_cast<size_t>(m + 1) * kp1);
        for (auto it = work.begin(); it != work.end(); ++it) { // ascending scale; children are inserted behind
            const auto &key = it->first;
            MWNode<1, T> *node = f.findNode(NodeIndex<1>(key.first, {key.second}));
            if (node == nullptr) MSG_ABORT("partial_dot: missing 1D node");
            const auto &v = it->second;
            if (node->isBranchNode()) {
                for (int k = 0; k < kp1; k++) {
                    in[k] = v[k];
                    in[kp1 + k] = T(0);
                }
                tree_utils::mw_transform(f, in.data(), ch.data(), true, kp1, true);
                for (int c = 0; c < 2; c++) {
                    auto &w = work[Key{key.first + 1, 2 * key.second + c}];
                    if (w.empty()) w.assign(kp1, T(0));
                    for (int k = 0; k < kp1; k++) w[k] += ch[c * kp1 + k];
                }
            } else {
                T *coefs = node->getCoefs();
                for (int k = 0; k < kp1; k++) coefs[k] += v[k];
            }
        }
        f.resetEndNodeTable();
        for (int i = 0; i < f.getNEndNodes(); i++) {
            MWNode<1, T> &node = f.getEndMWNode(i);
            node.setHasCoefs();
            node.calcNorms();
        }
        f.mwTransform(BottomUp);
        f.calcSquareNorm();
    }
}

template <typename T> void partial_dot(FunctionTree<1, T> &out, FunctionTree<2, T> &chi, FunctionTree<3, T> &phi, int dir) {
    std::vector<FunctionTree<1, T> *> o{&out};
    std::vector<FunctionTree<2, T> *> c{&chi};
    partial_dot(o, c, phi, dir);
}

/*
 * outer products
 */
namespace {

template <typename T> class OuterCalculator final : public TreeCalculator<3, T> {
public:
    OuterCalculator(const std::vector<T> &coefs, std::vector<FunctionTree<1, T> *> &c, std::vector<FunctionTree<2, T> *> &chi, int dir, FunctionTree<3, T> *base)
            : coefs(coefs)
            , c(c)
            , chi(chi)
            , dir(dir)
            , base(base) {
        auto ab = plane_dirs(dir);
        this->a = ab.first;
        this->b = ab.second;
    }

private:
    const std::vector<T> &coefs;
    std::vector<FunctionTree<1, T> *> &c;
    std::vector<FunctionTree<2, T> *> &chi;
    int dir, a{0}, b{1};
    FunctionTree<3, T> *base;

    void calcNode(MWNode<3, T> &node) override {
        const int kp1 = node.getKp1();
        const int kp1_2 = kp1 * kp1;
        const int kp1_3 = kp1_2 * kp1;
        const int st[3] = {1, kp1, kp1_2};
        const auto &idx = node.getNodeIndex();
        int n = idx.getScale();
        T *out = node.getCoefs();
        // Generated nodes (below a leaf) hold only their scaling block: their wavelet blocks are zero
        for (int i = 0; i < 8 * kp1_3; i++) out[i] = T(0);
        if (base != nullptr) {
            const MWNode<3, T> &bn = base->getNode(idx);
            const int nb = bn.isGenNode() ? kp1_3 : 8 * kp1_3;
            const T *bc = bn.getCoefs();
            for (int i = 0; i < nb; i++) out[i] = bc[i];
        }
        NodeIndex<1> idx1(n, {idx.getTranslation(dir)});
        NodeIndex<2> idx2(n, {idx.getTranslation(a), idx.getTranslation(b)});
        for (size_t m = 0; m < c.size(); m++) {
            const MWNode<1, T> &n1 = c[m]->getNode(idx1);   // 2 blocks of kp1
            const MWNode<2, T> &n2 = chi[m]->getNode(idx2); // 4 blocks of kp1^2
            const T *u = n1.getCoefs();
            const T *t = n2.getCoefs();
            const int nu = n1.isGenNode() ? 1 : 2, nt = n2.isGenNode() ? 1 : 4;
            const T w = coefs[m];
            for (int gt = 0; gt < 8; gt++) {
                if (((gt >> dir) & 1) >= nu) continue;
                if ((((gt >> a) & 1) + 2 * ((gt >> b) & 1)) >= nt) continue;
                const T *ub = u + ((gt >> dir) & 1) * kp1;
                const T *tb = t + (((gt >> a) & 1) + 2 * ((gt >> b) & 1)) * kp1_2;
                T *ob = out + gt * kp1_3;
                for (int k = 0; k < kp1; k++) {
                    T wu = w * ub[k];
                    if (wu == T(0)) continue;
                    for (int ib = 0; ib < kp1; ib++)
                        for (int ia = 0; ia < kp1; ia++) ob[ia * st[a] + ib * st[b] + k * st[dir]] += wu * tb[ia + kp1 * ib];
                }
            }
        }
        node.setHasCoefs();
        node.calcNorms();
    }
};

template <typename T>
void build_outer(double prec,
                 FunctionTree<3, T> &out,
                 const std::vector<T> &coefs,
                 std::vector<FunctionTree<1, T> *> &c,
                 std::vector<FunctionTree<2, T> *> &chi,
                 int dir,
                 int maxIter,
                 bool absPrec,
                 FunctionTree<3, T> *base) {
    if (coefs.size() != c.size() or c.size() != chi.size()) MSG_ABORT("outer: coefs, c and chi differ in length");
    auto [a, b] = plane_dirs(dir);
    const auto &mra3 = out.getMRA();
    for (size_t m = 0; m < c.size(); m++) {
        check_compatible<2>(mra3, chi[m]->getMRA(), {a, b}, "2D");
        check_compatible<1>(mra3, c[m]->getMRA(), {dir}, "1D");
    }
    TreeBuilder<3, T> builder;
    WaveletAdaptor<3, T> adaptor(prec, mra3.getMaxScale(), absPrec);
    OuterCalculator<T> calculator(coefs, c, chi, dir, base);
    builder.build(out, calculator, adaptor, maxIter);
    out.mwTransform(BottomUp);
    out.calcSquareNorm();
    for (auto *f : c) f->deleteGenerated();
    for (auto *f : chi) f->deleteGenerated();
    if (base != nullptr) base->deleteGenerated();
}

} // namespace

template <typename T>
void outer_sum(double prec, FunctionTree<3, T> &out, const std::vector<T> &coefs, std::vector<FunctionTree<1, T> *> &c, std::vector<FunctionTree<2, T> *> &chi, int dir, int maxIter, bool absPrec) {
    check_empty(out, "outer: output");
    build_outer<T>(prec, out, coefs, c, chi, dir, maxIter, absPrec, static_cast<FunctionTree<3, T> *>(nullptr));
}

template <typename T> void outer(double prec, FunctionTree<3, T> &out, FunctionTree<1, T> &c, FunctionTree<2, T> &chi, int dir, int maxIter, bool absPrec) {
    std::vector<T> w{T(1)};
    std::vector<FunctionTree<1, T> *> cv{&c};
    std::vector<FunctionTree<2, T> *> xv{&chi};
    outer_sum(prec, out, w, cv, xv, dir, maxIter, absPrec);
}

template <typename T> void add_outer(double prec, FunctionTree<3, T> &out, T coef, FunctionTree<1, T> &c, FunctionTree<2, T> &chi, int dir, int maxIter, bool absPrec) {
    auto old = std::make_unique<FunctionTree<3, T>>(out.getMRA());
    copy_grid(*old, out);
    copy_func(*old, out);
    out.clear();
    std::vector<T> w{coef};
    std::vector<FunctionTree<1, T> *> cv{&c};
    std::vector<FunctionTree<2, T> *> xv{&chi};
    build_outer(prec, out, w, cv, xv, dir, maxIter, absPrec, old.get());
}

#define PARTIAL_PRODUCTS_INSTANTIATE(T)                                                                                                                                                                \
    template void partial_dot<T>(std::vector<FunctionTree<1, T> *> &, std::vector<FunctionTree<2, T> *> &, FunctionTree<3, T> &, int);                                                                 \
    template void partial_dot<T>(FunctionTree<1, T> &, FunctionTree<2, T> &, FunctionTree<3, T> &, int);                                                                                               \
    template void outer_sum<T>(double, FunctionTree<3, T> &, const std::vector<T> &, std::vector<FunctionTree<1, T> *> &, std::vector<FunctionTree<2, T> *> &, int, int, bool);                        \
    template void outer<T>(double, FunctionTree<3, T> &, FunctionTree<1, T> &, FunctionTree<2, T> &, int, int, bool);                                                                                  \
    template void add_outer<T>(double, FunctionTree<3, T> &, T, FunctionTree<1, T> &, FunctionTree<2, T> &, int, int, bool);

PARTIAL_PRODUCTS_INSTANTIATE(double)
PARTIAL_PRODUCTS_INSTANTIATE(ComplexDouble)

} // namespace mrcpp
