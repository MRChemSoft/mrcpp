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

#include "ConvolutionCalculator.h"

#include <algorithm>
#include <type_traits>
#include "operators/ConvolutionOperator.h"
#include "operators/OperatorState.h"
#include "trees/BandWidth.h"
#include "trees/FunctionNode.h"
#include "trees/OperatorNode.h"
#include "utils/Printer.h"
#include "utils/Timer.h"
#include "utils/math_utils.h"
#include "utils/periodic_utils.h"
#include "utils/tree_utils.h"

#ifdef HAVE_BLAS
extern "C" {
#include BLAS_H
}
#endif

using Eigen::MatrixXd;
using Eigen::MatrixXi;

namespace mrcpp {

namespace {
ConvolutionAlgorithm global_convolution_algorithm = ConvolutionAlgorithm::FactorizedBand;
} // namespace

/** @brief Select the algorithm used by subsequent convolution operator applications */
void set_convolution_algorithm(ConvolutionAlgorithm alg) {
    global_convolution_algorithm = alg;
}

ConvolutionAlgorithm get_convolution_algorithm() {
    return global_convolution_algorithm;
}

template <int D, typename T>
ConvolutionCalculator<D, T>::ConvolutionCalculator(double p, ConvolutionOperator<D> &o, FunctionTree<D, T> &f, int depth)
        : maxDepth(depth)
        , prec(p)
        , oper(&o)
        , fTree(&f)
        , algorithm(get_convolution_algorithm()) {
    // FactorizedBand is implemented for real operators only
    if (this->oper->iscomplex()) this->algorithm = ConvolutionAlgorithm::Original;
    if (this->maxDepth > MaxDepth) MSG_ABORT("Beyond MaxDepth");
    initBandSizes();
    initTimers();
}

template <int D, typename T> ConvolutionCalculator<D, T>::~ConvolutionCalculator() {
    clearTimers();
    this->operStat.flushNodeCounters();
    println(10, this->operStat);
    for (size_t i = 0; i < this->bandSizes.size(); i++) { delete this->bandSizes[i]; }
}

template <int D, typename T> void ConvolutionCalculator<D, T>::initTimers() {
    int nThreads = mrcpp_get_max_threads();
    for (int i = 0; i < nThreads; i++) {
        this->band_t.push_back(new Timer(false));
        this->calc_t.push_back(new Timer(false));
        this->norm_t.push_back(new Timer(false));
    }
}

template <int D, typename T> void ConvolutionCalculator<D, T>::clearTimers() {
    int nThreads = mrcpp_get_max_threads();
    for (int i = 0; i < nThreads; i++) {
        delete this->band_t[i];
        delete this->calc_t[i];
        delete this->norm_t[i];
    }
    this->band_t.clear();
    this->calc_t.clear();
    this->norm_t.clear();
}

template <int D, typename T> void ConvolutionCalculator<D, T>::printTimers() const {
    int oldprec = Printer::setPrecision(1);
    int nThreads = mrcpp_get_max_threads();
    printout(20, "\n\nthread ");
    for (int i = 0; i < nThreads; i++) printout(20, std::setw(9) << i);
    printout(20, "\nband     ");
    for (int i = 0; i < nThreads; i++) printout(20, this->band_t[i]->elapsed() << "  ");
    printout(20, "\ncalc     ");
    for (int i = 0; i < nThreads; i++) printout(20, this->calc_t[i]->elapsed() << "  ");
    printout(20, "\nnorm     ");
    for (int i = 0; i < nThreads; i++) printout(20, this->norm_t[i]->elapsed() << "  ");
    printout(20, "\n\n");
    Printer::setPrecision(oldprec);
}

/** Initialize the number of nodes formally within the bandwidth of an
 operator. The band size is used for thresholding. */
template <int D, typename T> void ConvolutionCalculator<D, T>::initBandSizes() {
    for (size_t i = 0; i < this->oper->size(); i++) {
        // IMPORTANT: only 0-th dimension!
        const BandWidth &bw = this->oper->getBandWidth(i, 0);
        auto *bsize = new MatrixXi(this->maxDepth, this->nComp2 + 1);
        bsize->setZero();
        for (int j = 0; j < this->maxDepth; j++) { calcBandSizeFactor(*bsize, j, bw); }
        this->bandSizes.push_back(bsize);
    }
}

/** Calculate the number of nodes within the bandwidth
 * of an operator. Currently this routine ignores the fact that
 * there are edges on the world box, and thus over estimates
 * the number of nodes. This is different from the previous version. */
template <int D, typename T> void ConvolutionCalculator<D, T>::calcBandSizeFactor(MatrixXi &bs, int depth, const BandWidth &bw) {
    for (int gt = 0; gt < this->nComp; gt++) {
        for (int ft = 0; ft < this->nComp; ft++) {
            int k = gt * this->nComp + ft;
            int totNodes = 1;
            for (int i = 0; i < D; i++) {
                int oIdx = 2 * ((gt >> i) & 1) + ((ft >> i) & 1);
                int width = bw.getWidth(depth, oIdx);
                if (width < 0) {
                    bs(depth, k) = 0;
                    continue;
                }
                totNodes *= 2 * width + 1;
            }
            bs(depth, k) = totNodes * this->nComp2;
        }
    }
    bs(depth, this->nComp2) = bs.row(depth).maxCoeff();
}

/** Return a vector of nodes in F affected by O, given a node in G */
template <int D, typename T> MWNodeVector<D, T> *ConvolutionCalculator<D, T>::makeOperBand(const MWNode<D, T> &gNode, std::vector<NodeIndex<D>> &idx_band) {
    auto *band = new MWNodeVector<D, T>;

    int o_depth = gNode.getScale() - this->oper->getOperatorRoot();
    int width = this->oper->getMaxBandWidth(o_depth);

    bool periodic = gNode.getMWTree().isPeriodic();
    int reach = this->oper->getOperatorReach();

    if (width >= 0) {
        const NodeBox<D, T> &fWorld = this->fTree->getRootBox();
        const NodeIndex<D> &cIdx = fWorld.getCornerIndex();
        const NodeIndex<D> &gIdx = gNode.getNodeIndex();

        int nbox[D];
        int scale = gNode.getScale();
        NodeIndex<D> sIdx(scale); // start index
        NodeIndex<D> eIdx(scale); // end index
        for (int i = 0; i < D; i++) {
            sIdx[i] = gIdx[i] - width;
            eIdx[i] = gIdx[i] + width;
            // We need to consider the world borders
            int nboxes = fWorld.size(i) * (1 << o_depth);
            int c_i = cIdx[i] * (1 << o_depth);
            if (not periodic) {
                if (sIdx[i] < c_i) sIdx[i] = c_i;
                if (eIdx[i] > c_i + nboxes - 1) eIdx[i] = c_i + nboxes - 1;
            } else {
                if (sIdx[i] < c_i * reach) sIdx[i] = c_i * reach;
                if (eIdx[i] > (c_i + nboxes) * reach - 1) eIdx[i] = (c_i + nboxes) * reach - 1;
            }
            nbox[i] = eIdx[i] - sIdx[i] + 1;
        }

        fillOperBand(band, idx_band, sIdx, nbox, D - 1);
    }
    return band;
}

/** Recursively retrieve all reachable f-nodes within the bandwidth. */
template <int D, typename T> void ConvolutionCalculator<D, T>::fillOperBand(MWNodeVector<D, T> *band, std::vector<NodeIndex<D>> &idx_band, NodeIndex<D> &idx, const int *nbox, int dim) {
    int l_start = idx[dim];
    for (int j = 0; j < nbox[dim]; j++) {
        // Recurse until dim == 0
        if (dim > 0) {
            fillOperBand(band, idx_band, idx, nbox, dim - 1);
            idx[dim]++;
            continue;
        }
        if (not manipulateOperator) {
            MWNode<D, T> &fNode = this->fTree->getNode(idx);
            idx_band.push_back(idx);
            band->push_back(&fNode);

        } else {
            const auto oper_scale = this->oper->getOperatorRoot();
            if (oper_scale == 0) {
                if (periodic::in_unit_cell<D>(idx) and onUnitcell) {
                    MWNode<D, T> &fNode = this->fTree->getNode(idx);
                    idx_band.push_back(idx);
                    band->push_back(&fNode);
                }
                if (not periodic::in_unit_cell<D>(idx) and not onUnitcell) {
                    MWNode<D, T> &fNode = this->fTree->getNode(idx);
                    idx_band.push_back(idx);
                    band->push_back(&fNode);
                }
            } else if (oper_scale < 0) {
                if (periodic::in_unit_cell<D>(idx) and onUnitcell) {
                    MWNode<D, T> &fNode = this->fTree->getNode(idx);
                    idx_band.push_back(idx);
                    band->push_back(&fNode);
                }
                if (not onUnitcell) MSG_ABORT("Cannot do with negative operator scale");
            } else
                MSG_ABORT("Cannot manipulate operators with positive operator scale");
        }
        idx[dim]++;
    }
    idx[dim] = l_start;
}

template <int D, typename T> void ConvolutionCalculator<D, T>::calcNode(MWNode<D, T> &node) {
    auto &gNode = static_cast<FunctionNode<D, T> &>(node);
    gNode.zeroCoefs();

    int o_depth = gNode.getScale() - this->oper->getOperatorRoot();
    if (manipulateOperator and this->oper->getOperatorRoot() < 0) o_depth = gNode.getDepth();
    std::vector<T> tmpCoefs(gNode.getNCoefs());
    OperatorState<D, T> os(gNode, tmpCoefs.data());
    this->operStat.incrementGNodeCounters(gNode);

    // Get all nodes in f within the bandwith of O in g
    this->band_t[mrcpp_get_thread_num()]->resume();
    std::vector<NodeIndex<D>> idx_band;
    MWNodeVector<D, T> *fBand = makeOperBand(gNode, idx_band);
    this->band_t[mrcpp_get_thread_num()]->stop();

    MWTree<D, T> &gTree = gNode.getMWTree();
    double gThrs = gTree.getSquareNorm();
    if (gThrs > 0.0) {
        auto nTerms = static_cast<double>(this->oper->size());
        auto precFac = this->precFunc(gNode.getNodeIndex());
        gThrs = this->prec * precFac * std::sqrt(gThrs / nTerms);
    }

    os.gThreshold = gThrs;

    this->calc_t[mrcpp_get_thread_num()]->resume();
    if (this->algorithm == ConvolutionAlgorithm::FactorizedBand) {
        applyFactorizedBand(gNode, *fBand, idx_band, o_depth, gThrs);
    } else {
        for (size_t n = 0; n < fBand->size(); n++) {
            MWNode<D, T> &fNode = *(*fBand)[n];
            NodeIndex<D> &fIdx = idx_band[n];
            os.setFNode(fNode);
            os.setFIndex(fIdx);
            for (int ft = 0; ft < this->nComp; ft++) {
                double fNorm = fNode.getComponentNorm(ft);
                if (fNorm < MachineZero) { continue; }
                os.setFComponent(ft);
                for (int gt = 0; gt < this->nComp; gt++) {
                    if (o_depth == 0 or gt != 0 or ft != 0) {
                        os.setGComponent(gt);
                        applyOperComp(os);
                    }
                }
            }
        }
    }
    this->calc_t[mrcpp_get_thread_num()]->stop();

    this->norm_t[mrcpp_get_thread_num()]->resume();
    gNode.calcNorms();
    this->norm_t[mrcpp_get_thread_num()]->stop();
    delete fBand;
}

/** Apply each component (term) of the operator expansion to a node in f */
template <int D, typename T> void ConvolutionCalculator<D, T>::applyOperComp(OperatorState<D, T> &os) {
    double fNorm = os.fNode->getComponentNorm(os.ft);
    int o_depth = os.fNode->getScale() - this->oper->getOperatorRoot();
    for (size_t i = 0; i < this->oper->size(); i++) {
        // IMPORTANT: only 0-th dimension
        const BandWidth &bw = this->oper->getBandWidth(i, 0);
        if (os.getMaxDeltaL() > bw.getMaxWidth(o_depth)) { continue; }
        os.fThreshold = getBandSizeFactor(i, o_depth, os) * fNorm;
        applyOperator(i, os);
    }
}

/** @brief Apply a single operator component (term) to a single f-node.
 *
 * @details Apply a single operator component (term) to a single f-node.
 * Whether the operator actualy is applied is determined by a screening threshold.
 * Here we make use of the sparcity of matrices \f$ A, B, C \f$.
 *
 */
template <int D, typename T> void ConvolutionCalculator<D, T>::applyOperator(int i, OperatorState<D, T> &os) {
    MWNode<D, T> &gNode = *os.gNode;
    MWNode<D, T> &fNode = *os.fNode;

    const NodeIndex<D> &fIdx = *os.fIdx;
    const NodeIndex<D> &gIdx = gNode.getNodeIndex();
    int o_depth = gNode.getScale() - this->oper->getOperatorRoot();

    double oNorm = 1.0;
    double **oData = os.getOperData();
    ComplexDouble **oData_cplx = os.getOperDataCplx();

    // Select the active coefficient representation.
    const bool oper_cplx = this->oper->iscomplex();

    for (int d = 0; d < D; d++) {
        int oTransl = fIdx[d] - gIdx[d];

        //  The following will check the actual band width in each direction.
        //  Not needed if the thresholding at the end of this routine is active.
        int a = (os.gt & (1 << d)) >> d;
        int b = (os.ft & (1 << d)) >> d;
        int idx = (a << 1) + b;
        int oIdx = os.getOperIndex(d);

        if (oper_cplx) {
            auto &oTree = this->oper->getComponentCplx(i, d);
            if (oTree.isOutsideBand(oTransl, o_depth, idx)) { return; }
            const OperatorNode<ComplexDouble> &oNode = oTree.getNode(o_depth, oTransl);
            oNorm *= oNode.getComponentNorm(oIdx);
            oData[d] = nullptr;
            oData_cplx[d] = const_cast<ComplexDouble *>(oNode.getCoefs()) + oIdx * os.kp1_2;
        } else {
            auto &oTree = this->oper->getComponent(i, d);
            if (oTree.isOutsideBand(oTransl, o_depth, idx)) { return; }
            const OperatorNode<double> &oNode = oTree.getNode(o_depth, oTransl);
            oNorm *= oNode.getComponentNorm(oIdx);
            oData[d] = const_cast<double *>(oNode.getCoefs()) + oIdx * os.kp1_2;
            oData_cplx[d] = nullptr;
        }
    }
    double upperBound = oNorm * os.fThreshold;
    if (upperBound > os.gThreshold) {
        this->operStat.incrementFNodeCounters(fNode, os.ft, os.gt);
        tensorApplyOperComp(os);
    }
}

/** Perorm the required linear algebra operations in order to apply an
operator component to a f-node in a n-dimensional tesor space. */
template <int D, typename T> void ConvolutionCalculator<D, T>::tensorApplyOperComp(OperatorState<D, T> &os) {
    T **aux = os.getAuxData();
    double **oData = os.getOperData();
    ComplexDouble **oData_cplx = os.getOperDataCplx();
    /*
#ifdef HAVE_BLAS
    double mult = 0.0;
    for (int i = 0; i < D; i++) {
        if (oData[i] != 0) {
            if (i == D - 1) { // Last dir: Add up into g
                mult = 1.0;
            }
            const double *f = aux[i];
            double *g = const_cast<double *>(aux[i + 1]);
            cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, os.kp1_dm1, os.kp1, os.kp1, 1.0, f, os.kp1, oData[i], os.kp1, mult, g, os.kp1_dm1);
        } else {
            // Identity operator in direction i
            Eigen::Map<MatrixXd> f(aux[i], os.kp1, os.kp1_dm1);
            Eigen::Map<MatrixXd> g(aux[i + 1], os.kp1_dm1, os.kp1);
            if (oData[i] == 0) {
                if (i == D - 1) { // Last dir: Add up into g
                    g += f.transpose();
                } else {
                    g = f.transpose();
                }
            }
        }
    }
#else
    */
    for (int i = 0; i < D; i++) {
        Eigen::Map<Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>> f(aux[i], os.kp1, os.kp1_dm1);
        Eigen::Map<Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>> g(aux[i + 1], os.kp1_dm1, os.kp1);
        if (oData[i] != nullptr) {
            Eigen::Map<const MatrixXd> op(oData[i], os.kp1, os.kp1);
            if (i == D - 1) { // Last dir: Add up into g
                g.noalias() += f.transpose() * op;
            } else {
                g.noalias() = f.transpose() * op;
            }
        } else if (oData_cplx[i] != nullptr) {
            if constexpr (std::is_same<T, ComplexDouble>::value) {
                Eigen::Map<const Eigen::MatrixXcd> op(oData_cplx[i], os.kp1, os.kp1);
                if (i == D - 1) {
                    g.noalias() += f.transpose() * op;
                } else {
                    g.noalias() = f.transpose() * op;
                }
            } else {
                NOT_REACHED_ABORT; // guarded in apply: real tree, complex operator
            }
        } else {
            // Identity operator in direction i
            if (i == D - 1) { // Last dir: Add up into g
                g.noalias() += f.transpose();
            } else {
                g.noalias() = f.transpose();
            }
        }
    }
    //#endif
}

/** @brief FactorizedBand: the sum over the f-nodes in the band, factorised direction by direction.
 *
 * @details For each term i and g component gt, the (f-node, ft) items that pass the same
 * screening as Original are collected and sorted by (l_0, ft_0, l_1, ft_1, ...).
 * The sum over them is then factorised direction by direction (bandContract), and the
 * result is added directly to component gt of the g-node.
 */
template <int D, typename T>
void ConvolutionCalculator<D, T>::applyFactorizedBand(MWNode<D, T> &gNode, MWNodeVector<D, T> &fBand, std::vector<NodeIndex<D>> &idx_band, int o_depth, double gThrs) {
    const int kp1 = gNode.getKp1();
    const int kp1_2 = kp1 * kp1;
    const int kp1_d = gNode.getKp1_d();
    const NodeIndex<D> &gIdx = gNode.getNodeIndex();
    const int oper_depth = gNode.getScale() - this->oper->getOperatorRoot();
    const bool skipScaling = (o_depth != 0);

    thread_local std::vector<std::vector<T>> stackBuf;
    thread_local std::vector<double> oStack;
    stackBuf.resize(D);
    for (auto &b : stackBuf)
        if (b.size() < static_cast<size_t>(MaxChunkSize * kp1_d)) b.resize(MaxChunkSize * kp1_d);
    if (oStack.size() < static_cast<size_t>(D * MaxChunkSize * kp1_2)) oStack.resize(D * MaxChunkSize * kp1_2);

    // f-node data that does not depend on the term
    struct FInfo {
        std::array<int, D> l;
        MWNode<D, T> *fNode;
        std::array<double, (1 << D)> fNorm;
    };
    std::vector<FInfo> fInfo;
    fInfo.reserve(fBand.size());
    for (size_t n = 0; n < fBand.size(); n++) {
        FInfo f;
        f.fNode = fBand[n];
        bool nonZero = false;
        for (int ft = 0; ft < this->nComp; ft++) {
            f.fNorm[ft] = f.fNode->getComponentNorm(ft);
            if (f.fNorm[ft] >= MachineZero) nonZero = true;
        }
        if (not nonZero) continue;
        for (int d = 0; d < D; d++) f.l[d] = idx_band[n][d] - gIdx[d];
        fInfo.push_back(f);
    }

    std::vector<std::vector<BandItem>> P(this->nComp);
    T *gCoefs = gNode.getCoefs();
    double bNorm[D][4];
    bool outside[D][4];
    const double *oCoefs[D];
    for (size_t i = 0; i < this->oper->size(); i++) {
        for (auto &p : P) p.clear();
        for (auto &f : fInfo) {
            bool inBand = true;
            for (int d = 0; d < D; d++) {
                auto &oTree = this->oper->getComponent(i, d);
                const BandWidth &bw = this->oper->getBandWidth(i, d);
                if (std::abs(f.l[d]) > bw.getMaxWidth(oper_depth)) {
                    inBand = false;
                    break;
                }
                const OperatorNode<double> &oNode = oTree.getNode(oper_depth, f.l[d]);
                for (int idx = 0; idx < 4; idx++) {
                    outside[d][idx] = oTree.isOutsideBand(f.l[d], oper_depth, idx);
                    bNorm[d][idx] = oNode.getComponentNorm(idx);
                }
                oCoefs[d] = oNode.getCoefs();
            }
            if (not inBand) continue;
            for (int ft = 0; ft < this->nComp; ft++) {
                if (f.fNorm[ft] < MachineZero) continue;
                for (int gt = 0; gt < this->nComp; gt++) {
                    if (skipScaling and ft == 0 and gt == 0) continue;
                    double oNorm = 1.0;
                    bool out = false;
                    for (int d = 0; d < D; d++) {
                        int idx = GET_OP_IDX(ft, gt, d);
                        if (outside[d][idx]) out = true;
                        oNorm *= bNorm[d][idx];
                    }
                    if (out) continue;
                    double fThrs = (*this->bandSizes[i])(oper_depth, gt * this->nComp + ft) * f.fNorm[ft];
                    if (oNorm * fThrs <= gThrs) continue;
                    this->operStat.incrementFNodeCounters(*f.fNode, ft, gt);
                    BandItem e;
                    for (int d = 0; d < D; d++) {
                        e.key[2 * d] = f.l[d];
                        e.key[2 * d + 1] = (ft >> d) & 1;
                        e.oBlock[d] = oCoefs[d] + GET_OP_IDX(ft, gt, d) * kp1_2;
                    }
                    e.fCoefs = f.fNode->getCoefs() + ft * kp1_d;
                    P[gt].push_back(e);
                }
            }
        }
        for (int gt = 0; gt < this->nComp; gt++) {
            auto &Pg = P[gt];
            if (Pg.empty()) continue;
            std::sort(Pg.begin(), Pg.end(), [](const BandItem &x, const BandItem &y) { return x.key < y.key; });
            bandContract(0, 0, static_cast<int>(Pg.size()), Pg, gCoefs + gt * kp1_d, true, stackBuf, oStack);
        }
    }
}

/** @brief Contract directions d..D-1 for the items [a, b), which share (l_q, ft_q) for q < d.
 *
 * @details The result has layout (d', ..., D-1', 0, ..., d-1), direction d' fastest.
 * Sub-ranges with equal (l_d, ft_d) are contracted (recursively, or copied from f in the
 * last direction) into consecutive slots of a stack buffer, up to MaxChunkSize at a time,
 * and summed by one product out (+)= O_stack^T * stack^T.
 */
template <int D, typename T>
void ConvolutionCalculator<D, T>::bandContract(int d, int a, int b, const std::vector<BandItem> &P, T *out, bool accumulate, std::vector<std::vector<T>> &stackBuf, std::vector<double> &oStack) {
    using MatrixT = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>;
    const int kp1 = this->fTree->getKp1();
    const int kp1_d = this->fTree->getKp1_d();
    const int R = kp1_d / kp1;

    T *stack = stackBuf[d].data();
    // Stacked operator matrix (rows x (k+1)), column major with leading dimension ld; one region per level
    const int ld = MaxChunkSize * kp1;
    double *om = oStack.data() + static_cast<size_t>(d) * ld * kp1;
    bool first = true;
    int s = a;
    while (s < b) {
        int nSub = 0;
        while (s < b and nSub < MaxChunkSize) {
            int e = s;
            while (e < b and P[e].key[2 * d] == P[s].key[2 * d] and P[e].key[2 * d + 1] == P[s].key[2 * d + 1]) e++;
            T *slot = stack + static_cast<size_t>(kp1_d) * nSub;
            if (d == D - 1) {
                std::copy(P[s].fCoefs, P[s].fCoefs + kp1_d, slot); // one pair: all keys are equal
            } else {
                bandContract(d + 1, s, e, P, slot, false, stackBuf, oStack);
            }
            const double *blk = P[s].oBlock[d];
            for (int c = 0; c < kp1; c++)
                for (int r = 0; r < kp1; r++) om[nSub * kp1 + r + c * ld] = blk[r + c * kp1];
            nSub++;
            s = e;
        }
        const int rows = nSub * kp1;
        Eigen::Map<const MatrixT> in(stack, R, rows);
        Eigen::Map<const Eigen::MatrixXd, 0, Eigen::OuterStride<>> op(om, rows, kp1, Eigen::OuterStride<>(ld));
        Eigen::Map<MatrixT> res(out, kp1, R);
        if (accumulate or not first) {
            res.noalias() += op.transpose() * in.transpose();
        } else {
            res.noalias() = op.transpose() * in.transpose();
        }
        first = false;
    }
}

template <int D, typename T> void ConvolutionCalculator<D, T>::touchParentNodes(MWTree<D, T> &tree) const {
    if (not manipulateOperator) {
        const auto oper_scale = this->oper->getOperatorRoot();
        auto car_prod = math_utils::cartesian_product(std::vector<int>{-1, 0}, D);
        for (auto i = -1; i > oper_scale - 1; i--) {
            for (auto &a : car_prod) {
                std::array<int, D> l{};
                std::copy_n(a.begin(), D, l.begin());
                NodeIndex<D> idx(i, l);
                tree.getNode(idx);
                this->fTree->getNode(idx);
            }
        }
    }
}

template <int D, typename T> MWNodeVector<D, T> *ConvolutionCalculator<D, T>::getInitialWorkVector(MWTree<D, T> &tree) const {
    auto *nodeVec = new MWNodeVector<D, T>;
    if (tree.isPeriodic()) touchParentNodes(tree);
    tree_utils::make_node_table(tree, *nodeVec);
    return nodeVec;
}

template class ConvolutionCalculator<1, double>;
template class ConvolutionCalculator<2, double>;
template class ConvolutionCalculator<3, double>;

template class ConvolutionCalculator<1, ComplexDouble>;
template class ConvolutionCalculator<2, ComplexDouble>;
template class ConvolutionCalculator<3, ComplexDouble>;

} // namespace mrcpp
