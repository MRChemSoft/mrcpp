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

#include "OperatorNode.h"
#include "NodeAllocator.h"

#include "utils/Printer.h"
#include "utils/math_utils.h"

#include <type_traits>

using namespace Eigen;

namespace mrcpp {

template <typename T> void OperatorNode<T>::dealloc() {
    int sIdx = this->serialIx;
    this->serialIx = -1;
    this->parentSerialIx = -1;
    this->childSerialIx = -1;
    this->tree->decrementNodeCount(this->getScale());
    this->tree->getNodeAllocator().dealloc(sIdx);
}

template <typename T> double OperatorNode<T>::calcComponentNorm(int i) const {
    int depth = this->getDepth();
    double prec = getOperTree().getNormPrecision();
    double thrs = std::max(MachinePrec, prec / (8.0 * (1 << depth)));

    Eigen::Matrix<T, Eigen::Dynamic, 1> coef_vec;
    this->getCoefs(coef_vec);

    int kp1 = this->getKp1();
    int kp1_d = this->getKp1_d();
    const Eigen::Matrix<T, Eigen::Dynamic, 1> comp_vec = coef_vec.segment(i * kp1_d, kp1_d);

    // The bounds below use absolute row/column sums and the Frobenius norm,
    // so they can be evaluated on the entrywise modulus.
    MatrixXd comp_mat;
    if constexpr (std::is_same<T, ComplexDouble>::value) {
        comp_mat = Eigen::Map<const MatrixXcd>(comp_vec.data(), kp1, kp1).cwiseAbs();
    } else {
        comp_mat = Eigen::Map<const MatrixXd>(comp_vec.data(), kp1, kp1);
    }

    double norm = 0.0;
    double vecNorm = comp_vec.norm();
    if (vecNorm > thrs) {
        double infNorm = math_utils::matrix_norm_inf(comp_mat);
        double oneNorm = math_utils::matrix_norm_1(comp_mat);
        if (std::sqrt(infNorm * oneNorm) > thrs) {
            double twoNorm = math_utils::matrix_norm_2(comp_mat);
            if (twoNorm > thrs) norm = twoNorm;
        }
    }
    return norm;
}

template <typename T> Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> OperatorNode<T>::getComponent(int i) const {
    Eigen::Matrix<T, Eigen::Dynamic, 1> coef_vec;
    this->getCoefs(coef_vec);

    int kp1 = this->getKp1();
    int kp1_d = this->getKp1_d();
    const Eigen::Matrix<T, Eigen::Dynamic, 1> comp_vec = coef_vec.segment(i * kp1_d, kp1_d);
    return Eigen::Map<const Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic>>(comp_vec.data(), kp1, kp1);
}

template <typename T> void OperatorNode<T>::createChildren(bool coefs) {
    if (this->isBranchNode()) MSG_ABORT("Node already has children");
    auto &allocator = this->getOperTree().getNodeAllocator();

    int nChildren = this->getTDim();
    int sIdx = allocator.alloc(nChildren);

    auto n_coefs = allocator.getNCoefs();
    auto *coefs_p = allocator.getCoef_p(sIdx);
    auto *child_p = allocator.getNode_p(sIdx);

    this->childSerialIx = sIdx;
    for (int cIdx = 0; cIdx < nChildren; cIdx++) {
        // construct into allocator memory
        new (child_p) OperatorNode(this, cIdx);
        this->children[cIdx] = child_p;

        child_p->serialIx = sIdx;
        child_p->parentSerialIx = this->serialIx;
        child_p->childSerialIx = -1;

        child_p->n_coefs = n_coefs;
        child_p->coefs = coefs_p;
        if (coefs) child_p->setIsAllocated();

        child_p->setIsLeafNode();
        child_p->setIsEndNode();
        child_p->clearHasCoefs();

        this->getMWTree().incrementNodeCount(child_p->getScale());
        sIdx++;
        child_p++;
        if (coefs) coefs_p += n_coefs;
    }
    this->setIsBranchNode();
    this->clearIsEndNode();
}

template <typename T> void OperatorNode<T>::genChildren() {
    this->createChildren(true);
    this->giveChildrenCoefs();
}

template <typename T> void OperatorNode<T>::deleteChildren() {
    MWNode<2, T>::deleteChildren();
    this->setIsEndNode();
}

template class OperatorNode<double>;
template class OperatorNode<ComplexDouble>;

} // namespace mrcpp
