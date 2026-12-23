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

#include <vector>

#include <Eigen/Core>

#include "trees/MWNode.h"
#include "utils/math_utils.h"

namespace mrcpp {

/**
 * @brief Index of the operator component that connects component FT of the input node to component GT of the output node,
 * in direction ID: 0 for T, 1 for C, 2 for B and 3 for A
 */
#define GET_OP_IDX(FT, GT, ID) (2 * ((GT >> ID) & 1) + ((FT >> ID) & 1))

/**
 * @class OperatorState
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Variables and pointers to work memory for the calculation of a single output node
 *
 * @details The @ref ConvolutionCalculator and @ref DerivativeCalculator create one object for each output node g. They then loop
 * over the input nodes f, over the \f$ 2^D \f$ components of both nodes, and over the terms of the operator, and store the
 * current choice here. This information cannot be kept in the calculators, because they are shared by all threads.
 *
 * The operator is applied in one direction at a time. An array of D+1 pointers gives the coefficients before and after each
 * step: element 0 is the component of the input node, element D the component of the output node, and those in between
 * point to the work memory. Step d reads element d and writes element d+1. The last step adds to the output node.
 *
 * In direction d one of the four blocks of the non-standard form of the operator is used. Which one is given by bit d of the
 * two component indices, see @ref getOperIndex. If there is no block for a direction (null pointer), the coefficients are
 * not changed in this direction.
 *
 * @warning The work memory and the output node are changed, so each thread needs its own object and its own work memory.
 */
template <int D, typename T> class OperatorState final {
public:
    /**
     * @brief Construct the state for one output node
     * @param[in,out] gn Output node
     * @param[in,out] scr1 Work memory for at least \f$ 2(k+1)^D \f$ coefficients, must exist as long as this object
     */
    OperatorState(MWNode<D, T> &gn, T *scr1)
            : gNode(&gn) {
        this->kp1 = this->gNode->getKp1();
        this->kp1_d = this->gNode->getKp1_d();
        this->kp1_2 = math_utils::ipow(this->kp1, 2);
        this->kp1_dm1 = math_utils::ipow(this->kp1, D - 1);
        this->gData = this->gNode->getCoefs();
        this->maxDeltaL = -1;

        T *scr2 = scr1 + this->kp1_d;

        for (int i = 1; i < D; i++) {
            if (IS_ODD(i)) {
                this->aux[i] = scr2;
            } else {
                this->aux[i] = scr1;
            }
        }
    }

    /**
     * @brief Construct the state for one output node, with the work memory given as a vector
     * @param[in,out] gn Output node
     * @param scr1 Work memory
     *
     * @note Currently not used.
     */
    OperatorState(MWNode<D, T> &gn, std::vector<T> scr1)
            : OperatorState(gn, scr1.data()) {}

    /**
     * @brief Set the input node
     * @param[in] fn Input node
     */
    void setFNode(MWNode<D, T> &fn) {
        this->fNode = &fn;
        this->fData = this->fNode->getCoefs();
    }

    /**
     * @brief Set the index of the input node, and compute its distance to the output node
     * @param[in] idx Index of the input node, outside of the world for periodic images
     *
     * @warning Only a pointer is stored, the index must exist as long as it is used.
     */
    void setFIndex(NodeIndex<D> &idx) {
        this->fIdx = &idx;
        calcMaxDeltaL();
    }

    /**
     * @brief Set the component of the output node
     * @param gt Index of the component, bit d is 0 for scaling and 1 for wavelet functions in direction d
     */
    void setGComponent(int gt) {
        this->aux[D] = this->gData + gt * this->kp1_d;
        this->gt = gt;
    }

    /**
     * @brief Set the component of the input node
     * @param ft Index of the component, bit d is 0 for scaling and 1 for wavelet functions in direction d
     *
     * @note Requires that the input node has been set.
     */
    void setFComponent(int ft) {
        this->aux[0] = this->fData + ft * this->kp1_d;
        this->ft = ft;
    }

    int getMaxDeltaL() const { return this->maxDeltaL; } ///< @return Largest distance between input and output node in any direction

    /**
     * @brief Get the block of the non-standard form that acts in a given direction
     * @param i Direction (0, 1 or 2)
     * @return 0 for T (scaling to scaling), 1 for C (wavelet to scaling), 2 for B (scaling to wavelet), 3 for A (wavelet to wavelet)
     */
    int getOperIndex(int i) const { return GET_OP_IDX(this->ft, this->gt, i); }

    T **getAuxData() { return this->aux; }         ///< @return Array of D+1 pointers to the coefficients before and after each direction
    double **getOperData() { return this->oData; } ///< @return Array of D pointers to the blocks of a real operator, or null

    /// @return Array of D pointers to the blocks of a complex operator, or null
    ComplexDouble **getOperDataCplx() { return this->oData_cplx; }

    friend class ConvolutionCalculator<D, T>;
    friend class DerivativeCalculator<D, T>;

private:
    int ft; ///< Component of the input node
    int gt; ///< Component of the output node

    int maxDeltaL;     ///< Largest distance between input and output node in any direction, -1 before the input index is set
    double fThreshold; ///< Norm of the input component times the band size factor, set by the @ref ConvolutionCalculator
    double gThreshold; ///< Contributions with a smaller estimated norm are skipped, set by the @ref ConvolutionCalculator
    // Shorthands
    int kp1;     ///< k+1
    int kp1_2;   ///< \f$ (k+1)^2 \f$
    int kp1_d;   ///< \f$ (k+1)^D \f$
    int kp1_dm1; ///< \f$ (k+1)^{D-1} \f$

    MWNode<D, T> *gNode; ///< Output node
    MWNode<D, T> *fNode; ///< Input node
    NodeIndex<D> *fIdx;  ///< Index of the input node

    T *aux[D + 1];                  ///< Coefficients before and after each direction
    T *gData;                       ///< All coefficients of the output node
    T *fData;                       ///< All coefficients of the input node
    double *oData[D]{};             ///< Block of a real operator for each direction, or null
    ComplexDouble *oData_cplx[D]{}; ///< Block of a complex operator for each direction, or null

    /// @brief Compute the largest distance between input and output node in any direction
    void calcMaxDeltaL() {
        const auto &gl = this->gNode->getNodeIndex();
        const auto &fl = *this->fIdx;
        int max_dl = 0;
        for (int d = 0; d < D; d++) {
            int dl = std::abs(fl[d] - gl[d]);
            if (dl > max_dl) { max_dl = dl; }
        }
        this->maxDeltaL = max_dl;
    }
};

} // namespace mrcpp
