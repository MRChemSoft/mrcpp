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
#include "operators/OperatorStatistics.h"

namespace mrcpp {

/**
 * @class DerivativeCalculator
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Calculator for the application of a derivative operator
 *
 * @details Computes the derivative of a function in one direction. Unlike in the @ref ConvolutionCalculator, all four
 * components of the operator are applied at the scale of the end nodes, so there are no contributions from other
 * scales. In the other directions the coefficients are not changed. There is no screening with a precision. The result
 * is divided by the scaling factor of the world in this direction, to the power of the order of the operator.
 *
 * The functions `apply`, `divergence` and `gradient` use it on a fixed grid: that of the input function, extended by
 * the band width. Statistics are printed at print level 10, the time used by each thread at level 20.
 *
 * @warning The band widths of the operator must have been computed with @ref MWOperator::calcBandWidths, and must not
 * be changed until the calculation is finished.
 */
template <int D, typename T> class DerivativeCalculator final : public TreeCalculator<D, T> {
public:
    /**
     * @brief Construct the calculator for a given operator, direction and input function
     * @param dir Direction of the derivative (0, 1 or 2, smaller than D)
     * @param[in] o Derivative operator, must exist as long as the calculator
     * @param[in,out] f Input function, must exist as long as the calculator. Missing nodes are generated
     */
    DerivativeCalculator(int dir, DerivativeOperator<D> &o, FunctionTree<D, T> &f);
    ~DerivativeCalculator() override; ///< @brief Print the statistics

    /**
     * @brief Get the nodes that are computed
     * @param[in] tree Output tree
     * @return New vector with pointers to the end nodes of the tree. The caller must delete the vector, not the nodes
     */
    MWNodeVector<D, T> *getInitialWorkVector(MWTree<D, T> &tree) const override;

    /**
     * @brief Compute the derivative of a single node, from a given input node instead of the input function
     * @param[in] fNode Input node, with computed norms
     * @param[out] gNode Output node, not the same as @p fNode. The coefficients are overwritten and the norms computed
     *
     * @details Both nodes must refer to a tree, copies of tree nodes are allowed.
     *
     * @warning Only for operators that do not couple neighbouring nodes, e.g. @ref ABGVOperator with a = b = 0. Band
     * widths are not needed.
     */
    void calcNode(MWNode<D, T> &fNode, MWNode<D, T> &gNode);

private:
    int applyDir;                ///< Direction of the derivative
    FunctionTree<D, T> *fTree;   ///< Input function
    DerivativeOperator<D> *oper; ///< Derivative operator

    std::vector<Timer> band_t;   ///< Time for finding the input nodes, for each thread
    std::vector<Timer> calc_t;   ///< Time for applying the operator, for each thread
    std::vector<Timer> norm_t;   ///< Time for computing the norms, for each thread
    OperatorStatistics operStat; ///< Number of nodes and components used

    /**
     * @brief Collect the input nodes within the band width around an output node, in the direction of the derivative
     * @param[in] gNode Output node
     * @param[out] idx_band Index of each input node, the indices are appended. For periodic images it differs from the
     * index stored in the node
     * @return Vector with the input nodes, without those outside of the world
     */
    MWNodeVector<D, T> makeOperBand(const MWNode<D, T> &gNode, std::vector<NodeIndex<D>> &idx_band);

    void initTimers();        ///< @brief Create `mrcpp_get_max_threads()` timers of each kind
    void clearTimers();       ///< @brief Delete all timers
    void printTimers() const; ///< @brief Print the timers at print level 20

    /**
     * @brief Compute one node of the derivative
     * @param[in,out] node Output node
     */
    void calcNode(MWNode<D, T> &node) override;

    /// @brief Print and reset the timers
    void postProcess() override {
        printTimers();
        clearTimers();
        initTimers();
    }

    /**
     * @brief Apply the operator, for a given pair of nodes and components
     * @param[in,out] os State with the present nodes and components
     *
     * @details Nothing is done if the nodes are outside of the band width, or if they or their components differ in one
     * of the other directions.
     */
    void applyOperator(OperatorState<D, T> &os);

    /**
     * @brief Apply the operator between two nodes at the same position, for a given pair of components
     * @param[in,out] os State with the present nodes and components
     *
     * @details The band width is taken to be zero.
     */
    void applyOperator_bw0(OperatorState<D, T> &os);

    /**
     * @brief Multiply the input coefficients with the operator matrix, and add the result to the output node
     * @param[in,out] os State with the coefficients and the matrix
     */
    void tensorApplyOperComp(OperatorState<D, T> &os);
};

} // namespace mrcpp
