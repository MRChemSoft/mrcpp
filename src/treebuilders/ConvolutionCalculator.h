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
#include "trees/FunctionTreeVector.h"

#include "MRCPP/mrcpp_declarations.h"

namespace mrcpp {

/**
 * @class ConvolutionCalculator
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Calculator for the application of a convolution operator
 *
 * @details Computes the nodes of the output function g = O f in the non-standard form of the operator. The operator is
 * applied separately at each scale: a node of g gets contributions from the nodes of f at the same scale, within the
 * band width of the operator. The T component, which connects scaling functions with scaling functions, is only used at
 * the coarsest scale. This is the root scale of the operator, or that of the output tree if the input nodes are
 * restricted (@ref startManipulateOperator). The contributions of all scales must therefore be added up afterwards with
 * @ref MWTree::mwTransform (`TopDown`, without overwriting).
 *
 * A contribution is skipped if its estimated norm is below a threshold. The estimate is the product of the norms of the
 * operator components in all directions, the norm of the input component and the band size factor
 * (@ref calcBandSizeFactor). The threshold is
 * \f[
 *   \epsilon \, \| g \| / \sqrt{M}
 * \f]
 * where \f$ \epsilon \f$ is the precision, multiplied by the factor from @ref setPrecFunction if there is one, M the
 * number of terms of the operator and \f$ \| g \| \f$ the approximate norm of the output tree while it is built
 * (@ref TreeBuilder). As long as this norm is undefined, this threshold is not used.
 *
 * The calculator is used by the function `apply` and its variants. Statistics are printed at print level 10, the time
 * used by each thread at level 20.
 *
 * @warning The band widths of the operator must have been computed (@ref MWOperator::calcBandWidths) before the
 * calculator is constructed, and must not be changed until the calculation is finished.
 */
template <int D, typename T> class ConvolutionCalculator final : public TreeCalculator<D, T> {
public:
    /**
     * @brief Construct the calculator for a given operator and input function
     * @param p Precision of the screening, relative to the norm of the output function
     * @param[in] o Convolution operator, must exist as long as the calculator
     * @param[in,out] f Input function, must exist as long as the calculator. Missing nodes are generated
     * @param depth Number of depths for which the band sizes are computed. Must be larger than the depth of all output
     * nodes below the root scale of the operator (aborts if larger than `MaxDepth`)
     */
    ConvolutionCalculator(double p, ConvolutionOperator<D> &o, FunctionTree<D, T> &f, int depth = MaxDepth);
    ~ConvolutionCalculator() override; ///< @brief Print the statistics

    /**
     * @brief Get the nodes that are computed in the first iteration
     * @param[in,out] tree Output tree
     *
     * @details These are all nodes of the tree, not only the end nodes, since each scale has its own contribution. For
     * periodic systems the nodes at the negative scales down to the root scale of the operator are included, unless the
     * input nodes are restricted. They are created in both trees if necessary, and stay there until the caller deletes
     * them with @ref FunctionTree::deleteGeneratedParents.
     *
     * @return New vector with pointers to the nodes. The caller must delete the vector, not the nodes
     */
    MWNodeVector<D, T> *getInitialWorkVector(MWTree<D, T> &tree) const override;

    /**
     * @brief Set a function that scales the precision of the screening for each output node
     * @param[in] prec_func Function that returns the factor for a given node index. It is copied, data that it refers
     * to must exist as long as the calculator
     *
     * @warning The function is called by several threads at the same time. It must not change common data without
     * protection.
     */
    void setPrecFunction(const std::function<double(const NodeIndex<D> &idx)> &prec_func) { this->precFunc = prec_func; }

    /**
     * @brief Restrict the input nodes to those inside or outside of the unit cell
     * @param excUnit True: only nodes inside of the unit cell, false: only nodes outside
     *
     * @details Used to compute the near field and the far field of periodic systems separately. Aborts during the
     * calculation if the root scale of the operator is positive, or if it is negative and the nodes outside are
     * requested.
     */
    void startManipulateOperator(bool excUnit) {
        this->manipulateOperator = true;
        this->onUnitcell = excUnit;
    }

private:
    int maxDepth;                   ///< Number of depths for which the band sizes are computed
    double prec;                    ///< Precision of the screening
    bool manipulateOperator{false}; ///< True if the input nodes are restricted
    bool onUnitcell{false};         ///< True: only input nodes inside of the unit cell, false: only outside
    ConvolutionOperator<D> *oper; ///< Convolution operator
    FunctionTree<D, T> *fTree;    ///< Input function
    std::vector<Timer *> band_t;  ///< Time for finding the input nodes, for each thread
    std::vector<Timer *> calc_t;  ///< Time for applying the operator, for each thread
    std::vector<Timer *> norm_t;  ///< Time for computing the norms, for each thread

    OperatorStatistics operStat;              ///< Number of nodes and components used
    std::vector<Eigen::MatrixXi *> bandSizes; ///< Table of band size factors for each term, see @ref calcBandSizeFactor
    /// Factor for the precision as a function of the index of the output node, 1 by default
    std::function<double(const NodeIndex<D> &idx)> precFunc = [](const NodeIndex<D> &idx) { (void)idx; return 1.0; };

    static const int nComp = (1 << D);             ///< Number of components of a node, \f$ 2^D \f$
    static const int nComp2 = (1 << D) * (1 << D); ///< Number of pairs of components, \f$ 4^D \f$

    /**
     * @brief Collect the input nodes within the band width around an output node
     * @param[in] gNode Output node
     * @param[out] idx_band Index of each input node, the indices are appended
     *
     * @details The largest band width of all terms and directions at this scale is used. The nodes are limited by the
     * borders of the world, or by the reach of the operator for periodic systems. For periodic images the index differs
     * from the index stored in the node.
     *
     * @return New vector with pointers to the input nodes. The caller must delete the vector, not the nodes
     */
    MWNodeVector<D, T> *makeOperBand(const MWNode<D, T> &gNode, std::vector<NodeIndex<D>> &idx_band);

    /**
     * @brief Collect the input nodes in a range of indices, recursively over the directions
     * @param[in,out] band Vector to which the nodes are appended
     * @param[in,out] idx_band Vector to which the indices are appended
     * @param[in,out] idx Lower corner of the range, unchanged at the end
     * @param[in] nbox Number of nodes in each direction
     * @param dim Present direction, the recursion starts with D-1
     *
     * @details If the input nodes are restricted, only those inside or outside of the unit cell are collected, see
     * @ref startManipulateOperator.
     */
    void fillOperBand(MWNodeVector<D, T> *band, std::vector<NodeIndex<D>> &idx_band, NodeIndex<D> &idx, const int *nbox, int dim);

    void initTimers();        ///< @brief Create `mrcpp_get_max_threads()` timers of each kind
    void clearTimers();       ///< @brief Delete all timers
    void printTimers() const; ///< @brief Print the timers at print level 20

    void initBandSizes(); ///< @brief Compute the band size factors of all terms and depths, from the band widths in direction 0

    /**
     * @brief Get the band size factor for the present pair of components
     * @param i Index of the term
     * @param depth Depth below the root scale of the operator
     * @param[in] os State with the present components
     * @return Band size factor, see @ref calcBandSizeFactor
     */
    int getBandSizeFactor(int i, int depth, const OperatorState<D, T> &os) const {
        int k = os.gt * this->nComp + os.ft;
        return (*this->bandSizes[i])(depth, k);
    }

    /**
     * @brief Compute the band size factors of one term at one depth
     * @param[out] bs Table to be filled, with the depth as row and the pair of components as column
     * @param depth Depth below the root scale of the operator
     * @param[in] bw Band widths of the term
     *
     * @details For band widths that are not negative, the factor for a pair of components is the number of nodes within
     * the band width times the number of pairs of components. The borders of the world are ignored, so it can be too
     * large. The last column is the maximum of the row.
     */
    void calcBandSizeFactor(Eigen::MatrixXi &bs, int depth, const BandWidth &bw);

    /**
     * @brief Compute one node of the output function
     * @param[in,out] node Output node
     */
    void calcNode(MWNode<D, T> &node) override;

    /// @brief Print and reset the timers after each iteration
    void postProcess() override {
        printTimers();
        clearTimers();
        initTimers();
    }

    /**
     * @brief Apply all terms of the operator, for a given pair of nodes and components
     * @param[in,out] os State with the present nodes and components
     */
    void applyOperComp(OperatorState<D, T> &os);

    /**
     * @brief Apply one term of the operator, for a given pair of nodes and components
     * @param i Index of the term
     * @param[in,out] os State with the present nodes and components
     *
     * @details Skipped if the nodes are outside of the band width in any direction, or if the estimated norm of the
     * contribution is not above the threshold.
     */
    void applyOperator(int i, OperatorState<D, T> &os);

    /**
     * @brief Multiply the input coefficients with the operator matrices of all directions, and add the result to the
     * output node
     * @param[in,out] os State with the coefficients and matrices
     */
    void tensorApplyOperComp(OperatorState<D, T> &os);

    /**
     * @brief Create the nodes at the negative scales down to the root scale of the operator, in the input and output
     * tree
     * @param[in,out] tree Output tree
     *
     * @details Used for periodic systems. Nothing is done if the input nodes are restricted, see
     * @ref startManipulateOperator.
     */
    void touchParentNodes(MWTree<D, T> &tree) const;
};

} // namespace mrcpp
