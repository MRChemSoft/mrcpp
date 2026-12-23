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

#include "trees/MultiResolutionAnalysis.h"
#include "trees/OperatorTree.h"
#include "utils/Printer.h"

namespace mrcpp {

/**
 * @class MWOperator
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief Base class for operators in the multiwavelet representation
 *
 * @details An operator is a sum of separable terms:
 * \f[
 *   T = \sum_{i} \bigotimes_{d=1}^D T_{i,d}
 * \f]
 * Each factor acts in one direction only and is represented by an @ref OperatorTree. This is a two-dimensional tree, since
 * the matrix elements depend on the translations of both the input and the output function. All trees of an operator are
 * either real or complex.
 *
 * The operator owns the trees, and has a table that tells which tree acts in direction d of term i. In most operators
 * a term uses the same tree in all directions. The trees are constructed by the derived classes:
 * - @ref ConvolutionOperator for integral operators, normally with a Gaussian expansion as kernel and one term for each Gaussian
 * - @ref TimeEvolutionOperator for the free-particle time evolution, a convolution operator with a single complex tree
 * - @ref DerivativeOperator for derivative operators, with a single tree which is applied in one direction at a time
 *
 * The operator trees have their own two-dimensional MRA, see @ref getOperatorMRA. It is defined by the root scale, which is
 * the coarsest scale of the operator, and the reach, which is the largest distance between the input and output box at this
 * scale. Periodic systems can use a root scale that is coarser than that of the world.
 *
 * Operators are applied to functions with the free functions `mrcpp::apply`, `mrcpp::gradient` and `mrcpp::divergence`.
 *
 * @warning These functions compute the band widths of the operator at the beginning and delete them at the end. The band
 * widths are stored in the operator, so the same operator must not be used in two such calls at the same time.
 */
template <int D> class MWOperator {
public:
    /**
     * @brief Construct an operator without terms
     * @param[in] mra MRA of the functions the operator is applied to, a copy is stored
     * @param root Root scale of the operator
     * @param reach Largest distance at the root scale in number of boxes (-10: determined by the world box)
     */
    MWOperator(const MultiResolutionAnalysis<D> &mra, int root, int reach)
            : oper_root(root)
            , oper_reach(reach)
            , MRA(mra) {}
    MWOperator(const MWOperator &oper) = delete;
    MWOperator &operator=(const MWOperator &oper) = delete;
    virtual ~MWOperator() = default;

    size_t size() const { return isreal() ? this->oper_exp.size() : this->oper_exp_cplx.size(); } ///< @return Number of terms

    /**
     * @brief Get the largest band width of all terms and directions, at a given depth
     * @param depth Depth below the root scale of the operator (negative: maximum over all depths)
     *
     * @return The largest distance between input and output box that has to be considered, or -1 if there is none
     *
     * @warning The band widths must have been computed with @ref calcBandWidths.
     */
    int getMaxBandWidth(int depth = -1) const;
    const std::vector<int> &getMaxBandWidths() const { return this->band_max; } ///< @return The largest band width for each depth

    /**
     * @brief Compute the band widths of all operator trees, and their maximum for each depth
     * @param prec Precision of the band widths (negative: precision used for the construction of each tree)
     *
     * @details See @ref OperatorTree::calcBandWidth for the criterion. The function `mrcpp::apply` calls it with the precision of
     * the application for convolution operators, and with a fixed value for derivative operators.
     */
    void calcBandWidths(double prec);
    void clearBandWidths(); ///< @brief Delete the band widths of all operator trees, the maxima for each depth are kept

    int getOperatorRoot() const { return this->oper_root; }   ///< @return Root scale of the operator
    int getOperatorReach() const { return this->oper_reach; } ///< @return Largest distance at the root scale, as given to the constructor

    /**
     * @brief Check if the operator stores real coefficients
     * @return True if the operator trees are real, also for an operator without trees
     *
     * @note Reports the storage type, not whether the imaginary part vanishes.
     */
    int isreal() const { return this->raw_exp_cplx.empty(); }

    /**
     * @brief Check if the operator stores complex coefficients
     * @return True if the operator trees are complex
     *
     * @note Reports the storage type, not whether any imaginary part is set.
     */
    int iscomplex() const { return not isreal(); }

    /**
     * @brief Get the tree for one term and direction of a real operator
     * @param i Index of the term
     * @param d Direction (0, 1 or 2)
     * @return Reference to the tree, owned by the operator
     *
     * @note Aborts for a complex operator, use @ref getComponentCplx.
     */
    OperatorTree<double> &getComponent(int i, int d);

    /**
     * @brief Get the tree for one term and direction of a real operator
     * @param i Index of the term
     * @param d Direction (0, 1 or 2)
     * @return Reference to the tree, owned by the operator
     *
     * @note Aborts for a complex operator, use @ref getComponentCplx.
     */
    const OperatorTree<double> &getComponent(int i, int d) const;

    /**
     * @brief Get the tree for one term and direction of a complex operator
     * @param i Index of the term
     * @param d Direction (0, 1 or 2)
     * @return Reference to the tree, owned by the operator
     *
     * @note Aborts for a real operator, use @ref getComponent.
     */
    OperatorTree<ComplexDouble> &getComponentCplx(int i, int d);

    /**
     * @brief Get the tree for one term and direction of a complex operator
     * @param i Index of the term
     * @param d Direction (0, 1 or 2)
     * @return Reference to the tree, owned by the operator
     *
     * @note Aborts for a real operator, use @ref getComponent.
     */
    const OperatorTree<ComplexDouble> &getComponentCplx(int i, int d) const;

    /**
     * @brief Get the band widths of the tree for one term and direction, for real and complex operators
     * @param i Index of the term
     * @param d Direction (0, 1 or 2)
     * @return Reference to the band widths, valid until they are cleared or computed again
     *
     * @warning The band widths must have been computed with @ref calcBandWidths, and not deleted since then.
     */
    const BandWidth &getBandWidth(int i, int d) const;

    /**
     * @brief Get the trees for all directions of one term
     * @param i Index of the term
     * @return Array with pointers to the trees, owned by the operator
     *
     * @note Aborts for a complex operator.
     */
    std::array<OperatorTree<double> *, D> &operator[](int i) {
        if (iscomplex()) MSG_ABORT("operator[] is not available for a complex expansion");
        if (i < 0 or static_cast<size_t>(i) >= this->oper_exp.size()) MSG_ABORT("Index out of bounds");
        return this->oper_exp[i];
    }

    /**
     * @brief Get the trees for all directions of one term
     * @param i Index of the term
     * @return Array with pointers to the trees, owned by the operator
     *
     * @note Aborts for a complex operator.
     */
    const std::array<OperatorTree<double> *, D> &operator[](int i) const {
        if (iscomplex()) MSG_ABORT("operator[] is not available for a complex expansion");
        if (i < 0 or static_cast<size_t>(i) >= this->oper_exp.size()) MSG_ABORT("Index out of bounds");
        return this->oper_exp[i];
    }

protected:
    int oper_root;                  ///< Root scale of the operator
    int oper_reach;                 ///< Largest distance at the root scale in number of boxes (-10: determined by the world box)
    MultiResolutionAnalysis<D> MRA; ///< MRA of the functions the operator is applied to

    std::vector<std::array<OperatorTree<double> *, D>> oper_exp;             ///< Tree for each term and direction (real), not owned
    std::vector<std::unique_ptr<OperatorTree<double>>> raw_exp;              ///< All trees of a real operator, owned
    std::vector<std::array<OperatorTree<ComplexDouble> *, D>> oper_exp_cplx; ///< Tree for each term and direction (complex), not owned
    std::vector<std::unique_ptr<OperatorTree<ComplexDouble>>> raw_exp_cplx;  ///< All trees of a complex operator, owned
    std::vector<int> band_max;                                               ///< Largest band width for each depth

    /**
     * @brief Construct the two-dimensional MRA for the operator trees
     *
     * @details The scaling basis is the one of the functions. The world is a square at the root scale of the operator, with
     * reach + 1 boxes in each direction and the lower corner at the origin. If the reach is determined by the world box,
     * the number of boxes is the largest number of root boxes in any direction. The operator trees thus contain all
     * distances up to the reach.
     *
     * @return The MRA of the operator trees
     *
     * @note Only implemented for uniform scaling factors, the one of the first direction is used.
     */
    MultiResolutionAnalysis<2> getOperatorMRA() const;

    /**
     * @brief Set up the table of trees, term i uses tree number i in all directions
     * @param M Number of terms, aborts if there are fewer trees
     */
    void initOperExp(int M);

    /**
     * @brief Set the tree for one term and direction of a real operator
     * @param i Index of the term
     * @param d Direction (0, 1 or 2)
     * @param[in] oper Tree, must be one of those in @ref raw_exp
     */
    void assign(int i, int d, OperatorTree<double> *oper) { this->oper_exp[i][d] = oper; }

    /**
     * @brief Set the tree for one term and direction of a complex operator
     * @param i Index of the term
     * @param d Direction (0, 1 or 2)
     * @param[in] oper Tree, must be one of those in @ref raw_exp_cplx
     */
    void assign(int i, int d, OperatorTree<ComplexDouble> *oper) { this->oper_exp_cplx[i][d] = oper; }
};

} // namespace mrcpp
