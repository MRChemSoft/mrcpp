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

#include "MWNode.h"
#include "OperatorTree.h"

namespace mrcpp {

/**
 * @class OperatorNode
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Node of an @ref OperatorTree.
 *
 * @details
 * An operator node is formally a 2D node which stores the coefficients of an operator
 * for a given scale and translation. The translation in this case corresponds to the difference 
 * in translation index betweeen input and output nodes of the function to which the operator is applied.
 * The scaling and wavelet structure of the nodes encodes which component of the operator the coefficients
 * refer to (T scaling to scaling, C wavelet to scaling, B scaling to wavelet, A wavelet to wavelet) according to the non-standard form.
 *
 * The class offers typed accessors to the owning @ref mrcpp::OperatorTree and
 * to parent/children nodes, and overrides a few hooks related to allocation,
 * child generation, and norm computation that are specific to operator nodes.
 *
 * @note The spatial dimension is fixed to @c D=2 for operator trees.
 */
template <typename T = double> class OperatorNode final : public MWNode<2, T> {
public:
    OperatorTree<T> &getOperTree() { return static_cast<OperatorTree<T> &>(*this->tree); }                                ///< @return Owning operator tree    
    OperatorNode<T> &getOperParent() { return static_cast<OperatorNode<T> &>(*this->parent); }                            ///< @return Parent node
    OperatorNode<T> &getOperChild(int i) { return static_cast<OperatorNode<T> &>(*this->children[i]); }                   ///< @return Child @p i as @ref OperatorNode (non-const).
    const OperatorTree<T> &getOperTree() const { return static_cast<const OperatorTree<T> &>(*this->tree); }              ///< @return Owning operator tree
    const OperatorNode<T> &getOperParent() const { return static_cast<const OperatorNode<T> &>(*this->parent); }          ///< @return Parent node as @ref OperatorNode (const)
    const OperatorNode<T> &getOperChild(int i) const { return static_cast<const OperatorNode<T> &>(*this->children[i]); } ///< @return Child @p i as @ref OperatorNode (const).

    /**
     * @brief Create child nodes
     *
     * @param coefs If @c true, mark the coefficient storage of each child as allocated.
     *
     * @details Overrides @ref MWNode::createChildren. The children become end nodes of the
     * operator tree, and its node counter is incremented. Aborts if the node already has children.
     */
    void createChildren(bool coefs) override;

    /**
     * @brief Generate child nodes and populates their coefficients.
     *
     * @details Overrides @ref MWNode::genChildren. In contrast to function trees, the new
     * nodes are regular nodes of the tree, as with @ref createChildren.
     */
    void genChildren() override;

    /**
     * @brief Delete all child nodes (and their coefficient storage)
     *
     * @details Overrides @ref MWNode::deleteChildren. This node is marked as an end node.
     */
    void deleteChildren() override;

    /** @brief Gets a given component of the non-standard form.
     *
     * @param[in] i Index enumerating the non-standard form component (0: T, 1: C, 2: B, 3: A).
     * @returns The requested \f$ (k + 1) \times (k + 1) \f$-size matrix of the non-standard form.
     *
     * @details OperatorNode is uniquely associated with a scale \f$ n \f$ and translation
     * \f$ l = -2^n + 1, \ldots, 2^n - 1 \f$ (for a single root box at scale 0).
     * The non-standard form \f$ T_n, C_n, B_n, A_n \f$ defines matrices
     * \f$ \sigma_l^n, \gamma_l^n, \beta_l^n, \alpha_l^n \f$ for a given pair \f$ (n, l) \f$.
     * One of these matrices is returned by the method according to the choice of the index parameter
     * \f$ i = 0, 1, 2, 3 \f$, respectively.
     * For example, \f$ \alpha_l^n = \text{getComponent}(3) \f$.
     * The rows of the matrix belong to the function to which the operator is applied, the columns to
     * the result: \f$ i = 1 \f$ takes wavelet to scaling coefficients, \f$ i = 2 \f$ scaling to wavelet.
     */
    Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> getComponent(int i) const;

    friend class OperatorTree<T>;
    friend class NodeAllocator<2, T>;

protected:
    /** 
     * @brief Default constructor (used by allocators).
     */
    OperatorNode()
            : MWNode<2, T>(){};
    /** 
     * @brief Root node constructor (used by allocators).
     */
    OperatorNode(MWTree<2, T> *tree, int rIdx)
            : MWNode<2, T>(tree, rIdx){};
    /** 
     * @brief Child node constructor (used by allocators).
     */
    OperatorNode(MWNode<2, T> *parent, int cIdx)
            : MWNode<2, T>(parent, cIdx){};
    /** 
     * @brief Operator nodes cannot be copied.
     */
    OperatorNode(const OperatorNode<T> &node) = delete;
    /** 
     * @brief Operator nodes cannot be assigned.
     */
    OperatorNode<T> &operator=(const OperatorNode<T> &node) = delete;
    /** 
     * @brief Default destructor.
     */
    ~OperatorNode() = default;
    /**
     * @brief Deallocate the node from the tree
     * @details Overrides @ref MWNode::dealloc. The node counter of the tree is decremented, and
     * @ref NodeAllocator::dealloc destroys the node.
     */
    void dealloc() override;

    /**
     * @brief Calculate the norm of a given component of the OperatorNode
     *
     * @param[in] i component index in [0, 3] (2D operator node has 4 components)
     *
     * @details OperatorNorms are defined as matrix 2-norms that are expensive to calculate.
     * Thus we calculate some cheaper upper bounds for this norm for thresholding.
     * First a simple vector norm, then the square root of the product of the 1- and infinity-norm.
     * If one of them is not above the threshold \f$ \max(\epsilon_{mach}, \epsilon / (8 \cdot 2^{d})) \f$, the
     * norm is set to zero. Here \f$ \epsilon_{mach} \f$ is `MachinePrec`, \f$ d \f$ the depth of the node and
     * \f$ \epsilon \f$ the precision from @ref OperatorTree::getNormPrecision.
     *
     * @return The Frobenius norm of the component (an upper bound of the matrix 2-norm), or zero
     */
    double calcComponentNorm(int i) const override;
};

} // namespace mrcpp
