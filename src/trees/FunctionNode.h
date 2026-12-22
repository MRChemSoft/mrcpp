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

#include <Eigen/Core>

#include "FunctionTree.h"
#include "MWNode.h"

namespace mrcpp {

/**
 * @class FunctionNode
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Node of a @ref FunctionTree that stores coefficients and implements
 * function-specific operations
 *
 * @details A FunctionNode is a concrete @ref MWNode specialized for function
 * representations.  It holds scaling and wavelet coefficients, provides
 * allocation and refinement helpers, and exposes utilities for evaluation,
 * coefficient access and basic per-node operations such as integration and
 * local dot products.
 *
 * @note FunctionNodes are managed by @ref FunctionTree and @ref NodeAllocator.
 * Most users should not construct FunctionNode directly.
 */
template <int D, typename T> class FunctionNode final : public MWNode<D, T> {
public:
    FunctionTree<D, T> &getFuncTree() { return static_cast<FunctionTree<D, T> &>(*this->tree); }        ///< @return A reference to the tree this node belongs to, cast to a non-const @ref FunctionTree
    FunctionNode<D, T> &getFuncParent() { return static_cast<FunctionNode<D, T> &>(*this->parent); }    ///< @return A reference to the parent of this node, cast to a non-const @ref FunctionNode

    /**
     * @param i The index of the child
     * @return A reference to the child at the given index, cast to a non-const @ref FunctionNode
     */
    FunctionNode<D, T> &getFuncChild(int i) { return static_cast<FunctionNode<D, T> &>(*this->children[i]); }

    const FunctionTree<D, T> &getFuncTree() const { return static_cast<const FunctionTree<D, T> &>(*this->tree); }      ///< @return A reference to the tree this node belongs to, cast to a const @ref FunctionTree
    const FunctionNode<D, T> &getFuncParent() const { return static_cast<const FunctionNode<D, T> &>(*this->parent); }  ///< @return A reference to the parent of this node, cast to a const @ref FunctionNode

    /**
     * @param i The index of the child
     * @return A reference to the child at the given index, cast to a const @ref FunctionNode
     */
    const FunctionNode<D, T> &getFuncChild(int i) const { return static_cast<const FunctionNode<D, T> &>(*this->children[i]); }

    /**
     * @brief Create child nodes for this node and abort if it is already a
     * branch node (see @ref FlagBranchNode)
     * @param coefs If `true`, allocate coefficient chunk for child nodes
     *
     * @details This routine allocates child nodes via the tree's @ref NodeAllocator.
     * The tree's node counter is incremented by @ref MWTree<D, T>::incrementNodeCount.
     * Finally, this node is marked as both a branch node (see @ref FlagBranchNode)
     * and a non-end node (see @ref FlagEndNode).
     */
    void createChildren(bool coefs) override;

    /**
     * @brief Generates child nodes with the @ref FlagGenNode bit flag set, and
     * abort if this node is already a branch node (see @ref FlagBranchNode)
     *
     * @details This routine creates generated child nodes for
     * temporary use. As a result, the tree's node counter remains unchanged,
     * and this node is marked only as a branch node (see @ref FlagBranchNode).
     */
    void genChildren() override;

    /**
     * @brief Generate a parent for this node and abort if it already has one
     *
     * @details This routine allocates the parent node via the tree's @ref
     * NodeAllocator and links this node into the parent children array. The
     * tree's node counter is incremented by @ref MWTree<D, T>::incrementNodeCount.
     */
    void genParent() override;

    /**
     * @brief Recursive deallocation of children and all their descendants.
     *
     * @details This routine uses base class function @ref MWNode<D, T>::deleteChildren
     * for the deallocation. Finally, this node is marked as an end node (see
     * @ref FlagEndNode).
     */
    void deleteChildren() override;

    /**
     * @brief Function integration
     * @return The integral of type @p T
     *
     * @details Wrapper for function integration, that requires different
     * methods depending on scaling type `FuncType`. Integrates the function
     * represented on the node on the full support of the node. This routine
     * will return zero if the node does not have coeffcients, and abort if the
     * node has invalid type of scaling basis (Legendre or Interpol; see
     * MRCPP/constants.h).
     *
     * @note With scaling factors \f$ s_d \f$ of the world box the result lacks
     * the factor \f$ \sqrt{\prod_d s_d} \f$, which @ref FunctionTree::integrate
     * includes.
     */
    T integrate() const;

    /**
     * @brief Compute the node's coefficients from a vector of function values,
     * and update metadata of the node
     * @param[in] vec Function values in the quadrature points of the children, in
     * the order of @ref MWNode<D, T>::getExpandedChildPts
     *
     * @details This routine calls @ref MWNode<D, T>::setCoefBlock to set
     * values from the vector, and transforms them to coefficients by calling
     * @ref MWNode<D, T>::cvTransform, and @ref MWNode<D, T>::mwTransform. The
     * node is marked as having coefficients, and its square norm and component
     * norms are also computed by @ref MWNode<D, T>::calcNorms.
     */
    void setValues(const Eigen::Matrix<T, Eigen::Dynamic, 1> &vec);

    /**
     * @brief Compute the function values in the quadrature points of the children
     * @param[out] vec Function values, resized to \f$ 2^D(k+1)^D \f$, in the order
     * of @ref MWNode<D, T>::getExpandedChildPts
     *
     * @warning The coefficients of a regular node are transformed in place and
     * back again: no other thread may use the node at the same time.
     */
    void getValues(Eigen::Matrix<T, Eigen::Dynamic, 1> &vec);

    /**
     * @brief Get coefficients corresponding to the squared absolute value of function
     * @param[out] absCoefs Coefficients of type @p T, an array with room for all
     * coefficients of the node, see @ref MWNode<D, T>::getNCoefs
     *
     * @details The function values in the quadrature points of the children are
     * replaced by their squared absolute values, computed using std::norm(), and
     * transformed back to coefficients. The coefficients of the node are unchanged.
     *
     * @note The node must have all \f$ 2^D(k+1)^D \f$ coefficients, that is, it
     * must not be a generated node.
     *
     * @warning The coefficient pointer of the node is replaced during the
     * calculation: no other thread may use the node at the same time.
     */
    void getAbsCoefs(T *absCoefs);

    friend class FunctionTree<D, T>;
    friend class NodeAllocator<D, T>;

protected:
    /**
     * @brief FunctionNode constructor
     *
     * @note This routine uses @ref MWNode default constructor.
     */
    FunctionNode()
            : MWNode<D, T>() {}

    /**
     * @brief FunctionNode constructor
     * @param[in] tree The MWTree the root node belongs to
     * @param[in] rIdx The integer specifying the corresponding root node
     *
     * @details Constructor for root nodes. It actually calls @ref MWNode
     * contructor MWNode<D, T>(tree, rIdx).
     */
    FunctionNode(MWTree<D, T> *tree, int rIdx)
            : MWNode<D, T>(tree, rIdx) {}

    /**
     * @brief FunctionNode constructor
     * @param[in] tree The MWTree the root node belongs to
     * @param[in] idx The NodeIndex defining scale and translation of the node
     *
     * @details Constructor for an empty node, which calls @ref MWNode
     * contructor MWNode<D, T>(tree, idx).
     */
    FunctionNode(MWTree<D, T> *tree, const NodeIndex<D> &idx)
            : MWNode<D, T>(tree, idx) {}

    /**
     * @brief FunctionNode constructor
     * @param[in] parent Parent node
     * @param[in] cIdx Child index of the current node
     *
     * @details Constructor for leaf nodes. It invokes @ref MWNode constructor
     * MWNode<D, T>(parent, cIdx).
     */
    FunctionNode(MWNode<D, T> *parent, int cIdx)
            : MWNode<D, T>(parent, cIdx) {}

    FunctionNode(const FunctionNode<D, T> &node) = delete;
    FunctionNode<D, T> &operator=(const FunctionNode<D, T> &node) = delete;

    /// @brief Default destructor of FunctionNode
    ~FunctionNode() = default;

    /**
     * @brief Evaluate function at a point
     * @param r The point in space, divided by the scaling factors of the world box
     * @return The evaluated result of type @p T
     *
     * @details Evaluate all polynomials defined on the child node found by
     * @ref MWNode<D, T>::getChildIndex, see @ref evalScaling. The children are
     * generated if they do not exist. Print an error if the node does not
     * have coefficients. For periodic systems, the coordinate r will be mapped
     * to the [-1, 1] periodic cell if it is outside the unit cell, see
     * @ref periodic::coord_manipulation.
     */
    T evalf(Coord<D> r);

    /**
     * @brief Function evaluation, using the scaling part of the node only
     * @param[in] r Coordinate where the evaluation is performed at, divided by the scaling factors of the world box
     * @return The evaluated result of type @p T
     *
     * @note With scaling factors \f$ s_d \f$ of the world box the result lacks the
     * factor \f$ 1/\sqrt{\prod_d s_d} \f$, which @ref FunctionTree::evalf includes.
     */
    T evalScaling(const Coord<D> &r) const;

    /// @brief Deallocate the node from the tree
    void dealloc() override;

    /**
     * @brief Update the coefficients of the node by an MW transform of the
     * scaling coefficients of the children
     * @note There is a specialization for @p D = 3 and real coefficients,
     * see @ref FunctionNode<3>::reCompress.
     */
    void reCompress() override;

    /**
     * @brief Function integration, Legendre basis
     * @return The integral of type @p T
     *
     * @details Integrate the function represented on the node on the full
     * support of the node. The Legendre basis is particularly easy to
     * integrate, as the work is already done when calculating its
     * coefficients. The coefficients of the node is defined as the projection
     * integral \f$ s_i = \int f(x)\phi_i(x)\mathrm{d}x \f$ and since the first
     * Legendre function is the constant \f$ 2^{Dn/2} \f$ on a node at scale
     * \f$ n \f$, the integral of \f$ f(x) \f$ is simply
     * \f$ 2^{-Dn/2} \f$ times the first coefficient. See @ref integrate for
     * scaling factors.
     */
    T integrateLegendre() const;

    /**
     * @brief Function integration, Interpolating basis
     * @return The integral of type @p T
     *
     * @details Integrate the function represented on the node on the full
     * support of the node. A bit more involved than in the Legendre basis, as
     * it requires some coupling of quadrature weights. See @ref integrate for
     * scaling factors.
     */
    T integrateInterpolating() const;

    /**
     * @brief Function integration, from function values
     * @return The integral of type @p T
     *
     * @details Integrate by Gauss quadrature over the quadrature points of the
     * children. The node must hold function values (see @ref getValues) in place
     * of its coefficients, e.g. attached by @ref MWNode<D, T>::attachCoefs. This
     * works for both types of scaling basis. The scaling factors of the world box
     * are not included.
     */
    T integrateValues() const;
};

/**
 * @brief Inner product of the functions represented by the scaling basis of
 * the nodes
 * @param[in] bra FunctionNode on bra
 * @param[in] ket FunctionNode on ket
 * @return The computed inner product
 *
 * @details Integrates the product of the functions represented by the scaling
 * basis on the node on the full support of the nodes. The scaling basis is
 * fully orthonormal, and the inner product is simply the dot product of the
 * coefficient vectors. Assumes the nodes have identical support.
 * @note Conjugate of bra will be taken in case of complex values.
 */
template <int D> double dot_scaling(const FunctionNode<D, double> &bra, const FunctionNode<D, double> &ket);

/**
 * @brief Inner product of the functions represented by the scaling basis of
 * the nodes
 * @param[in] bra FunctionNode on bra
 * @param[in] ket FunctionNode on ket
 * @return The computed inner product
 *
 * @details Integrates the product of the functions represented by the scaling
 * basis on the node on the full support of the nodes. The scaling basis is
 * fully orthonormal, and the inner product is simply the dot product of the
 * coefficient vectors. Assumes the nodes have identical support.
 * @note Conjugate of bra will be taken in case of complex values. A tree flagged as
 * conjugated (see @ref MWTree::setConjugate) enters conjugated once more.
 */
template <int D> ComplexDouble dot_scaling(const FunctionNode<D, ComplexDouble> &bra, const FunctionNode<D, ComplexDouble> &ket);

/**
 * @brief Inner product of the functions represented by the scaling basis of
 * the nodes
 * @param[in] bra FunctionNode on bra
 * @param[in] ket FunctionNode on ket
 * @return The computed inner product
 *
 * @details Integrates the product of the functions represented by the scaling
 * basis on the node on the full support of the nodes. The scaling basis is
 * fully orthonormal, and the inner product is simply the dot product of the
 * coefficient vectors. Assumes the nodes have identical support.
 * @note Conjugate of bra will be taken in case of complex values. A tree flagged as
 * conjugated (see @ref MWTree::setConjugate) enters conjugated once more.
 */
template <int D> ComplexDouble dot_scaling(const FunctionNode<D, ComplexDouble> &bra, const FunctionNode<D, double> &ket);

/**
 * @brief Inner product of the functions represented by the scaling basis of
 * the nodes
 * @param[in] bra FunctionNode on bra
 * @param[in] ket FunctionNode on ket
 * @return The computed inner product
 *
 * @details Integrates the product of the functions represented by the scaling
 * basis on the node on the full support of the nodes. The scaling basis is
 * fully orthonormal, and the inner product is simply the dot product of the
 * coefficient vectors. Assumes the nodes have identical support.
 * @note The bra is real. The ket is only conjugated if its tree is flagged as conjugated
 * (see @ref MWTree::setConjugate).
 */
template <int D> ComplexDouble dot_scaling(const FunctionNode<D, double> &bra, const FunctionNode<D, ComplexDouble> &ket);


/**
 * @brief Inner product of the functions represented by the wavelet basis of
 * the nodes
 * @param[in] bra FunctionNode on bra
 * @param[in] ket FunctionNode on ket
 * @return The computed inner product
 *
 * @details Integrates the product of the functions represented by the wavelet
 * basis on the node on the full support of the nodes. The wavelet basis is
 * fully orthonormal, and the inner product is simply the dot product of the
 * coefficient vectors. Assumes the nodes have identical support.
 * The result is zero if one of the nodes is a generated node.
 * @note Conjugate of bra will be taken in case of complex values.
 */
template <int D> double dot_wavelet(const FunctionNode<D, double> &bra, const FunctionNode<D, double> &ket);

/**
 * @brief Inner product of the functions represented by the wavelet basis of
 * the nodes
 * @param[in] bra FunctionNode on bra
 * @param[in] ket FunctionNode on ket
 * @return The computed inner product
 *
 * @details Integrates the product of the functions represented by the wavelet
 * basis on the node on the full support of the nodes. The wavelet basis is
 * fully orthonormal, and the inner product is simply the dot product of the
 * coefficient vectors. Assumes the nodes have identical support.
 * The result is zero if one of the nodes is a generated node.
 * @note Conjugate of bra will be taken in case of complex values. A tree flagged as
 * conjugated (see @ref MWTree::setConjugate) enters conjugated once more.
 */
template <int D> ComplexDouble dot_wavelet(const FunctionNode<D, ComplexDouble> &bra, const FunctionNode<D, ComplexDouble> &ket);

/**
 * @brief Inner product of the functions represented by the wavelet basis of
 * the nodes
 * @param[in] bra FunctionNode on bra
 * @param[in] ket FunctionNode on ket
 * @return The computed inner product
 *
 * @details Integrates the product of the functions represented by the wavelet
 * basis on the node on the full support of the nodes. The wavelet basis is
 * fully orthonormal, and the inner product is simply the dot product of the
 * coefficient vectors. Assumes the nodes have identical support.
 * The result is zero if one of the nodes is a generated node.
 * @note Conjugate of bra will be taken in case of complex values. A tree flagged as
 * conjugated (see @ref MWTree::setConjugate) enters conjugated once more.
 */
template <int D> ComplexDouble dot_wavelet(const FunctionNode<D, ComplexDouble> &bra, const FunctionNode<D, double> &ket);

/**
 * @brief Inner product of the functions represented by the wavelet basis of
 * the nodes
 * @param[in] bra FunctionNode on bra
 * @param[in] ket FunctionNode on ket
 * @return The computed inner product
 *
 * @details Integrates the product of the functions represented by the wavelet
 * basis on the node on the full support of the nodes. The wavelet basis is
 * fully orthonormal, and the inner product is simply the dot product of the
 * coefficient vectors. Assumes the nodes have identical support.
 * The result is zero if one of the nodes is a generated node.
 * @note The bra is real. The ket is only conjugated if its tree is flagged as conjugated
 * (see @ref MWTree::setConjugate).
 */
template <int D> ComplexDouble dot_wavelet(const FunctionNode<D, double> &bra, const FunctionNode<D, ComplexDouble> &ket);

} // namespace mrcpp
