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

#include "MRCPP/mrcpp_declarations.h"
#include "utils/math_utils.h"

namespace mrcpp {
/// @brief Functions that work on the nodes and coefficients of trees
namespace tree_utils {

/**
 * @brief Check if a node must be split because of its wavelet norm
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in] node Node with computed norms
 * @param prec Precision (zero or negative: never split)
 * @param split_fac Split factor f (0: the threshold does not depend on the scale)
 * @param abs_prec True: absolute precision, false: relative to the norm of the tree
 *
 * @details A node at scale n is split if the norm of its wavelet coefficients fulfills
 * \f[
 *   \| w \| > \epsilon \, N \, 2^{-f(n+1)/2}
 * \f]
 * where \f$ \epsilon \f$ is the precision and N the norm of the tree, or 1 for absolute precision and for a tree with
 * undefined or zero norm. The threshold is at least 2 N times `MachinePrec`. Used e.g. by the @ref WaveletAdaptor and
 * by @ref FunctionTree::crop.
 *
 * @return True if the node must be split
 */
template <int D, typename T> bool split_check(const MWNode<D, T> &node, double prec, double split_fac, bool abs_prec);

/**
 * @brief Collect all nodes of a tree in one vector, without generated nodes
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in] tree Tree
 * @param[in,out] table Vector to which pointers to the nodes are appended
 *
 * @details The nodes have the order `Hilbert` of the @ref TreeIterator, and parents come before their children. For
 * periodic systems the nodes above the root nodes come first.
 *
 * @warning The nodes belong to the tree: the pointers are valid only until nodes are deleted.
 */
template <int D, typename T> void make_node_table(MWTree<D, T> &tree, MWNodeVector<D, T> &table);

/**
 * @brief Collect all nodes of a tree in one vector per scale, without generated nodes
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in] tree Tree
 * @param[in,out] table Vectors to which pointers to the nodes are appended, normally empty. The first one belongs to
 * the coarsest scale of the tree, which is above the root nodes for some periodic systems
 *
 * @details The nodes of each scale have the same order as in the other version.
 *
 * @warning The nodes belong to the tree: the pointers are valid only until nodes are deleted.
 */
template <int D, typename T> void make_node_table(MWTree<D, T> &tree, std::vector<MWNodeVector<D, T>> &table);

/**
 * @brief Compute the scaling coefficients of all children from the coefficients of their parent
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in] tree Tree, gives the order and the filters
 * @param[in] coeff_in Scaling and wavelet coefficients of the parent, \f$ 2^D (k+1)^D \f$ elements
 * @param[in,out] coeff_out Scaling coefficients of the first child
 * @param readOnlyScaling If true, the wavelet coefficients are not read and taken as zero
 * @param stride Distance between the scaling coefficients of two children in @p coeff_out, in number of elements
 * @param overwrite True: the output is overwritten, false: the result is added to it
 *
 * @details This is the reconstruction step of the multiwavelet transform, applied to one direction after the other.
 * Only the coefficients are used, the status and the norms of the nodes are not changed.
 */
template <int D, typename T> void mw_transform(const MWTree<D, T> &tree, T *coeff_in, T *coeff_out, bool readOnlyScaling, int stride, bool overwrite = true);
// template <int D, typename T> void mw_transform_back(MWTree<D, T> &tree, T *coeff_in, T *coeff_out, int stride);

/**
 * @brief Compute the scaling and wavelet coefficients of a parent from the scaling coefficients of its children
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in] tree Tree, gives the order and the filters
 * @param[in] coeff_in Scaling coefficients of the first child
 * @param[out] coeff_out Scaling and wavelet coefficients of the parent, \f$ 8 (k+1)^3 \f$ elements. Must not overlap
 * with @p coeff_in
 * @param stride Distance between the scaling coefficients of two children in @p coeff_in, in number of elements
 *
 * @details This is the compression step of the multiwavelet transform, the inverse of @ref mw_transform. Only the
 * coefficients are used, the status and the norms of the nodes are not changed.
 */
template <typename T> void mw_transform_back(MWTree<3, T> &tree, T *coeff_in, T *coeff_out, int stride);

} // namespace tree_utils
} // namespace mrcpp
