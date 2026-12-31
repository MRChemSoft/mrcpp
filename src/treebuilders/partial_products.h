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

/** @file partial_products.h
 *
 * @brief Products between trees of different dimension: the partial inner
 * product of a 3D function with a 2D function (result 1D) and the outer
 * (tensor) product of a 1D and a 2D function (result 3D).
 *
 * @details The 3D direction @p dir is the one the 1D trees live in (for a
 * magnetic field: the field axis). The 2D trees live in the other two
 * directions a < b: 2D direction 0 is 3D direction a, 2D direction 1 is b.
 * All trees must have the same order, root scale and, in the corresponding
 * directions, the same root boxes and scaling factors.
 *
 * Both products are exact in the multiwavelet basis (no projection):
 * - partial_dot: on each end node of phi (represented at the scale of its
 *   children) the 2D function is replaced by its scaling projection at that
 *   scale, which does not change the integral; the 1D result is assembled
 *   on the union of the z cells and transformed to the compressed form.
 * - outer: the coefficients of a 3D node are the tensor products of the
 *   (scaling and wavelet) coefficients of the 2D and 1D nodes of the same
 *   scale; the grid is refined adaptively (wavelet norm against prec), so
 *   the full product of two deep grids is never built.
 *
 * T is double or ComplexDouble. These functions are part of the public API
 * (MRCPP/MWFunctions).
 *
 * Example: project a 3D function on a set of 2D functions and rebuild it,
 * @code
 * FunctionTree<1, T> c(mra1);
 * partial_dot<T>(c, chi, phi, 0);          // c(x) = int conj(chi(y, z)) phi(x, y, z) dy dz
 * FunctionTree<3, T> back(mra3);
 * outer<T>(prec, back, c, chi, 0);         // back(x, y, z) = c(x) chi(y, z)
 * @endcode
 * Here mra1 and mra2 are the 1D and 2D restrictions of mra3 (same order, root
 * scale, root boxes and scaling factors in the corresponding directions).
 *
 * Introduced for the multiwavelet treatment of strong magnetic fields; see
 * E. Dinvay, "On multiresolution of Hartree-Fock theory in strong magnetic fields",
 * arXiv:2612.41066 (https://arxiv.org/abs/2612.41066).
 */

#pragma once

#include <vector>

#include "trees/FunctionTree.h"

namespace mrcpp {

/** @brief c(z) = int conj(chi(x, y)) phi(x, y, z) dx dy, for several chi at once.
 *
 * @param[out] out One empty 1D tree per chi (only root nodes); built here.
 * @param[in] chi 2D functions (generated nodes are created and deleted again).
 * @param[in] phi 3D function, read once for all chi.
 * @param[in] dir Direction of the 1D result (0, 1 or 2).
 */
template <typename T> void partial_dot(std::vector<FunctionTree<1, T> *> &out, std::vector<FunctionTree<2, T> *> &chi, FunctionTree<3, T> &phi, int dir = 2);

/** @brief c(z) = int conj(chi(x, y)) phi(x, y, z) dx dy for one chi.
 *
 * @param[out] out Empty 1D tree (only root nodes); built here.
 * @param[in] chi 2D function in the two directions other than dir (ascending).
 * @param[in] phi 3D function.
 * @param[in] dir Direction of the 1D result (0, 1 or 2).
 */
template <typename T> void partial_dot(FunctionTree<1, T> &out, FunctionTree<2, T> &chi, FunctionTree<3, T> &phi, int dir = 2);

/** @brief out = sum_m coefs[m] c_m(z) chi_m(x, y), adaptively to prec.
 *
 * @param[in] prec Build precision (wavelet norm of a node against prec |out|, or prec if absPrec).
 * @param[out] out Empty 3D tree (only root nodes).
 * @param[in] coefs, c, chi The terms (same length).
 * @param[in] dir Direction of the 1D factors.
 * @param[in] maxIter Maximum number of refinement levels (-1: no limit).
 * @param[in] absPrec Absolute instead of relative precision.
 */
template <typename T>
void outer_sum(double prec,
               FunctionTree<3, T> &out,
               const std::vector<T> &coefs,
               std::vector<FunctionTree<1, T> *> &c,
               std::vector<FunctionTree<2, T> *> &chi,
               int dir = 2,
               int maxIter = -1,
               bool absPrec = false);

/** @brief out = c(z) chi(x, y), adaptively to prec.
 *
 * @param[in] prec Build precision (wavelet norm of a node against prec |out|, or prec if absPrec).
 * @param[out] out Empty 3D tree (only root nodes).
 * @param[in] c 1D function in direction dir.
 * @param[in] chi 2D function in the other two directions (ascending).
 * @param[in] dir Direction of the 1D factor.
 * @param[in] maxIter Maximum number of refinement levels (-1: no limit).
 * @param[in] absPrec Absolute instead of relative precision.
 */
template <typename T> void outer(double prec, FunctionTree<3, T> &out, FunctionTree<1, T> &c, FunctionTree<2, T> &chi, int dir = 2, int maxIter = -1, bool absPrec = false);

/** @brief out <- out + coef c(z) chi(x, y), in place (out is rebuilt on an adapted grid).
 *
 * @details The old out is copied once and read node by node; the product term
 * itself is never built as a separate tree.
 *
 * @param[in] prec Build precision of the new out.
 * @param[in,out] out 3D function, replaced by out + coef c chi.
 * @param[in] coef Coefficient of the added term.
 * @param[in] c 1D function in direction dir.
 * @param[in] chi 2D function in the other two directions (ascending).
 * @param[in] dir Direction of the 1D factor.
 * @param[in] maxIter Maximum number of refinement levels (-1: no limit).
 * @param[in] absPrec Absolute instead of relative precision.
 */
template <typename T>
void add_outer(double prec, FunctionTree<3, T> &out, T coef, FunctionTree<1, T> &c, FunctionTree<2, T> &chi, int dir = 2, int maxIter = -1, bool absPrec = false);

} // namespace mrcpp
