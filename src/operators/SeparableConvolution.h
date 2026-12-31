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

#include <array>
#include <functional>
#include <vector>

#include "ConvolutionOperator.h"
#include "functions/GaussExp.h"
#include "trees/FunctionTree.h"

namespace mrcpp {

/** @brief One separable term of a D-dimensional kernel:
 * coef * F_0(x_0) * F_1(x_1) * ... * F_{D-1}(x_{D-1})
 *
 * @details Each factor F_d is, in order of precedence:
 * - the exact identity (identity[d] = true),
 * - a general 1D kernel function (funcs[d] set), projected directly,
 * - a GaussExp<1> (factors[d]), a sum of 1D Gaussians.
 * Each non-identity factor is projected as a single 1D kernel tree (one tree per
 * direction and term).
 */
template <int D> struct SeparableTerm {
    double coef{1.0};                      ///< Coefficient of the term (any sign)
    std::array<GaussExp<1>, D> factors;    ///< Gaussian-sum factor of each direction
    /// Exact identity in direction d (factors[d] is then ignored); not all directions
    std::array<bool, D> identity{};
    /** General 1D kernel in direction d: if set, it replaces factors[d]. It is projected
     * (adaptively, to the kernel precision) on the kernel MRA; see kernel_from_tree for a
     * kernel given as a FunctionTree<1>. */
    std::array<std::function<double(double)>, D> funcs{};
    /** Width hint (> 0) for funcs[d]: the projection grid is first refined around 0 as for a
     * Gaussian of this width, so that a kernel narrower than the root cells is not missed.
     * 0: no hint (the kernel must be resolved by the adaptive projection from the root). */
    std::array<double, D> widths{};
};

/** @brief A FunctionTree<1> as a kernel function, for SeparableTerm::funcs.
 *
 * @param tree The kernel as a 1D function tree (on any 1D MRA); evaluated by
 * FunctionTree::evalf, zero outside its box.
 * @returns A function that refers to `tree`: the tree must outlive the construction
 * of the SeparableConvolution that uses it (it is not needed afterwards).
 */
std::function<double(double)> kernel_from_tree(const FunctionTree<1> &tree);

/// A separable kernel: K(r) = sum_t coef_t prod_d F_{t,d}(r_d)
template <int D> using SeparableKernel = std::vector<SeparableTerm<D>>;

/** @class SeparableConvolution
 *
 * @brief Convolution with a kernel given as a sum of separable terms, with a
 * different 1D factor in each direction.
 *
 * @details For each term the D factors are balanced: factor d is scaled by
 * s_d = G / nu_d with G = (|coef| prod_d nu_d)^{1/D}, where
 * nu_d = sum_k |c_k| sqrt(pi / beta_k) is the L1 norm of a positive Gaussian
 * sum (an upper bound otherwise). The product of the scalings is |coef|; the
 * sign of coef is put on direction 0. Each scaled factor is projected to the
 * kernel MRA as one function (k_prec = prec/10, as in ConvolutionOperator) and
 * expanded into an operator tree; the trees are not shared between terms.
 *
 * The band screening in ConvolutionCalculator uses the band widths of all
 * directions, so the factors may differ arbitrarily between directions.
 *
 * Common depth: in 1D the non-standard form needs the scaling-scaling (T) block
 * of an operator only at the coarsest scale, so an operator tree ends where the
 * wavelet blocks of its kernel vanish. A D-dimensional component with wavelets in
 * one direction needs the T blocks of the other directions at the same scale.
 * Each factor's tree is therefore rebuilt with its T blocks (above the band
 * threshold prec/(8 2^n)) down to the largest depth of the other factors of the
 * term. Without this, a wide factor combined with a narrow one, or the smooth
 * tail of a factor with a cusp (Slater), loses accuracy (e.g. 6e-3 instead of
 * 3e-6 at prec 1e-5). Isotropic one-Gaussian terms are not affected.
 *
 * Identity directions: SeparableTerm::identity[d] makes direction d the exact
 * identity (no tree: T and A are unit blocks at translation 0 on every scale, B
 * and C vanish), e.g. R_x(mu) (x) I (x) I. Balancing and the sign then use the
 * other directions. An identity direction has wavelet blocks at every depth, so
 * by the common-depth rule the other factors would need T blocks down to the
 * depth of the input function in that direction. That depth is set by
 * identity_depth (constructor), by default the depth of the deepest non-identity
 * factor of the term. Too small a value loses the finer structure of the input in
 * the identity directions; the T band, and so the operator size, roughly doubles
 * with each extra level.
 *
 * General kernels: SeparableTerm::funcs[d] gives the factor of direction d as a
 * function (or a FunctionTree<1>, see kernel_from_tree), projected directly on the
 * kernel MRA, with an optional width hint. Use it for kernels that are not
 * conveniently Gaussian sums, e.g. the cusped e^{-mu|x|}/mu.
 *
 * apply() checks the input against identity_depth and throws std::runtime_error
 * if it has wavelet content in an identity direction that the operator does not
 * resolve (see MWOperator::checkIdentityInput).
 *
 * See SeparableKernels.h for kernel builders (the 1D Slater kernel as a
 * Gaussian sum or as a function, and with identity directions in 3D).
 *
 * Example, a Gaussian along x times the identity along y and z:
 * @code
 * SeparableKernel<3> kern(1);
 * kern[0].factors[0].append(GaussFunc<1>(2.0, 1.0)); // e^{-2 x^2}
 * kern[0].identity = {false, true, true};
 * SeparableConvolution<3> S(mra, kern, prec);
 * FunctionTree<3> g(mra);
 * apply(prec, g, S, f); // g(x, y, z) = int e^{-2 (x - x')^2} f(x', y, z) dx'
 * @endcode
 *
 * Introduced for the multiwavelet treatment of strong magnetic fields; see
 * E. Dinvay, "On multiresolution of Hartree-Fock theory in strong magnetic fields",
 * arXiv:2612.41066 (https://arxiv.org/abs/2612.41066).
 */
template <int D> class SeparableConvolution final : public ConvolutionOperator<D> {
public:
    /** @param identity_depth Only for terms with identity directions: depth (number
     * of scales below the operator root) down to which the other factors get their
     * T blocks. Must cover the depth of the input function in the identity
     * directions, or the contributions of its finer structure there are lost.
     * Default (< 0): the depth of the deepest non-identity factor of the term. */
    /** @brief Builds the operator trees of all terms.
     * @param mra Function MRA
     * @param kernel The separable terms
     * @param prec Build precision; the kernel factors are projected to prec/10
     * @param identity_depth See above */
    SeparableConvolution(const MultiResolutionAnalysis<D> &mra, const SeparableKernel<D> &kernel, double prec, int identity_depth = -1);
    /** @brief As above, with the operator root scale and reach given explicitly
     * (as for the other ConvolutionOperator classes).
     * @param root Operator root scale
     * @param reach Operator reach in root boxes, as in ConvolutionOperator */
    SeparableConvolution(const MultiResolutionAnalysis<D> &mra,
                         const SeparableKernel<D> &kernel,
                         double prec,
                         int root,
                         int reach,
                         int identity_depth = -1);

    /// identity_depth as given to the constructor (-1: default rule)
    int getIdentityDepth() const { return this->identityDepth; }
    /// identity_depth used by term i after the default rule (-1: no identity direction)
    using MWOperator<D>::getIdentityDepth;
    SeparableConvolution(const SeparableConvolution &oper) = delete;
    SeparableConvolution &operator=(const SeparableConvolution &oper) = delete;
    ~SeparableConvolution() override = default;

protected:
    int identityDepth{-1};

    void initializeSeparable(const SeparableKernel<D> &kernel, double k_prec, double o_prec);
};

} // namespace mrcpp
