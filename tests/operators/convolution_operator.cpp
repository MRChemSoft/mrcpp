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

#include "catch2/catch_all.hpp"

// before treebuilders/add.h, which uses FunctionTreeVector without including it
#include "trees/FunctionTreeVector.h"

#include <cmath>

#include "core/InterpolatingBasis.h"
#include "functions/GaussExp.h"
#include "functions/GaussFunc.h"
#include "operators/ConvolutionOperator.h"
#include "treebuilders/add.h"
#include "treebuilders/apply.h"
#include "treebuilders/grid.h"
#include "treebuilders/project.h"
#include "trees/FunctionTree.h"

using namespace mrcpp;

namespace convolution_operator {

/* Apply the radial Gaussian expansion K(r) = sum_m alpha_m exp(-beta_m |r|^2),
 * with some alpha_m < 0, to a normalized Gaussian f centred at r0 and compare with
 * the analytic convolution
 *   K * f = sum_m alpha_m (a / (a + beta_m))^{D/2} exp(-gamma_m |r - r0|^2),
 *   gamma_m = a beta_m / (a + beta_m).
 * In even dimension a sign put on every one of the D factors cancels, which is
 * what this test guards against. */
template <int D> void applySignedGaussExp(const std::vector<double> &alpha, const std::vector<double> &beta) {
    const double prec = 1.0e-5;
    const int order = 5;
    const double a = 2.0;

    std::array<int, D> corner;
    std::array<int, D> nbox;
    Coord<D> r0;
    for (int d = 0; d < D; d++) {
        corner[d] = -1;
        nbox[d] = 2;
        r0[d] = 0.2 - 0.15 * d;
    }
    BoundingBox<D> world(-3, corner, nbox); // [-8, 8]^D
    MultiResolutionAnalysis<D> mra(world, InterpolatingBasis(order));

    GaussExp<1> kernel;
    for (size_t m = 0; m < alpha.size(); m++) kernel.append(GaussFunc<1>(beta[m], alpha[m]));
    ConvolutionOperator<D> O(mra, kernel, prec);

    GaussFunc<D> f_func(a, std::pow(a / pi, D / 2.0), r0);
    FunctionTree<D> f_tree(mra);
    build_grid(f_tree, f_func);
    project(prec, f_tree, f_func);

    GaussExp<D> g_func;
    double g_int = 0.0;
    for (size_t m = 0; m < alpha.size(); m++) {
        double gamma = a * beta[m] / (a + beta[m]);
        g_func.append(GaussFunc<D>(gamma, alpha[m] * std::pow(a / (a + beta[m]), D / 2.0), r0));
        g_int += alpha[m] * std::pow(pi / beta[m], D / 2.0);
    }
    FunctionTree<D> g_ref(mra);
    build_grid(g_ref, g_func);
    project(prec / 10.0, g_ref, g_func);

    FunctionTree<D> g_tree(mra);
    apply(prec, g_tree, O, f_tree);

    REQUIRE(g_tree.integrate() == Catch::Approx(g_int).epsilon(10.0 * prec));

    FunctionTree<D> diff(mra);
    add(prec / 10.0, diff, 1.0, g_tree, -1.0, g_ref);
    double rel_err = std::sqrt(diff.getSquareNorm() / g_ref.getSquareNorm());
    REQUIRE(rel_err < 10.0 * prec);
}

TEST_CASE("Convolution with negative Gaussian coefficients", "[convolution_operator_sign], [convolution_operator], [mw_operator]") {
    const std::vector<double> one_alpha{-1.0}, one_beta{2.0};
    const std::vector<double> mix_alpha{1.0, -0.5}, mix_beta{1.0, 4.0};
    SECTION("1D, one negative term") { applySignedGaussExp<1>(one_alpha, one_beta); }
    SECTION("2D, one negative term") { applySignedGaussExp<2>(one_alpha, one_beta); }
    SECTION("3D, one negative term") { applySignedGaussExp<3>(one_alpha, one_beta); }
    SECTION("1D, mixed signs") { applySignedGaussExp<1>(mix_alpha, mix_beta); }
    SECTION("2D, mixed signs") { applySignedGaussExp<2>(mix_alpha, mix_beta); }
    SECTION("3D, mixed signs") { applySignedGaussExp<3>(mix_alpha, mix_beta); }
}

} // namespace convolution_operator
