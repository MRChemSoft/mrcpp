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

#include <algorithm>
#include <array>
#include <cmath>

#include "core/InterpolatingBasis.h"
#include "functions/GaussExp.h"
#include "functions/GaussFunc.h"
#include "operators/PoissonOperator.h"
#include "operators/SeparableConvolution.h"
#include "treebuilders/add.h"
#include "treebuilders/apply.h"
#include "treebuilders/grid.h"
#include "treebuilders/project.h"
#include "trees/FunctionTree.h"

using namespace mrcpp;

namespace convolution_screening {

const double prec = 1.0e-5;
const double a = 2.0; // input f(r) = prod_d sqrt(a/pi) exp(-a (r_d - r0_d)^2)
const Coord<3> r0{0.2, 0.05, -0.1};

MultiResolutionAnalysis<3> makeMRA() {
    BoundingBox<3> world(-3, {-1, -1, -1}, {2, 2, 2}); // [-8, 8]^3
    return MultiResolutionAnalysis<3>(world, InterpolatingBasis(5));
}

// One term prod_d e^{-beta_d r_d^2}
SeparableKernel<3> gaussKernel(const std::array<double, 3> &beta) {
    SeparableKernel<3> kern(1);
    kern[0].coef = 1.0;
    for (int d = 0; d < 3; d++) kern[0].factors[d].append(GaussFunc<1>(beta[d], 1.0));
    return kern;
}

// Per-direction band widths (MWOperator::getMaxBandWidth(depth, d)), which makeOperBand uses
// to build the f-node box with a separate half-width per direction
TEST_CASE("Convolution screening: per-direction band widths", "[convolution_screening], [mw_operator]") {
    auto mra = makeMRA();
    SECTION("isotropic operator: all directions equal the overall width") {
        PoissonOperator P(mra, prec);
        P.calcBandWidths(prec); // as apply() does
        REQUIRE(P.getMaxBandWidth(0, 0) >= 0);
        for (int depth = 0; P.getMaxBandWidth(depth, 0) >= 0; depth++) {
            int w = P.getMaxBandWidth(depth);
            for (int d = 0; d < 3; d++) REQUIRE(P.getMaxBandWidth(depth, d) == w);
        }
    }
    SECTION("wide factor in direction 0, narrow factors in directions 1 and 2") {
        SeparableConvolution<3> S(mra, gaussKernel({0.02, 50.0, 50.0}), prec);
        S.calcBandWidths(prec); // as apply() does
        REQUIRE(S.getMaxBandWidth(0, 0) >= 0);
        bool wider = false;
        for (int depth = 0; S.getMaxBandWidth(depth, 0) >= 0; depth++) {
            int w0 = S.getMaxBandWidth(depth, 0), w1 = S.getMaxBandWidth(depth, 1), w2 = S.getMaxBandWidth(depth, 2);
            INFO("depth " << depth << ": widths " << w0 << " " << w1 << " " << w2);
            REQUIRE(w1 == w2);
            REQUIRE(w0 >= w1);
            REQUIRE(S.getMaxBandWidth(depth) == std::max({w0, w1, w2}));
            if (w0 > w1) wider = true;
        }
        REQUIRE(wider);
    }
}

// Screening must use the band widths of all directions: with the narrow factor in direction 0 and
// the wide one in direction 2, a screening that reads direction 0 only drops contributing terms.
// e^{-b u^2} * G_a = sqrt(a/(a+b)) G_{ab/(a+b)} per direction (G_a normalized).
TEST_CASE("Convolution screening: widest factor outside direction 0", "[convolution_screening], [mw_operator]") {
    auto mra = makeMRA();
    const std::array<double, 3> beta{50.0, 2.0, 0.02};
    SeparableConvolution<3> S(mra, gaussKernel(beta), prec);

    GaussFunc<3> f_func(a, std::pow(a / pi, 1.5), r0);
    FunctionTree<3> f_tree(mra);
    build_grid(f_tree, f_func);
    project(prec, f_tree, f_func);
    FunctionTree<3> g_tree(mra);
    apply(prec, g_tree, S, f_tree);

    std::array<double, 3> gamma;
    double c = std::pow(a / pi, 1.5);
    for (int d = 0; d < 3; d++) {
        gamma[d] = a * beta[d] / (a + beta[d]);
        c *= std::sqrt(pi / (a + beta[d]));
    }
    GaussFunc<3> g_func(gamma, c, r0);
    FunctionTree<3> g_ref(mra);
    build_grid(g_ref, g_func);
    project(prec / 10.0, g_ref, g_func);
    FunctionTree<3> diff(mra);
    add(prec / 10.0, diff, 1.0, g_tree, -1.0, g_ref);
    double err = std::sqrt(diff.getSquareNorm() / g_ref.getSquareNorm());
    INFO("rel err = " << err);
    REQUIRE(err < 10.0 * prec);
}

} // namespace convolution_screening
