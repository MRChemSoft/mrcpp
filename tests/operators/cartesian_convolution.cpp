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
#include "operators/CartesianConvolution.h"
#include "treebuilders/add.h"
#include "treebuilders/apply.h"
#include "treebuilders/grid.h"
#include "treebuilders/project.h"
#include "trees/FunctionTree.h"

using namespace mrcpp;

namespace cartesian_convolution {

/* Kernel K(r) = sum_m alpha_m x^px y^py z^pz exp(-beta_m |r|^2), via
 * setCartesianComponents(px, py, pz), applied to a normalized Gaussian
 * f(r) = prod_d sqrt(a/pi) exp(-a (r_d - r0_d)^2). Analytic result, per direction
 * with w = r_d - r0_d, gamma = a beta / (a + beta) and s = sqrt(a / (a + beta)):
 *   p = 0:  s exp(-gamma w^2)
 *   p = 1:  s exp(-gamma w^2) a w / (a + beta)
 *   p = 2:  s exp(-gamma w^2) [1 / (2 (a + beta)) + a^2 w^2 / (a + beta)^2]
 * (p = 2 from u^2 exp(-beta u^2) = -d/dbeta exp(-beta u^2)).
 * Powers in directions 1 and 2 make those factors wider than direction 0, which
 * the band screening must handle. */
void applyCartesian(int px, int py, int pz) {
    const double prec = 1.0e-5;
    const int order = 5;
    const double a = 2.0;
    const std::vector<double> alpha{1.0, 0.5};
    const std::vector<double> beta{1.0, 4.0};
    const std::array<int, 3> pw{px, py, pz};
    const Coord<3> r0{0.2, 0.05, -0.1};

    BoundingBox<3> world(-3, {-1, -1, -1}, {2, 2, 2}); // [-8, 8]^3
    MultiResolutionAnalysis<3> mra(world, InterpolatingBasis(order));

    GaussExp<1> kernel;
    for (size_t m = 0; m < alpha.size(); m++) kernel.append(GaussFunc<1>(beta[m], alpha[m]));
    CartesianConvolution O(mra, kernel, prec);
    O.setCartesianComponents(px, py, pz);

    GaussFunc<3> f_func(a, std::pow(a / pi, 1.5), r0);
    FunctionTree<3> f_tree(mra);
    build_grid(f_tree, f_func);
    project(prec, f_tree, f_func);

    // Analytic result as a sum of products of the 1D factors above
    GaussExp<3> g_func;
    for (size_t m = 0; m < alpha.size(); m++) {
        double ab = a + beta[m];
        double gamma = a * beta[m] / ab;
        // per direction: list of (coefficient, power) of the polynomial prefactor
        std::array<std::vector<std::pair<double, int>>, 3> poly;
        for (int d = 0; d < 3; d++) {
            if (pw[d] == 0) poly[d] = {{1.0, 0}};
            if (pw[d] == 1) poly[d] = {{a / ab, 1}};
            if (pw[d] == 2) poly[d] = {{1.0 / (2.0 * ab), 0}, {a * a / (ab * ab), 2}};
        }
        double c0 = alpha[m] * std::pow(a / ab, 1.5);
        for (auto &tx : poly[0])
            for (auto &ty : poly[1])
                for (auto &tz : poly[2]) {
                    std::array<int, 3> p{tx.second, ty.second, tz.second};
                    g_func.append(GaussFunc<3>(gamma, c0 * tx.first * ty.first * tz.first, r0, p));
                }
    }
    FunctionTree<3> g_ref(mra);
    build_grid(g_ref, g_func);
    project(prec / 10.0, g_ref, g_func);

    FunctionTree<3> g_tree(mra);
    apply(prec, g_tree, O, f_tree);

    FunctionTree<3> diff(mra);
    add(prec / 10.0, diff, 1.0, g_tree, -1.0, g_ref);
    double rel_err = std::sqrt(diff.getSquareNorm() / g_ref.getSquareNorm());
    INFO("powers (" << px << "," << py << "," << pz << "), rel_err = " << rel_err);
    REQUIRE(rel_err < 10.0 * prec);
}

TEST_CASE("Apply Cartesian convolution", "[apply_cartesian], [cartesian_convolution], [mw_operator]") {
    SECTION("(0,0,0)") { applyCartesian(0, 0, 0); }
    SECTION("(0,2,0)") { applyCartesian(0, 2, 0); }
    SECTION("(0,0,2)") { applyCartesian(0, 0, 2); }
    SECTION("(1,0,2)") { applyCartesian(1, 0, 2); }
}

} // namespace cartesian_convolution
