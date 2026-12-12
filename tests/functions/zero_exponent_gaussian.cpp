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

/*
 * A Gaussian with a zero exponent in one direction, e.g. exp(-gamma (y^2 + z^2)): constant along x.
 * Used as a Gaussian weight that is constant along the magnetic field.
 */

#include <cmath>
#include <stdexcept>

#include "catch2/catch_all.hpp"

#include "factory_functions.h"

#include "functions/GaussFunc.h"
#include "functions/GaussPoly.h"
#include "functions/function_utils.h"
#include "treebuilders/grid.h"
#include "treebuilders/project.h"

using namespace mrcpp;

namespace zero_exponent_gaussian {

// Exposes the protected screening/visibility interface used by the tree builders
template <int D> class GaussProbe : public GaussFunc<D> {
public:
    using GaussFunc<D>::GaussFunc;
    using Gaussian<D>::isVisibleAtScale;
    using Gaussian<D>::isZeroOnInterval;
};

// int_{-L}^{L} exp(-a (y - y0)^2) dy
double gauss_integral(double a, double y0, double L) {
    return 0.5 * std::sqrt(pi / a) * (std::erf(std::sqrt(a) * (L - y0)) + std::erf(std::sqrt(a) * (L + y0)));
}

TEST_CASE("Gaussian with a zero exponent", "[zero_exponent_gaussian]") {
    const int D = 3;
    const double gamma = 0.7;
    const double c = 1.3;
    const Coord<D> pos{0.4, 0.25, -0.5};
    const std::array<double, D> alpha{0.0, gamma, gamma};
    GaussProbe<D> gauss(alpha, c, pos);

    auto ref_val = [&](const Coord<D> &r) {
        double q2 = 0.0;
        for (int d = 1; d < D; d++) q2 += (r[d] - pos[d]) * (r[d] - pos[d]);
        return c * std::exp(-gamma * q2);
    };

    SECTION("evaluation, visibility and zero test") {
        for (double x : {-7.9, -1.0, 0.0, 3.3, 7.9}) {
            Coord<D> r{x, 0.6, -0.1};
            REQUIRE(gauss.evalf(r) == Catch::Approx(ref_val(r)).epsilon(1.0e-14));
        }
        // Same visibility as the Gaussian with the same exponent in all directions
        GaussProbe<D> iso(gamma, c, pos);
        for (int scale = -6; scale < 12; scale++) {
            REQUIRE(gauss.isVisibleAtScale(scale, 8) == iso.isVisibleAtScale(scale, 8));
        }
        // Constant in x and y: visible on every scale
        GaussProbe<D> flat2({0.0, 0.0, gamma}, c, pos);
        GaussProbe<D> iso_z(gamma, c, pos);
        for (int scale = -6; scale < 12; scale++) {
            REQUIRE(flat2.isVisibleAtScale(scale, 8) == iso_z.isVisibleAtScale(scale, 8));
        }
        GaussProbe<D> flat3({0.0, 0.0, 0.0}, c, pos);
        REQUIRE(flat3.isVisibleAtScale(-10, 8));

        // Far away along x: not zero (constant there); far away along y: zero
        double a_x[D] = {100.0, -1.0, -1.0}, b_x[D] = {101.0, 1.0, 1.0};
        double a_y[D] = {-1.0, 100.0, -1.0}, b_y[D] = {1.0, 101.0, 1.0};
        REQUIRE_FALSE(gauss.isZeroOnInterval(a_x, b_x));
        REQUIRE(gauss.isZeroOnInterval(a_y, b_y));

        // Screening: infinite limits along x, finite across
        GaussFunc<D> screened(alpha, c, pos);
        screened.calcScreening(5.0);
        REQUIRE(std::isinf(screened.getUpperBounds()[0]));
        REQUIRE(std::isfinite(screened.getUpperBounds()[1]));
        Coord<D> r_far{1.0e6, 0.25, -0.5};
        REQUIRE(screened.evalf(r_far) == Catch::Approx(c));
    }

    SECTION("norm and overlap diverge: clear error") {
        REQUIRE_THROWS_AS(gauss.calcSquareNorm(), std::runtime_error);
        REQUIRE_THROWS_AS(function_utils::calc_overlap(gauss, gauss), std::runtime_error);
        // One zero exponent and one finite exponent: finite overlap
        GaussFunc<D> iso(gamma, 1.0, pos);
        double S = function_utils::calc_overlap(gauss, iso);
        REQUIRE(S == Catch::Approx(c * std::sqrt(pi / gamma) * (pi / (2.0 * gamma))));
    }

    SECTION("product of Gaussians with zero exponents") {
        GaussFunc<D> g1({0.0, gamma, 0.3}, 1.0, Coord<D>{0.4, 0.25, -0.5}, {1, 0, 0});
        GaussFunc<D> g2({0.0, 0.2, 0.0}, 2.0, Coord<D>{-0.6, 0.1, 0.3}, {2, 0, 1});
        GaussPoly<D> prod = g1.mult(g2);
        for (const auto &r : {Coord<D>{0.3, 0.1, 0.2}, Coord<D>{-2.0, 1.5, -1.0}, Coord<D>{5.0, -0.7, 2.5}}) {
            double ref = g1.evalf(r) * g2.evalf(r);
            double val = prod.evalf(r);
            REQUIRE(std::isfinite(val));
            REQUIRE(val == Catch::Approx(ref).epsilon(1.0e-12).margin(1.0e-14));
        }
    }

    SECTION("projection on a box") {
        const double prec = 1.0e-6;
        const double L = 8.0;
        auto world = BoundingBox<D>(-3, {-1, -1, -1}, {2, 2, 2}); // [-8, 8]^3
        auto MRA = MultiResolutionAnalysis<D>(world, InterpolatingBasis(7), 25);
        FunctionTree<D> tree(MRA);
        build_grid<D>(tree, gauss);
        project<D>(prec, tree, gauss);

        // Point values, including near the box faces along x
        for (const auto &r : {Coord<D>{0.0, 0.0, 0.0}, Coord<D>{-7.9, 0.3, -0.6}, Coord<D>{7.9, 1.0, 0.2},
                              Coord<D>{2.5, -0.8, -1.4}, Coord<D>{-4.1, 2.0, 1.0}}) {
            REQUIRE(tree.evalf(r) == Catch::Approx(ref_val(r)).margin(10.0 * prec));
        }

        // Integral over the box: 2L * I_y * I_z
        double I_ref = c * 2.0 * L * gauss_integral(gamma, pos[1], L) * gauss_integral(gamma, pos[2], L);
        REQUIRE(tree.integrate() == Catch::Approx(I_ref).epsilon(prec));

        // Squared norm over the box: c^2 2L * (int exp(-2 gamma (y - y0)^2))^2
        double N_ref = c * c * 2.0 * L * gauss_integral(2.0 * gamma, pos[1], L) * gauss_integral(2.0 * gamma, pos[2], L);
        REQUIRE(tree.getSquareNorm() == Catch::Approx(N_ref).epsilon(prec));
    }
}

} // namespace zero_exponent_gaussian
