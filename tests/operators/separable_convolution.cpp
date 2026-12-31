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
#include <functional>
#include <memory>
#include <stdexcept>

#include "core/InterpolatingBasis.h"
#include "functions/GaussExp.h"
#include "functions/GaussFunc.h"
#include "operators/PoissonKernel.h"
#include "operators/PoissonOperator.h"
#include "operators/SeparableConvolution.h"
#include "operators/SeparableKernels.h"
#include "treebuilders/add.h"
#include "treebuilders/apply.h"
#include "treebuilders/grid.h"
#include "treebuilders/project.h"
#include "trees/FunctionTree.h"
#include "utils/omp_utils.h"

using namespace mrcpp;

namespace separable_convolution {

const double prec = 1.0e-5;
const int order = 5;
const double a = 2.0; // input f(r) = prod_d sqrt(a/pi) exp(-a (r_d - r0_d)^2)
const Coord<3> r0{0.2, 0.05, -0.1};

MultiResolutionAnalysis<3> makeMRA() {
    BoundingBox<3> world(-3, {-1, -1, -1}, {2, 2, 2}); // [-8, 8]^3
    return MultiResolutionAnalysis<3>(world, InterpolatingBasis(order));
}

void projectInput(FunctionTree<3> &f_tree) {
    GaussFunc<3> f_func(a, std::pow(a / pi, 1.5), r0);
    build_grid(f_tree, f_func);
    project(prec, f_tree, f_func);
}

double relDiff(FunctionTree<3> &g, FunctionTree<3> &ref) {
    FunctionTree<3> diff(g.getMRA());
    add(prec / 10.0, diff, 1.0, g, -1.0, ref);
    return std::sqrt(diff.getSquareNorm() / ref.getSquareNorm());
}

// Test kernels (not part of the library): normalized 1D heat kernel g_t (variance t), the
// two-term identity 2 g_t(y) g_t(z) - g_2t(y) g_2t(z), and X_mu(x) times either the two-term
// or the exact identity in (y, z), X_mu = slater1d_gauss_exp(mu, prec)
GaussExp<1> heatKernel1d(double t) {
    GaussExp<1> out;
    out.append(GaussFunc<1>(1.0 / (2.0 * t), 1.0 / std::sqrt(2.0 * pi * t)));
    return out;
}

SeparableKernel<3> slaterTwoTermKernel(double mu, double t, double prec) {
    SeparableKernel<3> out(2);
    out[0].coef = 2.0;
    out[0].factors = {slater1d_gauss_exp(mu, prec), heatKernel1d(t), heatKernel1d(t)};
    out[1].coef = -1.0;
    out[1].factors = {slater1d_gauss_exp(mu, prec), heatKernel1d(2.0 * t), heatKernel1d(2.0 * t)};
    return out;
}

SeparableKernel<3> slaterIdentityKernel(double mu, double prec) {
    SeparableKernel<3> out(1);
    out[0].coef = 1.0;
    out[0].factors[0] = slater1d_gauss_exp(mu, prec);
    out[0].identity = {false, true, true};
    return out;
}

// (a) The Poisson Gaussian expansion, given as separable terms, reproduces PoissonOperator
TEST_CASE("Separable convolution: isotropic Poisson kernel", "[separable_convolution_isotropic], [separable_convolution], [mw_operator]") {
    auto mra = makeMRA();
    // Same kernel as PoissonOperator(mra, prec) builds internally
    double k_prec = prec / 10.0;
    PoissonKernel p_kern(k_prec, mra.calcMinDistance(k_prec), mra.calcMaxDistance());
    SeparableKernel<3> s_kern;
    for (size_t m = 0; m < p_kern.size(); m++) {
        SeparableTerm<3> term;
        term.coef = p_kern.getCoef(m);
        for (int d = 0; d < 3; d++) {
            term.factors[d] = GaussExp<1>();
            term.factors[d].append(GaussFunc<1>(p_kern.getExp(m)[0], 1.0));
        }
        s_kern.push_back(term);
    }
    PoissonOperator P(mra, prec);
    SeparableConvolution<3> S(mra, s_kern, prec);
    REQUIRE(S.size() == P.size());

    FunctionTree<3> f_tree(mra);
    projectInput(f_tree);
    FunctionTree<3> g_P(mra), g_S(mra);
    apply(prec, g_P, P, f_tree);
    apply(prec, g_S, S, f_tree);
    double err = relDiff(g_S, g_P);
    INFO("rel diff separable vs Poisson = " << err);
    REQUIRE(err < prec);
}

// (b) Anisotropic Gaussian terms of both signs; the widest factor is not in direction 0.
// e^{-b u^2} * G_a = sqrt(a/(a+b)) e^{-a b/(a+b) w^2} * sqrt(a/pi) ... per direction.
TEST_CASE("Separable convolution: anisotropic Gaussians", "[separable_convolution_anisotropic], [separable_convolution], [mw_operator]") {
    auto mra = makeMRA();
    const std::vector<double> coef{1.0, -0.4};
    // Narrow and wide factors in the same term: the wide factor's operator tree
    // must reach the depth of the narrow one (before that fix: rel err 6e-3)
    const std::vector<std::array<double, 3>> beta{{50.0, 0.05, 2.0}, {10.0, 3.0, 0.02}};

    SeparableKernel<3> kern;
    GaussExp<3> g_func;
    for (size_t m = 0; m < coef.size(); m++) {
        SeparableTerm<3> term;
        term.coef = coef[m];
        std::array<double, 3> gamma;
        double c = coef[m] * std::pow(a / pi, 1.5);
        for (int d = 0; d < 3; d++) {
            term.factors[d].append(GaussFunc<1>(beta[m][d], 1.0));
            gamma[d] = a * beta[m][d] / (a + beta[m][d]);
            c *= std::sqrt(pi / (a + beta[m][d]));
        }
        kern.push_back(term);
        g_func.append(GaussFunc<3>(gamma, c, r0));
    }
    SeparableConvolution<3> S(mra, kern, prec);

    FunctionTree<3> f_tree(mra);
    projectInput(f_tree);
    FunctionTree<3> g_tree(mra);
    apply(prec, g_tree, S, f_tree);

    FunctionTree<3> g_ref(mra);
    build_grid(g_ref, g_func);
    project(prec / 10.0, g_ref, g_func);
    double err = relDiff(g_tree, g_ref);
    INFO("rel err anisotropic = " << err);
    REQUIRE(err < 10.0 * prec);
}

// Analytic (e^{-mu|x|}/mu) * G_a(x):
//   1/(2 mu) e^{-a x^2} [erfcx(mu/(2 sqrt a) - sqrt(a) x) + erfcx(mu/(2 sqrt a) + sqrt(a) x)],
// with e^{-a x^2} erfcx(z) = 2 e^{mu^2/(4a) -+ mu x} - e^{-a x^2} erfcx(-z) for z < 0.
double slaterGauss(double mu, double x) {
    double sa = std::sqrt(a);
    // z^2 - a x^2 = mu^2/(4a) -+ mu x: combine the exponents to avoid overflow
    auto part = [&](double z, double sgn) {
        double e = std::exp(mu * mu / (4.0 * a) - sgn * mu * x);
        if (z >= 0.0) return e * std::erfc(z);
        return e * (2.0 - std::erfc(-z));
    };
    double z1 = mu / (2.0 * sa) - sa * x;
    double z2 = mu / (2.0 * sa) + sa * x;
    return (part(z1, 1.0) + part(z2, -1.0)) / (2.0 * mu);
}

// Normalized Gaussian G_a convolved with g_t (variance t): normalized Gaussian of exponent a/(1+2at)
double heatGauss(double t, double w) {
    double ap = a / (1.0 + 2.0 * a * t);
    return std::sqrt(ap / pi) * std::exp(-ap * w * w);
}

// (c) X_mu(x) (x) two-term identity(y,z) (two terms sharing the x factor), against the true Slater-Gaussian
// convolution, so the error of the Gaussian-sum fit is included
void applySlater(double mu, int reach) {
    auto mra = makeMRA();
    const double t = 1.0e-2;
    {
        auto kern = slaterTwoTermKernel(mu, t, prec);
        std::unique_ptr<SeparableConvolution<3>> S_ptr;
        if (reach < 0)
            S_ptr = std::make_unique<SeparableConvolution<3>>(mra, kern, prec);
        else
            S_ptr = std::make_unique<SeparableConvolution<3>>(mra, kern, prec, mra.getRootScale(), reach);
        auto &S = *S_ptr;
        REQUIRE(S.size() == 2);

        FunctionTree<3> f_tree(mra);
        projectInput(f_tree);
        FunctionTree<3> g_tree(mra);
        apply(prec, g_tree, S, f_tree);

        std::function<double(const Coord<3> &)> ref = [mu, t](const Coord<3> &r) {
            double x = r[0] - r0[0], y = r[1] - r0[1], z = r[2] - r0[2];
            double yz = 2.0 * heatGauss(t, y) * heatGauss(t, z) - heatGauss(2.0 * t, y) * heatGauss(2.0 * t, z);
            return slaterGauss(mu, x) * yz;
        };
        FunctionTree<3> g_ref(mra);
        build_grid(g_ref, g_tree);
        project<3, double>(prec / 10.0, g_ref, ref);
        double err = relDiff(g_tree, g_ref);
        INFO("mu = " << mu << ", reach = " << reach << ", rel err vs analytic = " << err);
        REQUIRE(err < 10.0 * prec);
    }
}

TEST_CASE("Separable convolution: Slater x two-term identity", "[separable_convolution_slater], [separable_convolution], [mw_operator]") {
    SECTION("mu = 1.5") { applySlater(1.5, -1); }
    SECTION("mu = 3") { applySlater(3.0, -1); }
    // Long tail across the whole box (before the common-depth T blocks: rel err 1.7e-4)
    SECTION("mu = 0.5") { applySlater(0.5, -1); }
    // Same through the (root, reach) constructor, kernel domain |u| < 32
    SECTION("mu = 0.5, root/reach constructor") { applySlater(0.5, 3); }
}

// (e) Exact identity in y and z: X_mu (x) I (x) I against the true Slater-Gaussian convolution
// in x, with an input much narrower in y,z than in x (deep y,z structure)
void applySlaterIdentity(double mu, double b, int identity_depth) {
    auto mra = makeMRA();
    GaussFunc<3> f_func(std::array<double, 3>{a, b, b}, std::sqrt(a / pi) * (b / pi), r0);
    FunctionTree<3> f_tree(mra);
    build_grid(f_tree, f_func);
    project(prec, f_tree, f_func);

    SeparableConvolution<3> S(mra, slaterIdentityKernel(mu, prec), prec, identity_depth);
    REQUIRE(S.size() == 1);
    REQUIRE(S.isIdentity(0, 1));
    REQUIRE(S.isIdentity(0, 2));
    REQUIRE(not S.isIdentity(0, 0));
    FunctionTree<3> g_tree(mra);
    apply(prec, g_tree, S, f_tree);

    std::function<double(const Coord<3> &)> ref = [mu, b](const Coord<3> &r) {
        double y = r[1] - r0[1], z = r[2] - r0[2];
        return slaterGauss(mu, r[0] - r0[0]) * (b / pi) * std::exp(-b * (y * y + z * z));
    };
    FunctionTree<3> g_ref(mra);
    build_grid(g_ref, f_tree); // the input grid alone misses the narrow y,z peak far out in x
    build_grid(g_ref, g_tree);
    project<3, double>(prec / 10.0, g_ref, ref);
    double err = relDiff(g_tree, g_ref);
    INFO("mu = " << mu << ", b = " << b << ", f depth " << f_tree.getDepth() << ", x tree depth " << S.getComponent(0, 0).getDepth() << ", rel err vs analytic = " << err);
    REQUIRE(err < 10.0 * prec);
}

TEST_CASE("Separable convolution: Slater x exact identity", "[separable_convolution_identity], [separable_convolution], [mw_operator]") {
    SECTION("mu = 1.5, b = 2, default identity depth") { applySlaterIdentity(1.5, 2.0, -1); }
    SECTION("mu = 1.5, b = 300, default identity depth") { applySlaterIdentity(1.5, 300.0, -1); }
    SECTION("mu = 0.5, b = 300, identity depth 10") { applySlaterIdentity(0.5, 300.0, 10); }
}

// (h) An input deeper in the identity directions than identity_depth allows is an error, not a silent loss
TEST_CASE("Separable convolution: too small identity_depth throws", "[separable_convolution_identity_check], [separable_convolution], [mw_operator]") {
    auto mra = makeMRA();
    const double b = 300.0;
    GaussFunc<3> f_func(std::array<double, 3>{a, b, b}, std::sqrt(a / pi) * (b / pi), r0);
    FunctionTree<3> f_tree(mra);
    build_grid(f_tree, f_func);
    project(prec, f_tree, f_func);

    SeparableConvolution<3> S_shallow(mra, slaterIdentityKernel(1.5, prec), prec, 2);
    REQUIRE(S_shallow.getIdentityDepth(0) == 2);
    FunctionTree<3> g_tree(mra);
    REQUIRE_THROWS_AS(apply(prec, g_tree, S_shallow, f_tree), std::runtime_error);

    // operators without identity directions are not affected
    SeparableConvolution<3> S2(mra, slaterTwoTermKernel(1.5, 1.0e-2, prec), prec);
    REQUIRE(S2.getIdentityDepth(0) == -1);
    FunctionTree<3> g2(mra);
    REQUIRE_NOTHROW(apply(prec, g2, S2, f_tree));
}

// (f) The two-term heat identity tends to the exact identity: for f = G_a(x) G_c(y) G_c(z)
// the relative difference is the identity error on G_c G_c, E[(1 - e^{-tc u})^4]^{1/2},
// u ~ Gamma(1), = (sum_j C(4,j) (-1)^j / (1 + j t c))^{1/2} ~ sqrt(24) (tc)^2
TEST_CASE("Separable convolution: two-term identity tends to the exact identity", "[separable_convolution_identity_limit], [separable_convolution], [mw_operator]") {
    auto mra = makeMRA();
    const double mu = 1.5, c = a;
    FunctionTree<3> f_tree(mra);
    projectInput(f_tree);
    SeparableConvolution<3> S_I(mra, slaterIdentityKernel(mu, prec), prec);
    FunctionTree<3> g_I(mra);
    apply(prec, g_I, S_I, f_tree);
    for (double t : {1.0e-2, 3.0e-3}) {
        SeparableConvolution<3> S_t(mra, slaterTwoTermKernel(mu, t, prec), prec);
        FunctionTree<3> g_t(mra);
        apply(prec, g_t, S_t, f_tree);
        double x = t * c, s = 0.0;
        const double binom[5] = {1.0, -4.0, 6.0, -4.0, 1.0};
        for (int j = 0; j < 5; j++) s += binom[j] / (1.0 + j * x);
        double expected = std::sqrt(s);
        double diff = relDiff(g_t, g_I);
        INFO("t = " << t << ", rel diff two-term vs exact = " << diff << ", expected " << expected);
        REQUIRE(diff == Catch::Approx(expected).epsilon(0.05));
    }
}

// (g) Identity in direction 0 and a negative coefficient (the sign goes on direction 1)
TEST_CASE("Separable convolution: identity in direction 0, negative coefficient", "[separable_convolution_identity_sign], [separable_convolution], [mw_operator]") {
    auto mra = makeMRA();
    const double coef = -0.5, by = 1.0, bz = 3.0;
    SeparableKernel<3> kern(1);
    kern[0].coef = coef;
    kern[0].identity = {true, false, false};
    kern[0].factors[1].append(GaussFunc<1>(by, 1.0));
    kern[0].factors[2].append(GaussFunc<1>(bz, 1.0));
    SeparableConvolution<3> S(mra, kern, prec);

    FunctionTree<3> f_tree(mra);
    projectInput(f_tree);
    FunctionTree<3> g_tree(mra);
    apply(prec, g_tree, S, f_tree);

    std::array<double, 3> gamma{a, a * by / (a + by), a * bz / (a + bz)};
    double c0 = coef * std::pow(a / pi, 1.5) * std::sqrt(pi / (a + by)) * std::sqrt(pi / (a + bz));
    GaussFunc<3> g_func(gamma, c0, r0);
    FunctionTree<3> g_ref(mra);
    build_grid(g_ref, g_func);
    project(prec / 10.0, g_ref, g_func);
    double err = relDiff(g_tree, g_ref);
    INFO("rel err = " << err);
    REQUIRE(g_tree.integrate() == Catch::Approx(coef * pi / std::sqrt(by * bz)).epsilon(10.0 * prec));
    REQUIRE(err < 10.0 * prec);
}

// (d) Result independent of the number of OpenMP threads
TEST_CASE("Separable convolution: thread invariance", "[separable_convolution_threads], [separable_convolution], [mw_operator]") {
    auto mra = makeMRA();
    SeparableConvolution<3> S2(mra, slaterTwoTermKernel(1.0, 1.0e-2, prec), prec);
    SeparableConvolution<3> SI(mra, slaterIdentityKernel(1.0, prec), prec);
    FunctionTree<3> f_tree(mra);
    projectInput(f_tree);

    int saved = mrcpp::max_threads;
    for (auto *S : {&S2, &SI}) {
        std::vector<int> nodes;
        std::vector<double> norms;
        for (int n : {1, 4}) {
            set_max_threads(n);
            FunctionTree<3> g_tree(mra);
            apply(prec, g_tree, *S, f_tree);
            nodes.push_back(g_tree.getNNodes());
            norms.push_back(g_tree.getSquareNorm());
        }
        REQUIRE(nodes[0] == nodes[1]);
        REQUIRE(norms[0] == Catch::Approx(norms[1]).epsilon(1.0e-12));
    }
    set_max_threads(saved);
}

} // namespace separable_convolution
