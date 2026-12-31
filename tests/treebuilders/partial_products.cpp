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

#include "catch2/catch_all.hpp"

// before treebuilders/add.h, which uses FunctionTreeVector without including it
#include "trees/FunctionTreeVector.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <functional>
#include <memory>
#include <utility>
#include <vector>

#include "core/InterpolatingBasis.h"
#include "treebuilders/add.h"
#include "treebuilders/partial_products.h"
#include "treebuilders/project.h"
#include "trees/FunctionTree.h"
#include "trees/MultiResolutionAnalysis.h"

using namespace mrcpp;

namespace partial_products {

using C = ComplexDouble;
const C I(0.0, 1.0);

/// Normalized lowest-Landau-level function, B along z: sqrt(w^(m+1)/(pi m!)) (x - i y)^m e^{-w rho^2/2}, w = B/2
C chi_m(int m, double B, double x, double y) {
    double w = 0.5 * B;
    double nrm = std::sqrt(std::pow(w, m + 1) / (pi * std::tgamma(m + 1.0)));
    C p(1.0, 0.0);
    for (int k = 0; k < m; k++) p *= C(x, -y);
    return nrm * p * std::exp(-0.5 * w * (x * x + y * y));
}

template <int D> MultiResolutionAnalysis<D> make_mra(int L, int order) {
    BoundingBox<D> box(std::array<int, 2>{-L, L});
    return MultiResolutionAnalysis<D>(box, InterpolatingBasis(order));
}

/// |a - b|^2 for 3D complex trees
double diff_sq(double prec, FunctionTree<3, C> &a, FunctionTree<3, C> &b) {
    FunctionTree<3, C> d(a.getMRA());
    FunctionTreeVector<3, C> v;
    v.push_back(std::make_tuple(C(1.0), &a));
    v.push_back(std::make_tuple(C(-1.0), &b));
    add<3, C>(prec, d, v);
    return d.getSquareNorm();
}

/// Largest |f(z) - ref(z)| over a z grid, relative to the largest |ref(z)|
double rel_max_err_1d(FunctionTree<1, C> &f, const std::function<C(double)> &ref, double z0, double z1, int n = 61) {
    double err = 0.0, mx = 0.0;
    for (int i = 0; i < n; i++) {
        double z = z0 + (z1 - z0) * i / (n - 1.0);
        C r = ref(z);
        err = std::max(err, std::abs(f.evalf({z}) - r));
        mx = std::max(mx, std::abs(r));
    }
    return err / mx;
}

/// Reference c(z0) = int conj(chi) phi(., ., z0) dx dy by adaptive 2D projection of the integrand
C quad_ref(const MultiResolutionAnalysis<2> &mra2, const std::function<C(double, double)> &chi, const std::function<C(double, double, double)> &phi, double z0, int dir, double prec) {
    FunctionTree<2, C> g(mra2);
    std::function<C(const Coord<2> &)> f = [&](const Coord<2> &r) {
        Coord<3> p{};
        int a = (dir == 0) ? 1 : 0, b = (dir == 2) ? 1 : 2;
        p[a] = r[0];
        p[b] = r[1];
        p[dir] = z0;
        return std::conj(chi(r[0], r[1])) * phi(p[0], p[1], p[2]);
    };
    project<2, C>(prec, g, f);
    return g.integrate();
}

TEST_CASE("partial_dot: separable phi = g(x, y) h(z)", "[partial_products]") {
    const double prec = 1.0e-7;
    auto mra1 = make_mra<1>(8, 7);
    auto mra2 = make_mra<2>(8, 7);
    auto mra3 = make_mra<3>(8, 7);
    auto g = [](double x, double y) { return C(std::exp(-((x - 0.3) * (x - 0.3) + 0.5 * (y + 0.2) * (y + 0.2))), 0.0); };
    auto h = [](double z) { return std::exp(-2.0 * (z - 0.4) * (z - 0.4)) * std::exp(I * 0.7 * z); };
    auto chi = [](double x, double y) { return (C(x, -y) + 0.5) * std::exp(-0.8 * (x * x + y * y)); };

    FunctionTree<3, C> phi(mra3);
    std::function<C(const Coord<3> &)> fphi = [&](const Coord<3> &r) { return g(r[0], r[1]) * h(r[2]); };
    project<3, C>(prec, phi, fphi);
    FunctionTree<2, C> x2(mra2);
    std::function<C(const Coord<2> &)> fchi = [&](const Coord<2> &r) { return chi(r[0], r[1]); };
    project<2, C>(prec, x2, fchi);

    C s = quad_ref(mra2, chi, [&](double x, double y, double) { return g(x, y); }, 0.0, 2, prec / 10);
    FunctionTree<1, C> c(mra1);
    partial_dot<C>(c, x2, phi, 2);
    double err = rel_max_err_1d(c, [&](double z) { return s * h(z); }, -3.0, 3.0);
    INFO("separable: max relative error " << err << ", <chi, g> = " << s);
    REQUIRE(err < 1.0e-5);
}

TEST_CASE("partial_dot: Landau levels chi_m against chi_m' h(z)", "[partial_products]") {
    const double prec = 1.0e-7, B = 2.0;
    auto mra1 = make_mra<1>(16, 7);
    auto mra2 = make_mra<2>(16, 7);
    auto mra3 = make_mra<3>(16, 7);
    auto h = [](double z) { return C(std::exp(-0.5 * z * z) * (1.0 + 0.2 * z), 0.0); };
    std::vector<int> ms{0, 1, 3};
    std::vector<std::unique_ptr<FunctionTree<2, C>>> chis;
    std::vector<FunctionTree<2, C> *> chip;
    for (int m : ms) {
        chis.push_back(std::make_unique<FunctionTree<2, C>>(mra2));
        std::function<C(const Coord<2> &)> f = [m, B](const Coord<2> &r) { return chi_m(m, B, r[0], r[1]); };
        project<2, C>(prec, *chis.back(), f);
        chip.push_back(chis.back().get());
    }
    for (int mp : ms) {
        FunctionTree<3, C> phi(mra3);
        std::function<C(const Coord<3> &)> f = [mp, B, &h](const Coord<3> &r) { return chi_m(mp, B, r[0], r[1]) * h(r[2]); };
        project<3, C>(prec, phi, f);
        std::vector<std::unique_ptr<FunctionTree<1, C>>> cs;
        std::vector<FunctionTree<1, C> *> cp;
        for (size_t i = 0; i < ms.size(); i++) {
            cs.push_back(std::make_unique<FunctionTree<1, C>>(mra1));
            cp.push_back(cs.back().get());
        }
        partial_dot<C>(cp, chip, phi, 2); // batched
        for (size_t i = 0; i < ms.size(); i++) {
            double hn = std::sqrt(std::sqrt(pi) * (1.0 + 0.5 * 0.04)); // |h|
            double err = 0.0;
            for (int k = 0; k < 41; k++) {
                double z = -4.0 + 0.2 * k;
                C ref = (ms[i] == mp) ? h(z) : C(0.0);
                err = std::max(err, std::abs(cp[i]->evalf({z}) - ref));
            }
            INFO("m = " << ms[i] << ", m' = " << mp << ": max |c - delta h| = " << err << ", |c| = " << std::sqrt(cp[i]->getSquareNorm()) << ", |h| = " << hn);
            REQUIRE(err < 1.0e-5);
        }
    }
}

TEST_CASE("partial_dot: non-separable phi (H2 model orbital) and unequal depths", "[partial_products]") {
    const double prec = 1.0e-6;
    auto mra1 = make_mra<1>(8, 7);
    auto mra2 = make_mra<2>(8, 7);
    auto mra3 = make_mra<3>(8, 7);
    // H2 along x, field along z: cusps at (+-0.7, 0, 0)
    auto phi_f = [](double x, double y, double z) {
        double r1 = std::sqrt((x - 0.7) * (x - 0.7) + y * y + z * z), r2 = std::sqrt((x + 0.7) * (x + 0.7) + y * y + z * z);
        return C(std::exp(-r1) + std::exp(-r2), 0.0) * std::exp(I * 0.3 * x * z);
    };
    // chi deep (narrow peak) where phi is smooth, plus a broad part: depths differ both ways
    auto chi_f = [](double x, double y) {
        return std::exp(-0.4 * (x * x + y * y)) * C(1.0, 0.5 * x) + 0.3 * std::exp(-40.0 * ((x - 1.5) * (x - 1.5) + (y - 1.0) * (y - 1.0)));
    };
    FunctionTree<3, C> phi(mra3);
    std::function<C(const Coord<3> &)> fphi = [&](const Coord<3> &r) { return phi_f(r[0], r[1], r[2]); };
    project<3, C>(prec, phi, fphi);
    for (int dir : {2, 0, 1}) {
        FunctionTree<2, C> x2(mra2);
        std::function<C(const Coord<2> &)> fchi = [&](const Coord<2> &r) { return chi_f(r[0], r[1]); };
        project<2, C>(prec, x2, fchi);
        FunctionTree<1, C> c(mra1);
        partial_dot<C>(c, x2, phi, dir);
        double err = 0.0, mx = 0.0;
        for (double z0 : {-1.3, -0.4, 0.0, 0.25, 0.9, 2.1}) {
            C ref = quad_ref(mra2, chi_f, phi_f, z0, dir, prec / 10);
            err = std::max(err, std::abs(c.evalf({z0}) - ref));
            mx = std::max(mx, std::abs(ref));
        }
        INFO("dir " << dir << ": max relative error against 2D quadrature " << err / mx << " (phi nodes " << phi.getNNodes() << ", chi nodes " << x2.getNNodes() << ", c nodes " << c.getNNodes() << ")");
        REQUIRE(err / mx < 2.0e-5);
    }
}

TEST_CASE("partial_dot: real trees", "[partial_products]") {
    const double prec = 1.0e-7;
    auto mra1 = make_mra<1>(8, 7);
    auto mra2 = make_mra<2>(8, 7);
    auto mra3 = make_mra<3>(8, 7);
    FunctionTree<3, double> phi(mra3);
    std::function<double(const Coord<3> &)> f3 = [](const Coord<3> &r) { return std::exp(-(r[0] * r[0] + 2.0 * r[1] * r[1] + 0.5 * (r[2] - 1.0) * (r[2] - 1.0))); };
    project<3, double>(prec, phi, f3);
    FunctionTree<2, double> x2(mra2);
    std::function<double(const Coord<2> &)> f2 = [](const Coord<2> &r) { return std::exp(-(r[0] * r[0] + r[1] * r[1])); };
    project<2, double>(prec, x2, f2);
    FunctionTree<1, double> c(mra1);
    partial_dot<double>(c, x2, phi, 2);
    double s = pi / std::sqrt(2.0 * 3.0); // int e^{-2 x^2} e^{-3 y^2}
    double err = 0.0;
    for (double z : {-2.0, 0.0, 1.0, 2.5}) err = std::max(err, std::abs(c.evalf({z}) - s * std::exp(-0.5 * (z - 1.0) * (z - 1.0))));
    REQUIRE(err < 1.0e-6);
}

TEST_CASE("outer: c(z) chi_m(x, y) against the 3D projection", "[partial_products]") {
    const double prec = 1.0e-5;
    auto mra1 = make_mra<1>(16, 7);
    auto mra2 = make_mra<2>(16, 7);
    auto mra3 = make_mra<3>(16, 7);
    auto cz = [](double z) { return std::exp(-1.5 * (z - 0.3) * (z - 0.3)) * C(1.0, 0.4 * z); };
    FunctionTree<1, C> c(mra1);
    std::function<C(const Coord<1> &)> f1 = [&](const Coord<1> &r) { return cz(r[0]); };
    project<1, C>(prec / 10, c, f1);
    for (double B : {1.0, 10.0}) {
        for (int m : {0, 8, 32}) {
            if (B == 1.0 and m == 32) continue; // radius sqrt(2m/B) = 8: the 3D reference would be the cost of the test
            FunctionTree<2, C> x2(mra2);
            std::function<C(const Coord<2> &)> f2 = [m, B](const Coord<2> &r) { return chi_m(m, B, r[0], r[1]); };
            project<2, C>(prec / 10, x2, f2);
            FunctionTree<3, C> out(mra3);
            outer<C>(prec, out, c, x2, 2);
            FunctionTree<3, C> ref(mra3);
            std::function<C(const Coord<3> &)> f3 = [&](const Coord<3> &r) { return cz(r[2]) * chi_m(m, B, r[0], r[1]); };
            project<3, C>(prec, ref, f3);
            double rel = std::sqrt(diff_sq(prec / 10, out, ref) / ref.getSquareNorm());
            double nrm = std::sqrt(out.getSquareNorm()), nref = std::sqrt(c.getSquareNorm() * x2.getSquareNorm());
            INFO("B = " << B << ", m = " << m << ": |out - ref|/|ref| = " << rel << ", |out| = " << nrm << " (|c||chi| = " << nref << "), nodes out " << out.getNNodes() << ", ref " << ref.getNNodes());
            REQUIRE(rel < 10.0 * prec);
            REQUIRE(std::abs(nrm - nref) < 10.0 * prec * nref);
        }
    }
}

TEST_CASE("outer_sum and add_outer", "[partial_products]") {
    const double prec = 1.0e-5, B = 4.0;
    auto mra1 = make_mra<1>(8, 7);
    auto mra2 = make_mra<2>(8, 7);
    auto mra3 = make_mra<3>(8, 7);
    auto c0 = [](double z) { return C(std::exp(-z * z), 0.0); };
    auto c1 = [](double z) { return std::exp(-2.0 * (z - 0.5) * (z - 0.5)) * C(0.0, 1.0); };
    FunctionTree<1, C> t0(mra1), t1(mra1);
    std::function<C(const Coord<1> &)> g0 = [&](const Coord<1> &r) { return c0(r[0]); };
    std::function<C(const Coord<1> &)> g1 = [&](const Coord<1> &r) { return c1(r[0]); };
    project<1, C>(prec / 10, t0, g0);
    project<1, C>(prec / 10, t1, g1);
    FunctionTree<2, C> x0(mra2), x1(mra2);
    std::function<C(const Coord<2> &)> h0 = [B](const Coord<2> &r) { return chi_m(0, B, r[0], r[1]); };
    std::function<C(const Coord<2> &)> h1 = [B](const Coord<2> &r) { return chi_m(2, B, r[0], r[1]); };
    project<2, C>(prec / 10, x0, h0);
    project<2, C>(prec / 10, x1, h1);
    const C w0(0.5, 0.0), w1(-1.0, 2.0);
    std::function<C(const Coord<3> &)> f3 = [&](const Coord<3> &r) {
        return w0 * c0(r[2]) * chi_m(0, B, r[0], r[1]) + w1 * c1(r[2]) * chi_m(2, B, r[0], r[1]);
    };
    FunctionTree<3, C> ref(mra3);
    project<3, C>(prec, ref, f3);

    FunctionTree<3, C> s(mra3);
    std::vector<C> w{w0, w1};
    std::vector<FunctionTree<1, C> *> cv{&t0, &t1};
    std::vector<FunctionTree<2, C> *> xv{&x0, &x1};
    outer_sum<C>(prec, s, w, cv, xv, 2);
    double e1 = std::sqrt(diff_sq(prec / 10, s, ref) / ref.getSquareNorm());

    FunctionTree<3, C> a(mra3);
    outer<C>(prec, a, t0, x0, 2);
    a.rescale(w0);
    add_outer<C>(prec, a, w1, t1, x1, 2);
    double e2 = std::sqrt(diff_sq(prec / 10, a, ref) / ref.getSquareNorm());
    INFO("outer_sum error " << e1 << " (" << s.getNNodes() << " nodes), add_outer error " << e2 << " (" << a.getNNodes() << " nodes)");
    REQUIRE(e1 < 10.0 * prec);
    REQUIRE(e2 < 10.0 * prec);
}

// phi = exp(-sum_d e_d (r_d - s_d)^2), chi(u, v) = exp(-p u^2 - q v^2) with u, v the directions a < b other
// than dir: c(z) = prod_{k = a, b} sqrt(pi/(e_k + p_k)) exp(-e_k p_k s_k^2/(e_k + p_k)) * exp(-e_dir (z - s_dir)^2)
TEST_CASE("partial_dot: Gaussian product against a 2D Gaussian, closed form, every direction", "[partial_products]") {
    const double prec = 1.0e-7;
    auto mra1 = make_mra<1>(8, 7);
    auto mra2 = make_mra<2>(8, 7);
    auto mra3 = make_mra<3>(8, 7);
    const std::array<double, 3> e{1.0, 2.0, 0.5}, sh{0.3, -0.2, 0.6};
    const double p = 0.7, q = 1.6;
    FunctionTree<3, double> phi(mra3);
    std::function<double(const Coord<3> &)> f3 = [&](const Coord<3> &r) {
        double v = 0.0;
        for (int d = 0; d < 3; d++) v += e[d] * (r[d] - sh[d]) * (r[d] - sh[d]);
        return std::exp(-v);
    };
    project<3, double>(prec, phi, f3);
    FunctionTree<2, double> x2(mra2);
    std::function<double(const Coord<2> &)> f2 = [p, q](const Coord<2> &r) { return std::exp(-p * r[0] * r[0] - q * r[1] * r[1]); };
    project<2, double>(prec, x2, f2);
    for (int dir : {0, 1, 2}) {
        int a = (dir == 0) ? 1 : 0, b = (dir == 2) ? 1 : 2;
        double s = 1.0;
        for (auto [k, pk] : {std::pair<int, double>{a, p}, std::pair<int, double>{b, q}}) {
            s *= std::sqrt(pi / (e[k] + pk)) * std::exp(-e[k] * pk * sh[k] * sh[k] / (e[k] + pk));
        }
        FunctionTree<1, double> c(mra1);
        partial_dot<double>(c, x2, phi, dir);
        double err = 0.0;
        for (double z : {-2.0, -0.5, 0.0, 0.6, 1.0, 2.5}) {
            err = std::max(err, std::abs(c.evalf({z}) - s * std::exp(-e[dir] * (z - sh[dir]) * (z - sh[dir]))));
        }
        INFO("dir " << dir << ": max error " << err << " (peak " << s << ")");
        REQUIRE(err < 1.0e-6 * s);
    }
}

// outer and outer_sum reproduce a separable function c(z) chi(x, y) with the 1D factor in direction 0 or 1
TEST_CASE("outer, outer_sum and add_outer: separable function, directions 0 and 1", "[partial_products]") {
    const double prec = 1.0e-5;
    auto mra1 = make_mra<1>(8, 7);
    auto mra2 = make_mra<2>(8, 7);
    auto mra3 = make_mra<3>(8, 7);
    auto cz = [](double z) { return std::exp(-1.5 * (z - 0.3) * (z - 0.3)); };
    auto chi = [](double u, double v) { return (1.0 + 0.5 * u) * std::exp(-(u * u + 2.0 * (v + 0.1) * (v + 0.1))); };
    FunctionTree<1, double> c(mra1);
    std::function<double(const Coord<1> &)> f1 = [&](const Coord<1> &r) { return cz(r[0]); };
    project<1, double>(prec / 10, c, f1);
    FunctionTree<2, double> x2(mra2);
    std::function<double(const Coord<2> &)> f2 = [&](const Coord<2> &r) { return chi(r[0], r[1]); };
    project<2, double>(prec / 10, x2, f2);
    for (int dir : {0, 1}) {
        int a = (dir == 0) ? 1 : 0, b = (dir == 2) ? 1 : 2;
        std::function<double(const Coord<3> &)> f3 = [&](const Coord<3> &r) { return cz(r[dir]) * chi(r[a], r[b]); };
        FunctionTree<3, double> ref(mra3);
        project<3, double>(prec / 10, ref, f3);
        auto rel = [&](FunctionTree<3, double> &f, double w) {
            FunctionTree<3, double> d(mra3);
            add(prec / 10, d, 1.0, f, -w, ref);
            return std::sqrt(d.getSquareNorm() / (w * w * ref.getSquareNorm()));
        };
        FunctionTree<3, double> o(mra3);
        outer<double>(prec, o, c, x2, dir);
        FunctionTree<3, double> s(mra3);
        std::vector<double> w{0.5, 1.5};
        std::vector<FunctionTree<1, double> *> cv{&c, &c};
        std::vector<FunctionTree<2, double> *> xv{&x2, &x2};
        outer_sum<double>(prec, s, w, cv, xv, dir);
        add_outer<double>(prec, o, 1.0, c, x2, dir); // o = 2 c chi
        double e_o = rel(o, 2.0), e_s = rel(s, 2.0);
        INFO("dir " << dir << ": outer + add_outer error " << e_o << ", outer_sum error " << e_s);
        REQUIRE(e_o < 10.0 * prec);
        REQUIRE(e_s < 10.0 * prec);
    }
}

} // namespace partial_products
