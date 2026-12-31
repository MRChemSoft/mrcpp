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

/* General 1D kernels (SeparableTerm::funcs) in SeparableConvolution: R(mu) = (-1/2 d^2 + mu^2/2)^{-1},
 * kernel e^{-mu|x|}/mu projected directly, against analytic results, the Gaussian-sum version
 * and a kernel given as a FunctionTree<1>; 1D and 3D (identity in the other directions). */

#include "catch2/catch_all.hpp"

// before treebuilders/add.h, which uses FunctionTreeVector without including it
#include "trees/FunctionTreeVector.h"

#include <cmath>
#include <functional>

#include "core/InterpolatingBasis.h"
#include "operators/SeparableConvolution.h"
#include "operators/SeparableKernels.h"
#include "treebuilders/add.h"
#include "treebuilders/apply.h"
#include "treebuilders/project.h"
#include "trees/FunctionTree.h"

using namespace mrcpp;

namespace general_kernel_convolution {

const double prec = 1.0e-6;

template <int D> MultiResolutionAnalysis<D> make_mra(int L, int order) {
    BoundingBox<D> box(std::array<int, 2>{-L, L});
    return MultiResolutionAnalysis<D>(box, InterpolatingBasis(order));
}

/// R(mu) e^{-z^2} = (sqrt(pi)/(2 mu)) e^{mu^2/4} [e^{-mu z} erfc(mu/2 - z) + e^{mu z} erfc(mu/2 + z)]
double r_gauss(double mu, double z) {
    return std::sqrt(pi) / (2.0 * mu) * std::exp(0.25 * mu * mu) * (std::exp(-mu * z) * std::erfc(0.5 * mu - z) + std::exp(mu * z) * std::erfc(0.5 * mu + z));
}

/// R(mu) e^{-|z|} = 2/(mu^2 - 1) (e^{-|z|} - e^{-mu |z|}/mu), mu != 1
double r_cusp(double mu, double z) {
    return 2.0 / (mu * mu - 1.0) * (std::exp(-std::abs(z)) - std::exp(-mu * std::abs(z)) / mu);
}

double max_rel_err(FunctionTree<1> &f, const std::function<double(double)> &ref) {
    double err = 0.0, mx = 0.0;
    for (int i = 0; i <= 120; i++) {
        double z = -6.0 + 0.1 * i + 0.0123;
        err = std::max(err, std::abs(f.evalf({z}) - ref(z)));
        mx = std::max(mx, std::abs(ref(z)));
    }
    return err / mx;
}

double rel_diff_1d(FunctionTree<1> &a, FunctionTree<1> &b) {
    FunctionTree<1> d(a.getMRA());
    add(prec / 10.0, d, 1.0, a, -1.0, b);
    return std::sqrt(d.getSquareNorm() / b.getSquareNorm());
}

TEST_CASE("General 1D kernel: R(mu) on a Gaussian and on a cusp", "[general_kernel_convolution], [separable_convolution], [mw_operator]") {
    auto mra = make_mra<1>(16, 7);
    for (double mu : {0.5, 2.0, 5.0}) {
        SeparableConvolution<1> R(mra, slater1d_kernel(mu), prec);
        // Gaussian input
        FunctionTree<1> f(mra), g(mra);
        std::function<double(const Coord<1> &)> gauss = [](const Coord<1> &r) { return std::exp(-r[0] * r[0]); };
        project<1, double>(prec / 10.0, f, gauss);
        apply(prec, g, R, f);
        double e1 = max_rel_err(g, [mu](double z) { return r_gauss(mu, z); });
        // cusp input
        FunctionTree<1> fc(mra), gc(mra);
        std::function<double(const Coord<1> &)> cusp = [](const Coord<1> &r) { return std::exp(-std::abs(r[0])); };
        project<1, double>(prec / 10.0, fc, cusp);
        apply(prec, gc, R, fc);
        double e2 = max_rel_err(gc, [mu](double z) { return r_cusp(mu, z); });
        // Gaussian-sum version of the same kernel
        SeparableTerm<1> t;
        t.factors[0] = slater1d_gauss_exp(mu, prec / 10.0);
        SeparableConvolution<1> RG(mra, SeparableKernel<1>{t}, prec);
        FunctionTree<1> gg(mra);
        apply(prec, gg, RG, f);
        double e3 = rel_diff_1d(g, gg);
        INFO("mu = " << mu << ": Gaussian input " << e1 << ", cusp input " << e2 << ", vs Gaussian sum " << e3 << "; kernel tree depth " << R.getComponent(0, 0).getDepth()
                     << ", Gaussian-sum tree depth " << RG.getComponent(0, 0).getDepth());
        REQUIRE(e1 < 10.0 * prec);
        REQUIRE(e2 < 10.0 * prec);
        REQUIRE(e3 < 10.0 * prec);
    }
}

TEST_CASE("General 1D kernel given as a FunctionTree<1>", "[general_kernel_convolution], [separable_convolution], [mw_operator]") {
    auto mra = make_mra<1>(16, 7);
    auto kmra = make_mra<1>(32, 9); // another MRA: the kernel is re-projected
    const double mu = 1.3;
    FunctionTree<1> ktree(kmra);
    std::function<double(const Coord<1> &)> kf = [mu](const Coord<1> &r) { return std::exp(-mu * std::abs(r[0])) / mu; };
    project<1, double>(prec / 100.0, ktree, kf);
    SeparableTerm<1> t;
    t.funcs[0] = kernel_from_tree(ktree);
    t.widths[0] = 1.0 / mu;
    SeparableConvolution<1> R(mra, SeparableKernel<1>{t}, prec);
    FunctionTree<1> f(mra), g(mra);
    std::function<double(const Coord<1> &)> gauss = [](const Coord<1> &r) { return std::exp(-r[0] * r[0]); };
    project<1, double>(prec / 10.0, f, gauss);
    apply(prec, g, R, f);
    double e = max_rel_err(g, [mu](double z) { return r_gauss(mu, z); });
    INFO("kernel from tree: rel err " << e);
    REQUIRE(e < 10.0 * prec);
}

TEST_CASE("General 1D kernel: R_z(mu) (x) I (x) I in 3D", "[general_kernel_convolution], [separable_convolution], [mw_operator]") {
    auto mra = make_mra<3>(8, 7);
    const double mu = 2.0;
    for (int dir : {2, 0}) {
        // identity_depth 8 covers the input (the default, the depth of the cusp kernel's tree, is far deeper and slow)
        SeparableConvolution<3> R(mra, slater1d_kernel_3d(mu, dir), prec, 8);
        REQUIRE(R.isIdentity(0, (dir + 1) % 3));
        REQUIRE(not R.isIdentity(0, dir));
        auto perp = [dir](const Coord<3> &r) {
            double s = 0.0;
            for (int d = 0; d < 3; d++)
                if (d != dir) s += (1.0 + d) * (r[d] - 0.1) * (r[d] - 0.1);
            return std::exp(-s);
        };
        FunctionTree<3> f(mra), g(mra), ref(mra);
        std::function<double(const Coord<3> &)> ff = [&](const Coord<3> &r) { return perp(r) * std::exp(-r[dir] * r[dir]); };
        project<3, double>(prec / 10.0, f, ff);
        apply(prec, g, R, f);
        std::function<double(const Coord<3> &)> rf = [&](const Coord<3> &r) { return perp(r) * r_gauss(mu, r[dir]); };
        project<3, double>(prec / 10.0, ref, rf);
        FunctionTree<3> d(mra);
        add(prec / 10.0, d, 1.0, g, -1.0, ref);
        double e = std::sqrt(d.getSquareNorm() / ref.getSquareNorm());
        INFO("3D, dir " << dir << ": rel err " << e << ", R_z tree depth " << R.getComponent(0, dir).getDepth() << ", input depth " << f.getDepth());
        REQUIRE(e < 10.0 * prec);
    }
}

} // namespace general_kernel_convolution
