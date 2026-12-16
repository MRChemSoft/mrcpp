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

#include "core/LegendreBasis.h"
#include "operators/ABGVOperator.h"
#include "treebuilders/apply.h"
#include "treebuilders/multiply.h"
#include "treebuilders/project.h"
#include "trees/BoundingBox.h"
#include "trees/MultiResolutionAnalysis.h"
#include "utils/CompFunction.h"

using namespace mrcpp;

namespace comp_function {

SCENARIO("Complex values in CompFunction operations", "[comp_function]") {
    const double prec = 1.0e-6;
    BoundingBox<3> world(-3, {-1, -1, -1}, {2, 2, 2});
    MultiResolutionAnalysis<3> mra(world, LegendreBasis(7));
    SetdefaultMRA(&mra);

    auto g0 = [](const Coord<3> &r) { return std::exp(-(r[0] * r[0] + r[1] * r[1] + r[2] * r[2])); };
    auto g1 = [g0](const Coord<3> &r) { return r[0] * g0(r); };

    CompFunctionVector Phi(2);
    project_real(Phi[0], g0, prec);
    project_real(Phi[1], g1, prec);
    const double n0 = Phi[0].getSquareNorm();
    const double n1 = Phi[1].getSquareNorm();

    GIVEN("Real functions rotated by a complex matrix") {
        const double c = std::cos(0.3), s = std::sin(0.3);
        ComplexMatrix U(2, 2);
        U << c, ComplexDouble(0.0, s), ComplexDouble(0.0, s), c;
        CompFunctionVector Psi(2);
        rotate(Phi, U, Psi, prec);
        THEN("the result is complex and keeps Im(U)") {
            REQUIRE(Psi[0].iscomplex());
            REQUIRE(Psi[0].getSquareNorm() == Catch::Approx(c * c * n0 + s * s * n1).epsilon(prec));
            std::unique_ptr<FunctionTree<3, double>> im(Psi[0].complex().Imag());
            REQUIRE(im->getSquareNorm() == Catch::Approx(s * s * n1).epsilon(prec));
        }
    }
    GIVEN("A real function and a metric with negative imaginary part") {
        ABGVOperator<3> D(mra, 0.5, 0.5);
        ComplexDouble metric[4][4] = {};
        for (int i = 0; i < 4; i++) metric[i][i] = {0.0, -1.0};
        CompFunction<3> dg0;
        apply(dg0, D, Phi[0], 0, metric);
        THEN("the result is -i d/dx g0 = 2i g1") {
            ComplexDouble dg0_dot = dot(Phi[1], dg0);
            REQUIRE(std::real(dg0_dot) == Catch::Approx(0.0).margin(prec));
            REQUIRE(std::imag(dg0_dot) == Catch::Approx(2.0 * n1).epsilon(prec));
        }
    }
    GIVEN("The gradient of a real function") {
        ABGVOperator<3> D(mra, 0.5, 0.5);
        auto dx_dot_g1 = [&D, &Phi](CompFunction<3> &f, const ComplexDouble(*metric)[4]) {
            std::vector<CompFunction<3> *> grad = gradient(D, f, metric);
            ComplexDouble result = dot(Phi[1], *grad[0]);
            for (auto *g : grad) delete g;
            return result;
        };
        THEN("with the identity metric it is grad g0: <g1|d/dx g0> = -2 n1") {
            ComplexDouble d = dx_dot_g1(Phi[0], defaultMetric);
            REQUIRE(std::real(d) == Catch::Approx(-2.0 * n1).epsilon(prec));
            REQUIRE(std::imag(d) == Catch::Approx(0.0).margin(prec));
        }
        THEN("with an imaginary metric it is i grad g0: <g1|i d/dx g0> = -2i n1") {
            ComplexDouble metric[4][4] = {};
            for (int i = 0; i < 4; i++) metric[i][i] = {0.0, 1.0};
            ComplexDouble d = dx_dot_g1(Phi[0], metric);
            REQUIRE(std::real(d) == Catch::Approx(0.0).margin(prec));
            REQUIRE(std::imag(d) == Catch::Approx(-2.0 * n1).epsilon(prec));
        }
        THEN("of an input with factor c1 = i it keeps the factor: <g1|d/dx (i g0)> = -2i n1") {
            CompFunction<3> ig0;
            deep_copy(ig0, Phi[0]); // not a shallow copy: c1 would change Phi[0] too
            ig0.func_ptr->data.c1[0] = {0.0, 1.0};
            ComplexDouble d = dx_dot_g1(ig0, defaultMetric);
            REQUIRE(std::real(d) == Catch::Approx(0.0).margin(prec));
            REQUIRE(std::imag(d) == Catch::Approx(-2.0 * n1).epsilon(prec));
        }
    }
    GIVEN("A two-component real function and an imaginary metric") {
        ABGVOperator<3> D(mra, 0.5, 0.5);
        CompFunction<3> f;
        f.defreal();
        f.alloc(2);
        project<3, double>(prec, *f.CompD[0], std::function<double(const Coord<3> &)>(g0));
        project<3, double>(prec, *f.CompD[1], std::function<double(const Coord<3> &)>(g1));
        FunctionTree<3> ref[2] = {FunctionTree<3>(mra), FunctionTree<3>(mra)};
        for (int k = 0; k < 2; k++) apply(ref[k], D, *f.CompD[k], 0);
        THEN("the result is i d/dx, complex only, for a diagonal and an off-diagonal metric") {
            // diagonal: out k = i d/dx f_k; off-diagonal: out k = i d/dx f_(1-k)
            for (int off = 0; off < 2; off++) {
                ComplexDouble metric[4][4] = {};
                for (int k = 0; k < 2; k++) metric[k][off ? 1 - k : k] = {0.0, 1.0};
                CompFunction<3> out;
                apply(out, D, f, 0, metric);
                REQUIRE(out.iscomplex());
                REQUIRE(not out.isreal());
                for (int k = 0; k < 2; k++) {
                    REQUIRE(out.CompD[k] == nullptr);
                    std::unique_ptr<FunctionTree<3, double>> re(out.CompC[k]->Real()), im(out.CompC[k]->Imag());
                    FunctionTree<3> &r = ref[off ? 1 - k : k];
                    REQUIRE(re->getSquareNorm() == Catch::Approx(0.0).margin(prec));
                    REQUIRE(dot(*im, r) == Catch::Approx(r.getSquareNorm()).epsilon(prec));
                }
            }
        }
    }
    GIVEN("A real function copied to complex") {
        CompFunction<3> z;
        CopyToComplex(z, Phi[1]);
        THEN("the copy is complex with the same norm") {
            REQUIRE(z.iscomplex());
            REQUIRE(z.getSquareNorm() == Catch::Approx(n1).epsilon(prec));
        }
    }
    GIVEN("A function deep-copied onto itself and onto a shallow copy of itself") {
        CompFunction<3> a;
        deep_copy(a, Phi[1]);
        const int nNodes = a.getNNodes();
        CompFunction<3> b(a);
        deep_copy(a, a);
        deep_copy(&a, a);
        deep_copy(b, a);
        THEN("its trees and norm are unchanged") {
            REQUIRE(a.getNNodes() == nNodes);
            REQUIRE(a.getSquareNorm() == Catch::Approx(n1).epsilon(prec));
            REQUIRE(b.getSquareNorm() == Catch::Approx(n1).epsilon(prec));
            REQUIRE(b.func_ptr == a.func_ptr);
        }
    }
}

} // namespace comp_function
