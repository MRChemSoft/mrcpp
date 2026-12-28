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

#include <cmath>
#include <sstream>

#include "catch2/catch_all.hpp"

#include "factory_functions.h"

#include "functions/function_utils.h"

#include "treebuilders/grid.h"
#include "treebuilders/multiply.h"
#include "treebuilders/project.h"
#include "trees/MWNode.h"
#include "utils/Printer.h"

using namespace mrcpp;

namespace projection {

template <int D> void testProjectFunction();
template <int D> void testProjectNarrowPeriodicGaussian();
template <int D> void testProjectWidePeriodicGaussian();

SCENARIO("Projecting Gaussian function", "[projection], [tree_builder], [trees]") {
    GIVEN("a Gaussian of unit charge in 1D") { testProjectFunction<1>(); }
    GIVEN("a Gaussian of unit charge in 2D") { testProjectFunction<2>(); }
    GIVEN("a Gaussian of unit charge in 3D") { testProjectFunction<3>(); }
    GIVEN("A periodic narrow Gaussian of unit charge in 1D") { testProjectNarrowPeriodicGaussian<1>(); }
    GIVEN("A periodic narrow Gaussian of unit charge in 2D") { testProjectNarrowPeriodicGaussian<2>(); }
    GIVEN("A periodic narrow Gaussian of unit charge in 3D") { testProjectNarrowPeriodicGaussian<3>(); }
    GIVEN("A periodic wide Gaussian of unit charge in 1D") { testProjectWidePeriodicGaussian<1>(); }
    GIVEN("A periodic wide Gaussian of unit charge in 2D") { testProjectWidePeriodicGaussian<2>(); }
    GIVEN("A periodic wide Gaussian of unit charge in 3D") { testProjectWidePeriodicGaussian<3>(); }
}

template <int D> void testProjectFunction() {
    GaussFunc<D> *func = nullptr;
    initialize(&func);
    MultiResolutionAnalysis<D> *mra = nullptr;
    initialize(&mra);

    WHEN("the function is projected on the default grid") {
        FunctionTree<D> tree(*mra);
        project(-1.0, tree, *func);
        THEN("it integrates to approximately one") { REQUIRE(tree.integrate() == Catch::Approx(1.0).margin(1.0)); }
        THEN("the dot product with itself is equal to its squared norm") {
            const double norm = tree.getSquareNorm();
            REQUIRE(dot(tree, tree) == Catch::Approx(norm));
        }
    }
    WHEN("the function is projected on an adapted grid") {
        FunctionTree<D> tree(*mra);
        build_grid(tree, *func);
        project(-1.0, tree, *func);
        THEN("it integrates to approximately one") { REQUIRE(tree.integrate() == Catch::Approx(1.0).epsilon(1.0e-3)); }
        THEN("the dot product with itself is equal to its squared norm") {
            const double norm = tree.getSquareNorm();
            REQUIRE(dot(tree, tree) == Catch::Approx(norm));
        }
    }
    WHEN("the function is projected with guaranteed precision") {
        const double prec = 1.0e-4;
        FunctionTree<D> f_tree(*mra);
        project(prec, f_tree, *func);
        THEN("it integrates to approximately one") { REQUIRE(f_tree.integrate() == Catch::Approx(1.0).epsilon(1.0e-8)); }
        THEN("the dot product with itself is equal to its squared norm") {
            const double norm = f_tree.getSquareNorm();
            REQUIRE(dot(f_tree, f_tree) == Catch::Approx(norm));
        }
        AND_WHEN("the function is projected on an identical grid") {
            FunctionTree<D> g_tree(*mra);
            copy_grid(g_tree, f_tree);

            project(-1.0, g_tree, *func);
            THEN("it integrates to the same value") {
                const double charge = f_tree.integrate();
                REQUIRE(g_tree.integrate() == Catch::Approx(charge));
            }
            THEN("the dot product with the original is equal to their squared norm") {
                const double norm = f_tree.getSquareNorm();
                REQUIRE(dot(g_tree, f_tree) == Catch::Approx(norm));
            }
        }
    }
    finalize(&mra);
    finalize(&func);
}

template <int D> void testProjectNarrowPeriodicGaussian() {
    const auto prec = 1.0e-4;

    auto period = std::array<double, D>{};
    period.fill(2.0); // Creating a world with period 2 in each direction
    auto periodic = true;

    GaussFunc<D> *func = nullptr;
    initialize<D>(&func);
    MultiResolutionAnalysis<D> *mra = nullptr;
    initialize<D>(&mra, periodic, period);

    // Periodify Gaussian
    auto periodic_func = func->periodify(period);

    FunctionTree<D> f_tree(*mra);
    build_grid<D>(f_tree, periodic_func);
    project<D>(prec, f_tree, periodic_func);
    REQUIRE(f_tree.integrate() == Catch::Approx(1.0));
}

template <int D> void testProjectWidePeriodicGaussian() {
    const auto prec = 1.0e-4;

    auto period = std::array<double, D>{};
    period.fill(2.0); // Creating a world with period 2 in each direction
    auto pos = Coord<D>{};
    pos.fill(1.0);

    auto alpha = 1.0;
    auto beta = std::pow(alpha / pi, static_cast<double>(D) / 2.0);
    auto func = GaussFunc<D>(alpha, beta, pos);
    auto periodic_func = func.periodify(period);

    MultiResolutionAnalysis<D> *mra = nullptr;
    initialize<D>(&mra, true, period);

    FunctionTree<D> f_tree(*mra);
    build_grid<D>(f_tree, periodic_func);
    project<D>(prec, f_tree, periodic_func);
    REQUIRE(f_tree.integrate() == Catch::Approx(1.0));
}

TEST_CASE("Crop FunctionTree", "[function_tree], [crop]") {
    const int D = 3;
    const auto prec_1 = 1.0e-3;
    const auto prec_21 = 1.0e-5;
    const auto prec_22 = 1.0e-2;
    Printer::init(0);

    GaussFunc<D> *func = nullptr;
    initialize(&func);
    MultiResolutionAnalysis<D> *mra = nullptr;
    initialize(&mra);

    FunctionTree<D> tree_1(*mra);
    project(prec_1, tree_1, *func);

    FunctionTree<D> tree_2(*mra);
    project(prec_21, tree_2, *func);

    const int nodes_1 = tree_1.getNNodes();
    const int nodes_21 = tree_2.getNNodes();
    REQUIRE(nodes_21 > nodes_1);

    tree_2.crop(prec_22);

    const int nodes_22 = tree_2.getNNodes();
    REQUIRE(nodes_22 < nodes_21);
}

TEST_CASE("Relative precision", "[projection], [crop]") {
    const int D = 3;
    const auto prec = 1.0e-6;
    BoundingBox<D> world(0, {-1, -1, -1}, {2, 2, 2});
    MultiResolutionAnalysis<D> mra(world, InterpolatingBasis(5));

    SECTION("projection of f and s*f gives the same grid and scaled coefficients") {
        // s is a power of two and nothing underflows: both runs do the same +, * and sqrt in the
        // same order, and no decision depends on the coefficient, so all values scale exactly
        const double s = std::ldexp(1.0, -40);
        GaussFunc<D> f(10.0, 1.0, {0.1, -0.2, 0.3});
        GaussFunc<D> sf(10.0, s, {0.1, -0.2, 0.3});
        FunctionTree<D> f_tree(mra);
        FunctionTree<D> sf_tree(mra);
        project(prec, f_tree, f);
        project(prec, sf_tree, sf);
        REQUIRE(sf_tree.getNNodes() == f_tree.getNNodes());
        REQUIRE(sf_tree.getNEndNodes() == f_tree.getNEndNodes());
        int n_diff = 0;
        for (int i = 0; i < f_tree.getNEndNodes(); i++) {
            const auto &f_node = f_tree.getEndMWNode(i);
            const auto &sf_node = sf_tree.getEndMWNode(i);
            if (sf_node.getNodeIndex() != f_node.getNodeIndex()) n_diff++;
            for (int j = 0; j < f_node.getNCoefs(); j++) {
                if (sf_node.getCoefs()[j] != s * f_node.getCoefs()[j]) n_diff++;
            }
        }
        REQUIRE(n_diff == 0);
    }

    SECTION("relative crop computes a missing tree norm") {
        GaussFunc<D> f(10.0, 1.0, {0.1, -0.2, 0.3});
        FunctionTree<D> tree_1(mra);
        FunctionTree<D> tree_2(mra);
        project(1.0e-9, tree_1, f);
        project(1.0e-9, tree_2, f);
        tree_2.clearSquareNorm();
        tree_1.crop(prec, 1.0, false);
        tree_2.crop(prec, 1.0, false);
        REQUIRE(tree_2.getNNodes() == tree_1.getNNodes());
    }
}

// Captures the Printer output at print level 10 and restores the previous state on destruction
struct PrinterCapture {
    PrinterCapture()
            : oldOut(Printer::out)
            , oldLevel(Printer::getPrintLevel()) {
        Printer::out = &buffer;
        Printer::setPrintLevel(10);
    }
    ~PrinterCapture() {
        Printer::out = oldOut;
        Printer::setPrintLevel(oldLevel);
    }
    std::string str() const { return buffer.str(); }

private:
    std::ostringstream buffer;
    std::ostream *oldOut;
    int oldLevel;
};

TEST_CASE("Refinement limited by max scale", "[projection]") {
    BoundingBox<1> world(0, {0}, {1});
    InterpolatingBasis basis(5);
    GaussFunc<1> g(1.0e4, std::pow(1.0e4 / mrcpp::pi, 0.5), {0.3});

    SECTION("max depth too small") {
        MultiResolutionAnalysis<1> mra(world, basis, 4);
        FunctionTree<1> tree(mra);
        PrinterCapture capture;
        project<1, double>(1.0e-6, tree, g);
        REQUIRE(capture.str().find("Refinement limited") != std::string::npos);
    }

    SECTION("max depth too small, grid from the analytic function") {
        MultiResolutionAnalysis<1> mra(world, basis, 4);
        FunctionTree<1> tree(mra);
        PrinterCapture capture;
        build_grid<1>(tree, g);
        REQUIRE(capture.str().find("Refinement limited") != std::string::npos);
    }

    SECTION("max depth too small, refining an existing grid") {
        MultiResolutionAnalysis<1> mra(world, basis, 4);
        FunctionTree<1> tree(mra);
        project<1, double>(1.0e-6, tree, g);
        PrinterCapture capture;
        refine_grid<1, double>(tree, 1.0e-6);
        REQUIRE(capture.str().find("Refinement limited") != std::string::npos);
    }

    SECTION("max depth sufficient") {
        MultiResolutionAnalysis<1> mra(world, basis, 12);
        FunctionTree<1> tree(mra);
        PrinterCapture capture;
        project<1, double>(1.0e-6, tree, g);
        REQUIRE(capture.str().find("Refinement limited") == std::string::npos);
    }
}

} // namespace projection
