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

#include "factory_functions.h"

#include "treebuilders/multiply.h"
#include "treebuilders/project.h"

using namespace mrcpp;

namespace function_tree {

template <int D> void testZeroFunction();
template <int D> void testGeneratedNodes();

SCENARIO("Zero FunctionTree", "[function_tree_zero], [function_tree], [trees]") {
    GIVEN("a default function in 1D") { testZeroFunction<1>(); }
    GIVEN("a default function in 2D") { testZeroFunction<2>(); }
    GIVEN("a default function in 3D") { testZeroFunction<3>(); }
}

template <int D> void testZeroFunction() {
    MultiResolutionAnalysis<D> *mra = nullptr;
    initialize(&mra);
    FunctionTree<D> tree(*mra);
    WHEN("the function is set to zero") {
        tree.setZero();
        THEN("its value in an arbitrary point is zero") {
            Coord<D> r;
            if (r.size() >= 1) r[0] = -0.20;
            if (r.size() >= 2) r[1] = 0.60;
            if (r.size() >= 3) r[2] = 0.76;
            REQUIRE(tree.evalf(r) == Catch::Approx(0.0));
        }
        THEN("its squared norm is zero") { REQUIRE(tree.getSquareNorm() == Catch::Approx(0.0)); }
        THEN("it integrates to zero") { REQUIRE(tree.integrate() == Catch::Approx(0.0)); }
        THEN("half of it integrates to zero") { REQUIRE(tree.integrateSide(0, true) == Catch::Approx(0.0)); }
        THEN("the dot product with itself is zero") { REQUIRE(dot(tree, tree) == Catch::Approx(0.0)); }
    }
    finalize(&mra);
}

SCENARIO("Generating FunctionTree nodes", "[function_tree_generating], [function_tree], [trees]") {
    GIVEN("a default function in 1D") { testGeneratedNodes<1>(); }
    GIVEN("a default function in 2D") { testGeneratedNodes<2>(); }
    GIVEN("a default function in 3D") { testGeneratedNodes<3>(); }
}

template <int D> void testGeneratedNodes() {
    unsigned int depth = 3;
    Coord<D> r;
    if (r.size() >= 1) r[0] = -0.3;
    if (r.size() >= 2) r[1] = 0.6;
    if (r.size() >= 3) r[2] = 1.9;

    MultiResolutionAnalysis<D> *mra = nullptr;
    initialize(&mra);

    FunctionTree<D> tree(*mra);
    tree.setZero();

    THEN("there are no GenNodes") { REQUIRE(tree.getNGenNodes() == 0); }

    WHEN("a non-existing node is fetched") {
        MWNode<D> &node = tree.getNode(r, depth);
        THEN("there will be allocated GenNodes") {
            REQUIRE(tree.getNGenNodes() > 0);

            AND_WHEN("the GenNodes are deleted") {
                tree.deleteGenerated();
                THEN("there will be no GenNodes") { REQUIRE(tree.getNGenNodes() == 0); }
            }
        }
        (void)&node; // Clean up the fetched node
    }
    finalize(&mra);
}

SCENARIO("Copying a FunctionTree that holds GenNodes", "[function_tree_copy_generated], [function_tree], [trees]") {
    MultiResolutionAnalysis<3> *mra = nullptr;
    initialize(&mra);
    GaussFunc<3> *func = nullptr;
    initialize(&func);
    FunctionTree<3> tree(*mra);
    project(1.0e-4, tree, *func);
    const int nNodes = tree.getNNodes();
    const int nEndNodes = tree.getNEndNodes();
    const double sqNorm = tree.getSquareNorm();
    tree.getNode(Coord<3>{-0.2, 0.5, 1.0}, tree.getDepth() + 2); // creates GenNodes below an end node
    REQUIRE(tree.getNGenNodes() > 0);

    THEN("the complex copy has the nodes of the tree, without the GenNodes") {
        std::unique_ptr<FunctionTree<3, ComplexDouble>> copy(tree.CopyTreeToComplex());
        REQUIRE(copy->getNNodes() == nNodes);
        REQUIRE(copy->getNEndNodes() == nEndNodes);
        REQUIRE(copy->getSquareNorm() == Catch::Approx(sqNorm));
        REQUIRE(tree.getNGenNodes() > 0);
    }
    THEN("the real copy has the nodes of the tree, without the GenNodes") {
        std::unique_ptr<FunctionTree<3>> copy(tree.CopyTreeToReal());
        REQUIRE(copy->getNNodes() == nNodes);
        REQUIRE(copy->getNEndNodes() == nEndNodes);
        REQUIRE(tree.getNGenNodes() > 0);
    }
    finalize(&func);
    finalize(&mra);
}

SCENARIO("Counting FunctionTree nodes above the root scale", "[function_tree_negative_depth], [function_tree], [trees]") {
    // periodic world with 2 root boxes per direction at scale 0: nodes above the roots can be generated
    BoundingBox<3> world(0, {-1, -1, -1}, {2, 2, 2}, {pi, pi, pi}, true);
    MultiResolutionAnalysis<3> mra(world, InterpolatingBasis(5));
    auto f = [](const Coord<3> &r) { return std::cos(r[0]) * std::cos(r[1]) * std::cos(r[2]); };
    FunctionTree<3> tree(mra);
    project<3, double>(1.0e-1, tree, f);
    tree.getNode(NodeIndex<3>(-2, {-1, -1, -1})); // root box 0: parents at depth -1 and -2
    tree.getNode(NodeIndex<3>(-1, {0, 0, 0}));    // root box 7: parent at depth -1
    // depth -1 first: an index error would read past the end at depth -2
    REQUIRE(tree.getNNodesAtDepth(-1) == 2);
    REQUIRE(tree.getNNodesAtDepth(-2) == 1);
    REQUIRE(tree.getNNodesAtDepth(-3) == 0);
    tree.deleteGeneratedParents();
    REQUIRE(tree.getNNegScales() == 0);
    REQUIRE(tree.getNNodesAtDepth(-1) == 0);
}

SCENARIO("Evaluating a FunctionTree at root-box boundaries", "[function_tree_box_boundary], [function_tree], [trees]") {
    // The box index (in MRA units) is checked first: a wrong box would make evalf return 0 or crash
    auto check = [](const BoundingBox<3> &world, const Coord<3> &r, int box, double (*f)(const Coord<3> &)) {
        MultiResolutionAnalysis<3> mra(world, InterpolatingBasis(3));
        FunctionTree<3> tree(mra);
        project<3, double>(1.0e-1, tree, f);
        const auto &sf = world.getScalingFactors();
        Coord<3> r_mra;
        for (int d = 0; d < 3; d++) r_mra[d] = r[d] / sf[d];
        REQUIRE(tree.getRootBox().getBoxIndex(r_mra) == box);
        REQUIRE(tree.evalf(r) == Catch::Approx(box < 0 ? 0.0 : f(r)).margin(1.0e-3));
    };
    auto linear = [](const Coord<3> &r) { return 2.0 + 0.1 * r[0] + 0.2 * r[1] + 0.3 * r[2]; };
    auto one_plus_y = [](const Coord<3> &r) { return 1.0 + r[1]; };
    const double below_zero = std::nextafter(0.0, -1.0);
    const double below_eight = std::nextafter(8.0, 0.0);

    GIVEN("a world [-8, 8]^3 with 2 root boxes per direction") {
        BoundingBox<3> world(-3, {-1, -1, -1}, {2, 2, 2});
        THEN("a point just below the inner boundary is in the lower box") {
            check(world, {0.2, below_zero, 0.1}, 5, linear);
        }
        THEN("a point just below the upper edge in x is in the last box") {
            check(world, {below_eight, -2.0, -2.0}, 1, linear);
        }
        THEN("a point just below the upper edge in z is in the last box") {
            check(world, {-2.0, -2.0, below_eight}, 4, linear);
        }
    }
    GIVEN("a world [0, 4.5]^3 with scaling factor 1.5 and 3 root boxes per direction") {
        BoundingBox<3> world(0, {0, 0, 0}, {3, 3, 3}, {1.5, 1.5, 1.5});
        THEN("a point in the last box is found") {
            check(world, {0.2, 3.03, 0.1}, 6, one_plus_y);
        }
        THEN("a point just below the upper edge is found") {
            check(world, {0.2, std::nextafter(4.5, 0.0), 0.1}, 6, one_plus_y);
        }
        THEN("a point outside the world gives 0") {
            check(world, {0.2, 5.25, 0.1}, -1, one_plus_y);
        }
    }
    GIVEN("a world [0, 1.5]^3 with scaling factor 0.5 and 3 root boxes per direction") {
        BoundingBox<3> world(0, {0, 0, 0}, {3, 3, 3}, {0.5, 0.5, 0.5});
        THEN("a point in the last box is found") {
            check(world, {0.1, 1.2, 0.1}, 6, one_plus_y);
        }
    }
    GIVEN("a world with scaling factor 0.1, corner -1 and 6 root boxes per direction") {
        // the world upper bound -0.1 + 6 * 0.1 rounds to 0.5000000000000001, so y = 0.5 passes outOfBounds but is the upper bound 5 in MRA units
        BoundingBox<3> world(0, {-1, -1, -1}, {6, 6, 6}, {0.1, 0.1, 0.1});
        THEN("a point on the upper bound gives 0") {
            check(world, {0.2, 0.5, 0.1}, -1, one_plus_y);
        }
    }
}

} // namespace function_tree
