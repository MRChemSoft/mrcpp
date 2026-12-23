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

#pragma once

#include <Eigen/Core>
#include <iostream>
#include <vector>

#include "MRCPP/constants.h"
#include "MRCPP/mrcpp_declarations.h"
#include "MRCPP/utils/math_utils.h"
#include "trees/NodeIndex.h"

namespace mrcpp {

/**
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Value type returned by the function (e.g. `double`,
 *           complex types, etc.).
 *
 * @brief Abstract base class for functions evaluable in the multiwavelet basis.
 *
 * The class provides **optional bounding boxes** and related helpers, while
 * deferring the actual evaluation to @ref evalf implemented by derived types.
 * Typical implementations include analytic functors, Gaussian(-like)
 * functions/expansions, polynomials and function trees.
 *
 * A function may be marked **bounded** on a Cartesian product of *half-open*
 * intervals \f$ \prod_d [A_d, B_d) \f$. The half-open convention prevents double
 * counting on shared cell faces and is used by @ref outOfBounds. If a function is
 * **unbounded**, its bounds pointers are `nullptr` and no point is out of bounds.
 */
template <int D, typename T> class RepresentableFunction {
public:
    /**
     * @name Construction & assignment
     * @{
     */

    /**
     * @brief Construct with optional bounds.
     *
     * If either `a` or `b` is `nullptr`, the function is created unbounded.
     * Otherwise, `A[d]=a[d]` and `B[d]=b[d]` are deep-copied and the function
     * becomes bounded. An error is printed if `a[d] > b[d]` in any dimension.
     *
     * @param a Lower bounds array of length `D` or `nullptr`.
     * @param b Upper bounds array of length `D` or `nullptr`.
     */
    RepresentableFunction(const double *a = nullptr, const double *b = nullptr);

    /// Convenience constructor from `std::vector` bounds.
    RepresentableFunction(const std::vector<double> &a, const std::vector<double> &b)
            : RepresentableFunction(a.data(), b.data()) {}

    /**
     * @brief Constructs a new function with same bounds as the input function.
     *
     * Detects if the function is bounded, if so, deep-copies the bounds.
     * If not then the new function is also unbounded.
     */
    RepresentableFunction(const RepresentableFunction<D, T> &func);

    /**
     * @brief Copies function, not bounds. Use copy constructor if you want an identical function
     *
     * The base implementation **does not** copy bounds and simply returns `*this`.
     * Derived classes may extend this behavior to copy additional state.
     */
    RepresentableFunction<D, T> &operator=(const RepresentableFunction<D, T> &func);

    /// Virtual destructor releases bound storage if allocated.
    virtual ~RepresentableFunction();
    /** @} */

    /**
     * @brief Evaluate the function at a given point.
     * @param r Cartesian coordinate (length-`D`).
     * @returns The function value at `r`.
     *
     * Derived classes should usually check @ref outOfBounds before performing
     * expensive work and return a zero value outside the active domain.
     *
     * @note Called by several threads at the same time, e.g. in @ref project. It must not change
     * shared data without a lock.
     */
    virtual T evalf(const Coord<D> &r) const = 0;

    /**
     * @name Bounds management
     * @{
     */

    /**
     * @brief Set (or overwrite) bounds.
     *
     * Stores deep copies of `a` and `b` (length `D`), also if the function is already
     * bounded. An error is printed if `a[d] > b[d]` in any dimension.
     *
     * @warning Neither `a` nor `b` may be `nullptr`.
     */
    void setBounds(const double *a, const double *b);

    /**
     * @brief Clear bounds and mark the function unbounded.
     *
     * After this call, @ref isBounded returns `false` and @ref outOfBounds
     * will always return `false`.
     * 
     * @warning This function is not implemented yet
     */
    void clearBounds();

    /// @returns `true` if the function has active bounds, `false` otherwise.
    bool isBounded() const { return this->bounded; }

    /**
     * @brief Test whether a point lies outside the active bounds.
     *
     * Implements the **half-open** check for each coordinate:
     * `r[d] < A[d] || r[d] >= B[d]`. If the function is unbounded,
     * this always returns `false`.
     */
    bool outOfBounds(const Coord<D> &r) const;

    /// @returns Lower bound in dimension `d` (requires @ref isBounded).
    double getLowerBound(int d) const { return this->A[d]; }
    /// @returns Upper bound in dimension `d` (requires @ref isBounded).
    double getUpperBound(int d) const { return this->B[d]; }

    /// @returns Pointer to the lower bounds array (length `D`) or `nullptr` if unbounded.
    const double *getLowerBounds() const { return this->A; }
    /// @returns Pointer to the upper bounds array (length `D`) or `nullptr` if unbounded.
    const double *getUpperBounds() const { return this->B; }
    /** @} */

    /// @note Calls the protected functions `isVisibleAtScale` and `isZeroOnInterval`.
    friend class AnalyticAdaptor<D, T>;

protected:
    /** @name Internal state
     *  @{
     */
    bool bounded; ///< `true` if the function is currently bounded.
    double *A;    ///< Lower bounds (owned; `nullptr` if unbounded).
    double *B;    ///< Upper bounds (owned; `nullptr` if unbounded).
    /** @} */

    /**
     * @brief Optional visibility hint used when a grid is built from the function (@ref AnalyticAdaptor).
     * @param scale Scale of the node
     * @param nQuadPts Number of quadrature points of the node in each direction
     * @returns `true` when nodes at the given scale are fine enough to see the function, so that they need no
     *          further refinement. The base implementation always returns `true`.
     */
    virtual bool isVisibleAtScale(int scale, int nQuadPts) const {
        (void)scale;
        (void)nQuadPts;
        return true;
    }

    /**
     * @brief Optional fast zero-test on an interval (per dimension).
     * @param a Lower bounds of the interval (length `D`)
     * @param b Upper bounds of the interval (length `D`)
     * @returns `true` if the function can be treated as zero on `[a,b]` (component-wise). The base implementation
     *          always returns `false`.
     */
    virtual bool isZeroOnInterval(const double *a, const double *b) const {
        (void)a;
        (void)b;
        return false;
    }
};

/**
 * @brief Matrix-valued evaluation interface.
 *
 * A companion interface that asks an object to produce a **batch evaluation**
 * over all quadrature points associated with a tree node. It is used by
 * @ref FunctionTree::integrateEndNodes.
 */
class RepresentableFunction_M {
public:
    RepresentableFunction_M() {} ///< @brief Default constructor, does nothing

    /**
     * @brief Evaluate at all points described by a node index.
     * @param nIdx Node index (scale and translation), typically defines the
     *             evaluation grid/points.
     * @returns A matrix with one column per quadrature point. @ref FunctionTree::integrateEndNodes needs the points
     *          of all children of the node, child by child, and the function values in the first row.
     */
    virtual Eigen::MatrixXd evalf(mrcpp::NodeIndex<3> nIdx) const = 0;
};

} // namespace mrcpp
