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

#include "GaussQuadrature.h"
#include "ObjectCache.h"

namespace mrcpp {

/** @brief Declare X as a reference to the global @ref mrcpp::QuadratureCache */
#define getQuadratureCache(X) QuadratureCache &X = QuadratureCache::getInstance()

/**
 * @class QuadratureCache
 *
 * @brief Global cache of Gauss-Legendre quadrature rules
 *
 * @details Holds one @ref GaussQuadrature for each number of quadrature points, which is also the id in the
 * @ref ObjectCache. The rules are constructed when they are requested for the first time, by default on [0,1] with a
 * single interval, as needed for the scaling basis. This avoids repeating the Newton iterations for the points.
 *
 * The points are used to evaluate functions on the nodes (@ref MWNode::getPrimitiveQuadPts), the weights for integrals
 * and for the transformations of the scaling bases. The cache is accessed with the macro @ref getQuadratureCache.
 *
 * @note The constructors of the scaling bases load the rule that belongs to their order, which is the one that the
 * nodes and operators request.
 *
 * @warning Rules must be loaded before several threads use the cache. Do not request new rules, construct a scaling
 * basis, or change bounds or intervals while other threads use it.
 *
 * @warning The scaling bases and trees need the default bounds and intervals. Construct a separate
 * @ref GaussQuadrature for other ones.
 */
class QuadratureCache final : public ObjectCache<GaussQuadrature> {
public:
    /// @return Reference to the global cache, which is constructed in the first call
    static QuadratureCache &getInstance() {
        static QuadratureCache theQuadratureCache;
        return theQuadratureCache;
    }

    /**
     * @brief Construct the rule for a given number of quadrature points, unless it is already in the cache
     * @param order Number of quadrature points (per interval)
     *
     * @details The construction is protected by a lock, so that several threads do not construct the same rule.
     */
    void load(int order);

    /**
     * @brief Get the rule for a given number of quadrature points, which is loaded if necessary
     * @param order Number of quadrature points (per interval)
     * @return Reference to the rule, owned by the cache and valid until the rule is unloaded
     */
    GaussQuadrature &get(int order);

    const Eigen::VectorXd &getRoots(int i) { return get(i).getRoots(); }     ///< @return Quadrature points of the rule with @p i points
    const Eigen::VectorXd &getWeights(int i) { return get(i).getWeights(); } ///< @return Weights of the rule with @p i points

    /**
     * @brief Set the number of intervals of the rules that are in the cache
     * @param i New number of intervals, at least 1
     *
     * @details The rules are changed in place, including those obtained earlier by reference.
     *
     * @note Currently not used.
     */
    void setIntervals(int i);

    /**
     * @brief Change the bounds of all rules, those in the cache and those loaded later
     * @param a New lower bound
     * @param b New upper bound, must be larger than @p a (otherwise an error is printed)
     *
     * @details The rules in the cache are changed in place, including those obtained earlier by reference.
     *
     * @note Currently not used.
     */
    void setBounds(double a, double b);

    int getIntervals() const { return this->intervals; } ///< @return Number of intervals for rules that are loaded from now on
    double getUpperBound() const { return this->B; }     ///< @return Upper bound of the rules
    double getLowerBound() const { return this->A; }     ///< @return Lower bound of the rules

private:
    double A;      ///< Lower bound of the rules
    double B;      ///< Upper bound of the rules
    int intervals; ///< Number of intervals for rules that are loaded from now on

    QuadratureCache();  ///< @brief Construct an empty cache for rules on [0,1] with a single interval
    ~QuadratureCache(); ///< @brief Destructor, the rules are deleted by the base class

    QuadratureCache(QuadratureCache const &qc) = delete;
    QuadratureCache &operator=(QuadratureCache const &qc) = delete;
};

} // namespace mrcpp
