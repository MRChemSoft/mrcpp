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

#include "MWFilter.h"
#include "ObjectCache.h"

#include <iostream>
#include <string>

namespace mrcpp {

/** @brief Declare X as a reference to the global @ref mrcpp::FilterCache for type T (`Legendre` or `Interpol`) */
#define getFilterCache(T, X) FilterCache<T> &X = FilterCache<T>::getInstance()
/** @brief Declare X as a reference to the global @ref mrcpp::FilterCache for the Legendre basis */
#define getLegendreFilterCache(X) FilterCache<Legendre> &X = FilterCache<Legendre>::getInstance()
/** @brief Declare X as a reference to the global @ref mrcpp::FilterCache for the interpolating basis */
#define getInterpolatingFilterCache(X) FilterCache<Interpol> &X = FilterCache<Interpol>::getInstance()

/**
 * @class BaseFilterCache
 *
 * @brief Abstract base class for the filter caches of all types
 *
 * @details The type of the scaling basis is a template parameter of @ref FilterCache. This class makes it possible to
 * use a filter cache without reference to the type.
 */
class BaseFilterCache : public ObjectCache<MWFilter> {
public:
    void load(int order) override = 0;                             ///< @brief Load a filter, see @ref FilterCache::load
    MWFilter &get(int order) override = 0;                         ///< @return Reference to the filter, see @ref FilterCache::get
    virtual const Eigen::MatrixXd &getFilterMatrix(int order) = 0; ///< @return Full matrix, see @ref FilterCache::getFilterMatrix
};

/**
 * @class FilterCache
 * @tparam T Type of scaling basis (`Legendre` or `Interpol`)
 *
 * @brief Global cache of the multiwavelet filters for one type of scaling basis
 *
 * @details Holds one @ref MWFilter for each polynomial order, which is also the id in the @ref ObjectCache. The filters
 * are read from file when they are requested for the first time.
 *
 * The constructor of a @ref MultiResolutionAnalysis loads the filter that belongs to its scaling basis, and keeps a
 * pointer to it. All trees of this MRA use the filter through this pointer, so it must not be unloaded while the MRA is
 * in use. The cache is accessed with the macro @ref getFilterCache, or the ones for a given type.
 *
 * @warning Filters must be loaded before several threads use the cache. Do not request new ones while other threads
 * use it.
 */
template <int T> class FilterCache final : public BaseFilterCache {
public:
    /// @return Reference to the global cache for this type, which is constructed in the first call
    static FilterCache &getInstance() {
        static FilterCache theFilterCache;
        return theFilterCache;
    }

    /**
     * @brief Read the filter for a given order from file, unless it is already in the cache
     * @param order Polynomial order k
     *
     * @details The construction is protected by a lock, so that several threads do not construct the same filter.
     */
    void load(int order) override;

    /**
     * @brief Get the filter for a given order, which is loaded if necessary
     * @param order Polynomial order k
     * @return Reference to the filter, owned by the cache and valid until the filter is unloaded
     */
    MWFilter &get(int order) override;

    /**
     * @brief Get the full matrix of the filter for a given order, which is loaded if necessary
     * @param order Polynomial order k
     * @return Reference to the matrix, see @ref MWFilter::getFilter
     */
    const Eigen::MatrixXd &getFilterMatrix(int order) override;

protected:
    int type; ///< Type of scaling basis, equal to the template parameter

private:
    FilterCache(); ///< @brief Construct an empty cache
    FilterCache(FilterCache<T> const &fc) = delete;
    FilterCache &operator=(FilterCache<T> const &fc) = delete;
};

} // namespace mrcpp
