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

#include "CrossCorrelation.h"
#include "ObjectCache.h"

#include <iostream>
#include <string>

namespace mrcpp {

/** @brief Declare X as a reference to the global @ref mrcpp::CrossCorrelationCache for type T (`Legendre` or `Interpol`) */
#define getCrossCorrelationCache(T, X) CrossCorrelationCache<T> &X = CrossCorrelationCache<T>::getInstance()

/**
 * @class CrossCorrelationCache
 * @tparam T Type of scaling basis (`Legendre` or `Interpol`)
 *
 * @brief Global cache of the cross-correlation coefficients for one type of scaling basis
 *
 * @details Holds one @ref CrossCorrelation for each polynomial order, which is also the id in the @ref ObjectCache. The
 * matrices are read from file when they are requested for the first time.
 *
 * They are needed when a convolution operator is constructed: the @ref CrossCorrelationCalculator combines them with the
 * scaling coefficients of the kernel, and the @ref TimeEvolution_CrossCorrelationCalculator copies them. The operators do
 * not use them after their construction. MRCPP accesses the cache with the macro @ref getCrossCorrelationCache.
 *
 * @warning If you use the cache in your own parallel code, request the matrices once before the parallel region.
 * Construct convolution operators outside parallel regions.
 */
template <int T> class CrossCorrelationCache final : public ObjectCache<CrossCorrelation> {
public:
    /// @return Reference to the global cache for this type, which is constructed in the first call
    static CrossCorrelationCache<T> &getInstance() {
        static CrossCorrelationCache<T> theCrossCorrelationCache;
        return theCrossCorrelationCache;
    }

    /**
     * @brief Read the matrices for a given order from file, unless they are already in the cache
     * @param order Polynomial order k
     *
     * @details The construction is protected by a lock, so that several threads do not construct the same object.
     */
    void load(int order) override;

    /**
     * @brief Get the cross-correlation coefficients for a given order, which are loaded if necessary
     * @param order Polynomial order k
     * @return Reference to the object, owned by the cache and valid until it is unloaded
     */
    CrossCorrelation &get(int order) override;

    /**
     * @brief Get the left matrix for a given order, which is loaded if necessary
     * @param order Polynomial order k
     * @return Reference to the matrix L (see @ref CrossCorrelation), valid until the object is unloaded
     */
    const Eigen::MatrixXd &getLMatrix(int order);

    /**
     * @brief Get the right matrix for a given order, which is loaded if necessary
     * @param order Polynomial order k
     * @return Reference to the matrix R (see @ref CrossCorrelation), valid until the object is unloaded
     */
    const Eigen::MatrixXd &getRMatrix(int order);

    int getType() const { return this->type; } ///< @return Type of scaling basis, equal to the template parameter

protected:
    int type;            ///< Type of scaling basis, equal to the template parameter
    std::string libPath; ///< Currently not used
private:
    CrossCorrelationCache(); ///< @brief Construct an empty cache
    CrossCorrelationCache(CrossCorrelationCache<T> const &ccc) = delete;
    CrossCorrelationCache<T> &operator=(CrossCorrelationCache<T> const &ccc) = delete;
};

} // namespace mrcpp
