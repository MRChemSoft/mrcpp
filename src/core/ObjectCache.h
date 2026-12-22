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

#include <vector>

#include "MRCPP/macros.h"
#include "utils/omp_utils.h"

namespace mrcpp {

/** @brief Declare X as a reference to the global @ref mrcpp::ObjectCache for objects of type T */
#define getObjectCache(T, X) ObjectCache<T> &X = ObjectCache<T>::getInstance();

/**
 * @class ObjectCache
 * @tparam T Type of the objects
 *
 * @brief Base class for the global caches of objects that are expensive to construct
 *
 * @details The objects are identified by a non-negative integer, their id, which is the order of the filter, polynomial
 * or quadrature rule. The cache stores them in a table with the id as index, and owns them until they are unloaded or
 * the program ends.
 *
 * The derived classes @ref FilterCache, @ref CrossCorrelationCache, @ref QuadratureCache and @ref ScalingCache know how to
 * construct their objects. They override @ref load and @ref get, so that an object is constructed when it is requested
 * for the first time. Each of them has its own global instance, which is not the one of this class. The caches are not
 * shared between MPI processes, each process loads its own objects.
 *
 * This class can also be used directly, if the caller constructs the objects and passes them to the cache. This is how
 * the constructor of @ref LegendrePoly stores the polynomials of lower degree.
 *
 * @warning The functions of this class do not take the lock. In the derived classes only the construction is protected,
 * while @ref get and @ref hasId read the table without the lock. Objects must therefore be loaded before several threads
 * use the cache, and must not be unloaded or cleared while they are in use.
 */
template <class T> class ObjectCache {
public:
    static ObjectCache<T> &getInstance(); ///< @return Reference to the global cache, which is constructed in the first call
    virtual void clear();                 ///< @brief Delete all objects in the cache, all references to them become invalid

    /**
     * @brief Construct an object, unless it is already in the cache
     * @param id Id of the object
     *
     * @details Must be overridden by the derived classes. In this class it only prints a message.
     */
    virtual void load(int id);

    /**
     * @brief Add an object to the cache, unless there is already one with the same id
     * @param id Id of the object
     * @param[in] new_o Pointer to the object, which must have been created with `new`
     * @param memory Size of the object in bytes, only used for the statistics
     *
     * @details The cache takes the ownership if the object is added. If the id is already in use nothing happens, and
     * the caller still owns the object. Check with @ref hasId first.
     */
    void load(int id, T *new_o, int memory);

    /**
     * @brief Delete an object, all references to it become invalid
     * @param id Id of the object, which must be in the cache
     */
    virtual void unload(int id);

    /**
     * @brief Get an object
     * @param id Id of the object, which must be in the cache
     * @return Reference to the object, valid until it is unloaded
     *
     * @warning If the object is not in the cache an error is printed, but the returned reference is invalid.
     */
    virtual T &get(int id);

    bool hasId(int id); ///< @return True if there is an object with this id

    int getNObjs() { return this->objs.size(); }   ///< @return Size of the table, including the entries without object
    int getMem() { return this->memLoaded; }       ///< @return Size of all objects in bytes, as given when they were added
    int getMem(int id) { return this->mem[id]; }   ///< @return Size of the object with this id, which must be in the cache

protected:
    /// @brief Construct an empty cache
    ObjectCache() {
        this->objs.push_back(nullptr);
        this->mem.push_back(0);
        MRCPP_INIT_OMP_LOCK();
    }

    /// @brief Destructor, deletes all objects
    virtual ~ObjectCache() {
        MRCPP_SET_OMP_LOCK();
        clear();
        MRCPP_UNSET_OMP_LOCK();
        MRCPP_DESTROY_OMP_LOCK();
    }
    ObjectCache(ObjectCache<T> const &oc) = delete;
    ObjectCache<T> &operator=(ObjectCache<T> const &oc) = delete;
#ifdef MRCPP_HAS_OMP
    omp_lock_t omp_lock; ///< Lock for the construction of new objects, used by the derived classes
#endif
private:
    int highWaterMark{0};  ///< Largest id that has been added so far
    int memLoaded{0};      ///< Size of all objects in bytes
    std::vector<T *> objs; ///< Pointers to the objects, `nullptr` for entries without object
    std::vector<int> mem;  ///< Size of each object in bytes
};

} // namespace mrcpp
