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

#include <algorithm>
#include <array>
#include <iostream>
#include <sstream>

namespace mrcpp {
/// @brief Small helper functions for files, memory usage and arrays
namespace details {
/**
 * @brief Check if a directory exists
 * @param path Path of the directory
 * @return True if the path exists and is a directory. Aborts if this cannot be tested, e.g. because of missing
 * permissions
 */
bool directory_exists(std::string path);

/**
 * @brief Find the directory with the files for filters, cross-correlation and derivative operators
 *
 * @details The first existing directory of these three is taken: the value of the environment variable `MWFILTERS_DIR`,
 * the directory in the source tree of MRCPP, and the directory of the installation. Aborts if none exists.
 *
 * @return Path of the directory
 */
std::string find_filters();

/**
 * @brief Get the memory used by this process
 *
 * @details Reads the size of the data and stack segments from `/proc/self/statm`.
 *
 * @return Memory in kB, or -1 if this file does not exist (systems other than Linux)
 */
int get_memory_usage();

/**
 * @brief Check if all elements of an array are equal
 * @tparam D Number of elements
 * @param[in] exponent Array
 * @return True if all elements are exactly equal to the first one
 */
template <int D> bool are_all_equal(const std::array<double, D> &exponent);

/**
 * @brief Check if at least one element of an array has a given value
 * @tparam T Type of the elements
 * @tparam D Number of elements
 * @param[in] col Array
 * @param eq Value to look for
 * @return True if at least one element is equal to the value
 */
template <typename T, size_t D> bool are_any(const std::array<T, D> &col, const T eq) {
    return std::any_of(col.cbegin(), col.cend(), [eq](const T &el) { return el == eq; });
};

/**
 * @brief Copy a C array into a std::array
 * @tparam T Type of the elements
 * @tparam D Number of elements
 * @param[in] arr Pointer to the first of at least D elements
 * @return Array with a copy of the first D elements
 */
template <typename T, int D> std::array<T, D> convert_to_std_array(T *arr);

/**
 * @brief Write all elements of a container into a string
 * @tparam T Type of the container
 * @param[in] coll Container
 * @return String of the form `[a, b, c]`
 */
template <typename T> auto stream_collection(const T &coll) -> std::string {
    std::ostringstream os;
    bool first = true;
    os << "[";
    for (auto elem : coll) {
        if (!first) os << ", ";
        os << elem;
        first = false;
    }
    os << "]";
    return os.str();
}
} // namespace details

/**
 * @brief Print an array in the form `[a, b, c]`
 * @tparam T Type of the elements
 * @tparam D Number of elements
 * @param[in,out] os Output stream
 * @param[in] coll Array
 * @return The output stream
 */
template <typename T, size_t D> auto operator<<(std::ostream &os, const std::array<T, D> &coll) -> std::ostream & {
    return (os << details::stream_collection(coll));
}
} // namespace mrcpp
