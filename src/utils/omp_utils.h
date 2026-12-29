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

/** @brief Macro of Eigen: switches off its threads in a source file, if it is defined before the first header of Eigen */
#define EIGEN_DONT_PARALLELIZE

#ifdef MRCPP_HAS_OMP
#include <omp.h>
/** @brief Number of threads of OpenMP for a parallel region without `num_threads`, 1 without OpenMP */
#define mrcpp_get_max_threads() omp_get_max_threads()
/** @brief Number of threads for the parallel regions of MRCPP, see @ref mrcpp::set_max_threads. 1 without OpenMP */
#define mrcpp_get_num_threads() mrcpp::max_threads
/** @brief Number of the calling thread in the present parallel region, starting from 0. 0 without OpenMP */
#define mrcpp_get_thread_num() omp_get_thread_num()
/** @brief Number of threads in the present parallel region, 1 outside of parallel regions and without OpenMP */
#define mrcpp_get_current_num_threads() omp_get_num_threads()
/** @brief Initialize the member `omp_lock` of the present object, does nothing without OpenMP */
#define MRCPP_INIT_OMP_LOCK() omp_init_lock(&this->omp_lock)
/** @brief Destroy the member `omp_lock` of the present object, does nothing without OpenMP */
#define MRCPP_DESTROY_OMP_LOCK() omp_destroy_lock(&this->omp_lock)
/** @brief Wait until the lock `omp_lock` of the present object is free, and set it. Does nothing without OpenMP.
 * A thread must not set a lock that it already holds */
#define MRCPP_SET_OMP_LOCK() omp_set_lock(&this->omp_lock)
/** @brief Release the lock `omp_lock` of the present object, does nothing without OpenMP */
#define MRCPP_UNSET_OMP_LOCK() omp_unset_lock(&this->omp_lock)
/** @brief Set the lock `omp_lock` of the present object if it is free, without waiting. Nonzero if successful. No value
 * without OpenMP */
#define MRCPP_TEST_OMP_LOCK() omp_test_lock(&this->omp_lock)
#else
/** @brief Number of threads of OpenMP for a parallel region without `num_threads`, 1 without OpenMP */
#define mrcpp_get_max_threads() 1
/** @brief Number of threads for the parallel regions of MRCPP, see @ref mrcpp::set_max_threads. 1 without OpenMP */
#define mrcpp_get_num_threads() 1
/** @brief Number of threads in the present parallel region, 1 outside of parallel regions and without OpenMP */
#define mrcpp_get_current_num_threads() 1
/** @brief Number of the calling thread in the present parallel region, starting from 0. 0 without OpenMP */
#define mrcpp_get_thread_num() 0
/** @brief Initialize the member `omp_lock` of the present object, does nothing without OpenMP */
#define MRCPP_INIT_OMP_LOCK()
/** @brief Destroy the member `omp_lock` of the present object, does nothing without OpenMP */
#define MRCPP_DESTROY_OMP_LOCK()
/** @brief Wait until the lock `omp_lock` of the present object is free, and set it. Does nothing without OpenMP.
 * A thread must not set a lock that it already holds */
#define MRCPP_SET_OMP_LOCK()
/** @brief Release the lock `omp_lock` of the present object, does nothing without OpenMP */
#define MRCPP_UNSET_OMP_LOCK()
/** @brief Set the lock `omp_lock` of the present object if it is free, without waiting. Nonzero if successful. No value
 * without OpenMP */
#define MRCPP_TEST_OMP_LOCK()
#endif

namespace mrcpp {
/**
 * @brief Number of threads for the parallel regions of MRCPP, at the start the default of OpenMP
 *
 * @details Change it only with @ref set_max_threads.
 */
extern int max_threads;

/**
 * @brief Set the number of threads for the parallel regions of MRCPP
 * @param threads Number of threads, values below 1 are replaced by 1
 *
 * @details The default of OpenMP is changed as well (`omp_set_num_threads`), and with it the number of threads in other
 * parallel regions of the program. No effect without OpenMP.
 *
 * @warning Call it outside of parallel regions, and after `mpi::initialize`, which sets the number of threads itself.
 */
void set_max_threads(int threads);
} // namespace mrcpp
