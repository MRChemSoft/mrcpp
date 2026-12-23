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

#include "CompFunction.h"
#include "mpi_utils.h"
#include "trees/MultiResolutionAnalysis.h"
#include <map>
#include <vector>

// define a class for things that can be sent with MPI

using namespace Eigen;

using IntVector = Eigen::VectorXi;      ///< Vector of integers
using DoubleVector = Eigen::VectorXd;   ///< Vector of real numbers
using ComplexVector = Eigen::VectorXcd; ///< Vector of complex numbers

using IntMatrix = Eigen::MatrixXi;      ///< Matrix of integers
using DoubleMatrix = Eigen::MatrixXd;   ///< Matrix of real numbers
using ComplexMatrix = Eigen::MatrixXcd; ///< Matrix of complex numbers

namespace mrcpp {

/// @brief Global variables for the parallelization with OpenMP
namespace omp {
extern int n_threads; ///< Number of threads set by @ref mpi::initialize. Without MPI it is used by it
} // namespace omp

class Bank;
extern Bank dataBank; ///< The bank of this process, used by @ref BankAccount and @ref TaskManager

namespace mpi {

extern std::vector<int> bankmaster; ///< World ranks of all banks, starting with the highest one

/**
 * @brief Initialize MPI, divide the processes into workers and banks, and set the number of threads
 *
 * @details Must be called once at the beginning of the program, after the parameters @ref bank_size,
 * @ref bank_per_node, @ref omp_threads and @ref use_omp_num_threads have been set. `MPI_Init` is called here.
 *
 * The last @ref bank_size processes become banks, which store data for the others (@ref Bank). With more than one
 * process at least one bank and one worker are needed, otherwise the calculation is aborted. If there are more than two
 * banks, the one with the lowest rank does not store data, but distributes the tasks of the @ref TaskManager. All other
 * processes are workers and form the communicator @ref comm_wrk. The number of threads follows from
 * @ref use_omp_num_threads and @ref omp_threads.
 *
 * Without MPI the number of threads is set to @ref omp::n_threads and @ref bank_size to 0.
 *
 * @warning MPI is started without support for threads (`MPI_Init`): do not call MPI functions in parallel regions.
 *
 * @warning If functions are stored in banks, the default MRA (`SetdefaultMRA`) must be set before this call, since the
 * banks need it to receive functions.
 *
 * @warning Use @ref comm_wrk for collective calls afterwards, not `MPI_COMM_WORLD`: the banks do not take part in them.
 *
 * @warning For a bank this function does not return: it serves the workers until @ref finalize is called, and ends the
 * program then.
 */
void initialize();

/**
 * @brief Close all banks and finalize MPI
 *
 * @details Must be called by all workers at the end of the program. Does nothing without MPI.
 *
 * @warning The banks are closed as soon as the @ref grand_master calls this function. All workers must have finished
 * their communication with the banks before, see @ref barrier. All accounts, task managers and functions in shared
 * memory must be destroyed before.
 */
void finalize();

/**
 * @brief Wait until all ranks have called this function
 * @param comm Communicator of workers
 */
void barrier(MPI_Comm comm);

/// @return True for the worker with the world rank 0
bool grand_master();
/// @return True for the first worker of each group that shares memory
bool share_master();

/**
 * @brief Check whether a function belongs to this worker
 * @param j Index of the function, not negative
 *
 * @details The functions are distributed cyclically: function j belongs to the worker with @ref wrk_rank equal to j
 * modulo @ref wrk_size.
 *
 * @return True if it belongs to this worker
 */
bool my_func(int j);

/**
 * @brief Check whether a function belongs to this worker
 * @param[in] func Function, its index is given by @ref CompFunction::rank
 * @return True if it belongs to this worker
 */
bool my_func(const CompFunction<3> &func);

/**
 * @brief Check whether a function belongs to this worker
 * @param[in] func Pointer to the function, its index is given by @ref CompFunction::rank
 * @return True if it belongs to this worker
 */
bool my_func(CompFunction<3> *func);

// bool my_unique_orb(const Orbital &orb);

/**
 * @brief Delete the trees of all functions that do not belong to this worker
 * @param[in,out] Phi Vector of functions. The owner is given by @ref CompFunction::rank, not by the position
 *
 * @details Shallow copies of these functions lose their trees as well.
 */
void free_foreign(CompFunctionVector &Phi);

/**
 * @brief Send a function with all its components to another rank
 * @param[in] func Function to be sent
 * @param dst Rank of the receiver in @p comm
 * @param tag First tag of the messages with the trees, see @ref send_tree
 * @param comm Communicator, by default all workers
 *
 * @details The metadata are sent first, with the tag 0, and then the trees one after the other with @ref send_tree,
 * each with the first tag @p tag. The communication is blocking. The other rank must call @ref recv_function. Does
 * nothing without MPI.
 *
 * @warning The trees must not have generated nodes, see @ref FunctionTree::deleteGenerated.
 *
 * @warning The function waits for the other rank. Two ranks that exchange functions must not both send first.
 */
void send_function(const CompFunction<3> &func, int dst, int tag, MPI_Comm comm = mpi::comm_wrk);

/**
 * @brief Receive a function with all its components from another rank
 * @param[in,out] func Function to be overwritten, with the same type and number of components as the function that is
 * sent. A function with one component can also be received by an empty function
 * @param src Rank of the sender in @p comm
 * @param tag First tag of the messages with the trees, the same as in @ref send_function
 * @param comm Communicator, by default all workers
 *
 * @details All metadata are overwritten, including the index @ref CompFunction::rank, which determines to which worker
 * the function belongs, and the flag for shared memory. Does nothing without MPI.
 *
 * @warning Do not receive into a function in shared memory.
 */
void recv_function(CompFunction<3> &func, int src, int tag, MPI_Comm comm = mpi::comm_wrk);

/**
 * @brief Update a function in shared memory on all ranks after one of them has changed it
 * @param[in,out] func Function, nothing is done if it is not in shared memory
 * @param src Rank in @p comm that has changed the function, for @ref comm_share always 0
 * @param tag Tag of the messages, see @ref share_tree
 * @param comm Communicator of the ranks that share the memory, usually @ref comm_share
 *
 * @details The nodes of all components are updated with @ref share_tree. The metadata are not sent: the type and the
 * number of components must be the same on all ranks, and the trees must be allocated on all of them.
 *
 * @warning The trees must not have generated nodes, see @ref FunctionTree::deleteGenerated.
 *
 * @warning Collective: all ranks of the communicator must call it.
 */
void share_function(CompFunction<3> &func, int src, int tag, MPI_Comm comm);

/**
 * @brief Sum a function over all ranks, with the result on rank 0
 * @param prec Absolute precision for @ref CompFunction::crop, which is called after each addition, must not be 0
 * (negative: no cropping)
 * @param[in,out] func Function with one component, the contribution of this rank. On rank 0 replaced by the sum
 * @param comm Communicator
 *
 * @details The contributions are added on the union of the grids. They must all have the same type. If the function of
 * rank 0 is zero, its metadata are replaced as well.
 *
 * @warning The function must not be in shared memory.
 *
 * @warning The trees must not have generated nodes, see @ref FunctionTree::deleteGenerated.
 *
 * @warning Collective: all ranks of the communicator must call it. On the other ranks the function can contain a part
 * of the sum afterwards.
 */
void reduce_function(double prec, CompFunction<3> &func, MPI_Comm comm);

/**
 * @brief Send a function from rank 0 to all other ranks
 * @param[in,out] func Function, on all ranks except 0 overwritten as in @ref recv_function
 * @param comm Communicator
 *
 * @warning The trees must not have generated nodes, see @ref FunctionTree::deleteGenerated.
 *
 * @warning Collective: all ranks of the communicator must call it.
 */
void broadcast_function(CompFunction<3> &func, MPI_Comm comm);

/**
 * @brief Compute the union of the grids of all ranks, with the result on rank 0
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] tree Tree whose grid is the contribution of this rank, on rank 0 extended to the union
 * @param comm Communicator
 *
 * @details Only the nodes are sent. Their coefficients are not defined afterwards and must not be used.
 *
 * @warning The trees must not have generated nodes, see @ref FunctionTree::deleteGenerated.
 *
 * @warning Collective: all ranks of the communicator must call it. On the other ranks the grid can contain a part of
 * the union afterwards.
 */
template <typename T> void reduce_Tree_noCoeff(mrcpp::FunctionTree<3, T> &tree, MPI_Comm comm);

/**
 * @brief Compute the union of the grids of all functions, with the result on all workers
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] tree Tree whose grid is extended to the union. The coefficients must not be used afterwards
 * @param[in] Phi Functions, only those that belong to this worker are used (@ref my_func with the position in the
 * vector)
 * @param comm Communicator, must be @ref comm_wrk
 *
 * @details Without MPI the union of the grids of all functions is computed.
 *
 * @warning The trees must not have generated nodes, see @ref FunctionTree::deleteGenerated.
 *
 * @warning Collective: all workers must call it.
 */
template <typename T> void allreduce_Tree_noCoeff(mrcpp::FunctionTree<3, T> &tree, std::vector<FunctionTree<3, T>> &Phi, MPI_Comm comm);

/**
 * @brief Send the grid of a tree from rank 0 to all other ranks
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] tree Tree, on all ranks except 0 replaced by the nodes of rank 0. The coefficients are then not
 * defined and must not be used
 * @param comm Communicator
 *
 * @warning The trees must not have generated nodes, see @ref FunctionTree::deleteGenerated.
 *
 * @warning Collective: all ranks of the communicator must call it.
 */
template <typename T> void broadcast_Tree_noCoeff(mrcpp::FunctionTree<3, T> &tree, MPI_Comm comm);

/**
 * @brief Compute the union of the grids of all functions, with the result on all workers
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] tree Tree whose grid is extended to the union. The coefficients must not be used afterwards
 * @param[in] Phi Functions, only those that belong to this worker are used (@ref my_func with the position in the
 * vector)
 * @param comm Communicator, must be @ref comm_wrk
 *
 * @details Only the first component of each function is taken into account. Without MPI the union of the grids of all
 * functions is computed.
 *
 * @warning The trees must not have generated nodes, see @ref FunctionTree::deleteGenerated.
 *
 * @warning Collective: all workers must call it.
 */
template <typename T> void allreduce_Tree_noCoeff(mrcpp::FunctionTree<3, T> &tree, std::vector<CompFunction<3>> &Phi, MPI_Comm comm);

/**
 * @brief Sum a vector over all ranks, element by element
 * @param[in,out] vec Contribution of this rank, replaced by the sum. Must have the same size on all ranks
 * @param comm Communicator
 *
 * @warning Collective: all ranks of the communicator must call it.
 */
void allreduce_vector(IntVector &vec, MPI_Comm comm);

/**
 * @brief Sum a vector over all ranks, element by element
 * @param[in,out] vec Contribution of this rank, replaced by the sum. Must have the same size on all ranks
 * @param comm Communicator
 *
 * @warning Collective: all ranks of the communicator must call it.
 */
void allreduce_vector(DoubleVector &vec, MPI_Comm comm);

/**
 * @brief Sum a vector over all ranks, element by element
 * @param[in,out] vec Contribution of this rank, replaced by the sum. Must have the same size on all ranks
 * @param comm Communicator
 *
 * @warning Collective: all ranks of the communicator must call it.
 */
void allreduce_vector(ComplexVector &vec, MPI_Comm comm);

/**
 * @brief Sum a matrix over all ranks, element by element
 * @param[in,out] vec Contribution of this rank, replaced by the sum. Must have the same size on all ranks
 * @param comm Communicator
 *
 * @warning Collective: all ranks of the communicator must call it.
 */
void allreduce_matrix(IntMatrix &vec, MPI_Comm comm);

/**
 * @brief Sum a matrix over all ranks, element by element
 * @param[in,out] mat Contribution of this rank, replaced by the sum. Must have the same size on all ranks
 * @param comm Communicator
 *
 * @warning Collective: all ranks of the communicator must call it.
 */
void allreduce_matrix(DoubleMatrix &mat, MPI_Comm comm);

/**
 * @brief Sum a matrix over all ranks, element by element
 * @param[in,out] mat Contribution of this rank, replaced by the sum. Must have the same size on all ranks
 * @param comm Communicator
 *
 * @warning Collective: all ranks of the communicator must call it.
 */
void allreduce_matrix(ComplexMatrix &mat, MPI_Comm comm);

} // namespace mpi

} // namespace mrcpp
