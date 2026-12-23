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

#ifdef MRCPP_HAS_MPI
#include <mpi.h>
#else
using MPI_Comm = int;    ///< Replacement for the MPI type in builds without MPI
using MPI_Win = int;     ///< Replacement for the MPI type in builds without MPI
using MPI_Request = int; ///< Replacement for the MPI type in builds without MPI
#endif

namespace mrcpp {
using mpi_comm = MPI_Comm;       ///< Communicator, an integer without MPI
using mpi_win = MPI_Win;         ///< Window for shared memory, an integer without MPI
using mpi_request = MPI_Request; ///< Handle of a nonblocking operation, an integer without MPI
/**
 * @brief Functions and global variables for the parallelization with MPI
 *
 * @details Without MPI the communication functions do nothing, if not stated otherwise.
 */
namespace mpi {
/// @brief Flag for the host program: prefer results that do not depend on the number of ranks. Not used by MRCPP itself
extern bool numerically_exact;
extern int shared_memory_size; ///< Size in MB of each memory block for a shared @ref CompFunction

extern int world_rank;    ///< Rank of this process in `MPI_COMM_WORLD`
extern int world_size;    ///< Total number of processes, workers and banks
extern int wrk_rank;      ///< Rank of this process in @ref comm_wrk
extern int wrk_size;      ///< Number of workers
extern int share_rank;    ///< Rank of this process in @ref comm_share
extern int share_size;    ///< Number of workers that share memory with this process, including itself
extern int sh_group_rank; ///< Rank of this process in @ref comm_sh_group
extern int is_bank;       ///< 1 for a bank, 0 for a worker
extern int is_bankclient; ///< 1 for a worker, 0 for a bank

/**
 * @brief Number of banks for data, 0 by default
 *
 * @details Before @ref initialize it must be set to the total number of banks (negative: automatic, see
 * @ref bank_per_node). Afterwards it does not include the task manager, if this is a separate bank.
 */
extern int bank_size;

/**
 * @brief Parameter for the automatic number of banks
 *
 * @details To be set before @ref initialize, only used if @ref bank_size is negative. If this value is negative as
 * well, a third of all processes are banks, at least one.
 */
extern int bank_per_node;

/**
 * @brief Number of threads of each process
 *
 * @details To be set before @ref initialize (zero or negative: automatic). See also @ref use_omp_num_threads.
 */
extern int omp_threads;

/**
 * @brief Whether the number of threads follows from `OMP_NUM_THREADS`
 *
 * @details To be set before @ref initialize. Nonzero (default): the total number of threads on a compute node is
 * `OMP_NUM_THREADS` times the number of processes there. One is reserved for each bank, and the workers share the rest.
 * Zero: the number of threads follows from @ref omp_threads or the number of cores.
 */
extern int use_omp_num_threads;

extern int tot_bank_size; ///< Total number of banks, including the task manager
extern int max_tag;       ///< Half of the largest message tag that MPI allows
extern int task_bank;     ///< World rank of the bank that is the task manager, -1 without banks

extern MPI_Comm comm_wrk;      ///< Communicator of all workers
extern MPI_Comm comm_share;    ///< Communicator of the workers on the same compute node, which can share memory
extern MPI_Comm comm_sh_group; ///< Communicator of the workers with the same @ref share_rank, one from each group
extern MPI_Comm comm_bank;     ///< Communicator for messages to and from the banks, not for collective calls

} // namespace mpi
} // namespace mrcpp

namespace mrcpp {

/**
 * @class SharedMemory
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Block of memory that is shared by the MPI ranks on a compute node
 *
 * @details The coefficients of a @ref FunctionTree are stored in shared memory if a pointer to an object of this class
 * is given to its constructor. The memory is then needed only once for all ranks. The nodes of the tree are not shared:
 * each rank has its own copy, which is updated by @ref share_tree.
 *
 * The size of the block is fixed. The coefficients are placed one chunk after the other (@ref NodeAllocator), and the
 * calculation is aborted if the block is too small.
 *
 * Without MPI no memory is allocated and all pointers are null, so no tree can use the object.
 *
 * @note The object must exist as long as the tree. The tree does not delete it, except in
 * @ref NodeAllocator::deallocAllCoeff.
 *
 * @warning Only one rank may change the tree at a time. The other ranks can read it after @ref share_tree has been
 * called, and must have finished before it is changed again (@ref mpi::barrier). For
 * @ref FunctionTree::crop it must be rank 0.
 *
 * @warning Use a separate block for each tree.
 */
template <typename T> class SharedMemory {
public:
    /**
     * @brief Allocate a block of shared memory
     * @param comm Communicator, all ranks must be on the same compute node
     * @param sh_size Size of the block in MB, only the value of rank 0 is used
     *
     * @warning Collective: all ranks of the communicator must call it.
     */
    SharedMemory(mrcpp::mpi_comm comm, int sh_size);
    SharedMemory(const SharedMemory &mem) = delete;
    SharedMemory<T> &operator=(const SharedMemory<T> &mem) = delete;

    /**
     * @brief Free the shared memory block
     *
     * @warning Collective: all ranks of the communicator must delete their object, before `MPI_Finalize` is called. No tree
     * may use the block any more.
     */
    ~SharedMemory();

    /**
     * @brief Mark the whole block as unused
     *
     * @details Only the pointer @ref sh_end_ptr of this rank is changed. The content of the memory stays, but will be
     * overwritten by the next tree that is allocated here.
     */
    void clear();

    T *sh_start_ptr;       ///< Start of the block, address in the memory of this rank
    T *sh_end_ptr;         ///< End of the used part, separately stored by each rank
    T *sh_max_ptr;         ///< End of the block
    mrcpp::mpi_win sh_win; ///< MPI window of the block
    int rank;              ///< Rank of this process in the communicator
};

template <int D, typename T> class FunctionTree;

/**
 * @brief Send a tree to another rank
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in] tree Tree to be sent
 * @param dst Rank of the receiver in @p comm
 * @param tag First tag of the messages
 * @param comm Communicator
 * @param nChunks Number of memory chunks to be sent, at least those in use (negative: all chunks in use, the number is
 * sent to the receiver first)
 * @param coeff True: send nodes and coefficients, false: send only the nodes
 *
 * @details The tree is sent with blocking communication, in chunks of its @ref NodeAllocator. The other rank must call
 * @ref recv_tree with the same values of @p tag, @p nChunks and @p coeff. Does nothing without MPI.
 *
 * @note Several tags are used: @p tag for the number of chunks, the following ones for the nodes, and those from
 * @p tag + 1001 on for the coefficients. Simultaneous messages between the same ranks need other tags.
 *
 * @warning The tree must not have generated nodes, see @ref FunctionTree::deleteGenerated.
 *
 * @warning The function waits for the other rank. Two ranks that exchange trees must not both send first.
 */
template <int D, typename T> void send_tree(FunctionTree<D, T> &tree, int dst, int tag, mrcpp::mpi_comm comm, int nChunks = -1, bool coeff = true);

/**
 * @brief Receive a tree from another rank
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] tree Tree to be overwritten, must have the same @ref MultiResolutionAnalysis as the tree that is sent
 * @param src Rank of the sender in @p comm
 * @param tag First tag of the messages, see @ref send_tree
 * @param comm Communicator
 * @param nChunks Number of memory chunks to be received (negative: get the number from the sender)
 * @param coeff True: receive nodes and coefficients, false: receive only the nodes
 *
 * @details All present nodes are deleted. The nodes are received with blocking communication, and all pointers between
 * them are set for the local memory (@ref NodeAllocator::reassemble). Does nothing without MPI.
 */
template <int D, typename T> void recv_tree(FunctionTree<D, T> &tree, int src, int tag, mrcpp::mpi_comm comm, int nChunks = -1, bool coeff = true);

/**
 * @brief Update a tree in shared memory on all ranks after one of them has changed it
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] tree Tree in shared memory, constructed on each rank with its object for the same block
 * @param src Rank in @p comm that has changed the tree
 * @param tag First tag of the messages, not negative
 * @param comm Communicator of the ranks that share the memory
 *
 * @details The nodes of @p src replace those of all other ranks, see @ref SharedMemory. Does nothing without MPI.
 *
 * @warning The tree must not have generated nodes, see @ref FunctionTree::deleteGenerated.
 *
 * @warning Collective: all ranks of the communicator must call it, each time that the tree has been changed.
 */
template <int D, typename T> void share_tree(FunctionTree<D, T> &tree, int src, int tag, mrcpp::mpi_comm comm);

} // namespace mrcpp
