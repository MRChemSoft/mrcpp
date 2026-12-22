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

#include "MRCPP/mrcpp_declarations.h"
#include "utils/omp_utils.h"

namespace mrcpp {

/**
 * @class NodeAllocator
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Chunked memory manager for @ref MWNode objects and their coefficients
 *
 * @details
 * Nodes and their coefficient arrays are organized in **chunks** to reduce
 * allocation overhead and improve spatial locality. Indices into this storage
 * are referred to as *serial indices* (`sIdx`), which are stable within a
 * given tree instance until compaction occurs.
 *
 * Thread-safety: When MRCPP is built with OpenMP support (`MRCPP_HAS_OMP`),
 * @ref alloc, @ref dealloc, @ref init, @ref compress, @ref reassemble,
 * @ref getNode_p and @ref getCoef_p hold a lock of the allocator to avoid races
 * during allocation and pointer retrieval. The other functions take no lock.
 * Callers are still responsible for higher-level synchronization of tree edits.
 */
template <int D, typename T> class NodeAllocator final {
public:
    /**
     * @brief Construct an allocator bound to a function tree
     * @param[in] tree           Owning @ref FunctionTree instance
     * @param[in] mem            Optional shared-memory provider for coefficients (may be `nullptr`, not owned)
     * @param[in] coefsPerNode   Number of coefficients per node
     * @param[in] nodesPerChunk  Maximum number of nodes per chunk
     * 
     * @details Reserves space for chunk pointers to avoid excessive reallocation,
     * but does not allocate any chunks until needed.
     */
    NodeAllocator(FunctionTree<D, T> *tree, SharedMemory<T> *mem, int coefsPerNode, int nodesPerChunk);


    /**
     * @brief Construct an allocator bound to an operator tree
     * @param[in] tree           Owning @ref OperatorTree instance
     * @param[in] mem            Optional shared-memory provider for coefficients (may be `nullptr`, not owned)
     * @param[in] coefsPerNode   Number of coefficients per node
     * @param[in] nodesPerChunk  Maximum number of nodes per chunk
     * 
     * @details Reserves space for chunk pointers to avoid excessive reallocation,
     * but does not allocate any chunks until needed.
     *
     * @note Only for D = 2, aborts otherwise.
     */
    NodeAllocator(OperatorTree<T> *tree, SharedMemory<T> *mem, int coefsPerNode, int nodesPerChunk);


    /// Non-copyable.
    NodeAllocator(const NodeAllocator<D, T> &tree) = delete;
    /// Non-assignable.
    NodeAllocator<D, T> &operator=(const NodeAllocator<D, T> &tree) = delete;

    /// Destructor; releases all owned chunks (nodes and coefficients). Shared coefficients are not released.
    ~NodeAllocator();


    /**
     * @brief Get pointer to a node object by serial index
     * @param[in] sIdx Serial index of the node
     * @return Pointer to the @ref MWNode instance, or `nullptr` if @p sIdx is out of range.
     */
    MWNode<D, T> *getNode_p(int sIdx);


    /**
     * @brief Get pointer to the coefficient array for a node
     * @param[in] sIdx Serial index of the node
     * @return Pointer to 'T[coefsPerNode]' or 'nullptr' if @p sIdx is out of range.
     */
    T *getCoef_p(int sIdx);



    /**
     * @brief Allocate a consecutive block of nodes
     * @param[in] nNodes Number of nodes to allocate, at most one chunk (@ref getMaxNodesPerChunk)
     * @param[in] coefs  If 'true', a new chunk also gets coefficient storage
     * @return Serial index ('sIdx') of the first newly allocated node (the top of the stack)
     * 
     * @details Allocates a block of @p nNodes consecutive nodes, returning 
     * the serial index of the first node in the block. The block always lies
     * within one chunk. If there is not enough space in existing chunks, a new
     * chunk is allocated to satisfy the request, together with a coefficient
     * chunk if `coefs` is true.
     *
     * Aborts if @p nNodes is not between 1 and the chunk size, or if the shared
     * memory block is too small for a new coefficient chunk.
     *
     * @warning Does not initialize the node objects; caller is responsible
     * for placement-new or similar
     *
     * @note May grow the underlying chunk arrays if space is exhausted.
     */
    int alloc(int nNodes, bool coefs = true);

    /**
     * @brief Deallocate a node at serial index
     * @param[in] sIdx Serial index of the node to free
     * @details Destroys the node object, including its lock, and marks the slot at
     * serial index @p sIdx as free. The coefficient array of the slot is not freed.
     * It also updates the number of allocated nodes. The slot is used again by
     * @ref alloc once all slots above it are free too, or by @ref compress.
     * Aborts if @p sIdx is invalid.
     *
     * @warning Does not shrink chunks. The node must not be used or locked afterwards.
     */
    void dealloc(int sIdx);

    /**
     * @brief Deallocate coefficient arrays for all nodes
     * @note Node objects remain allocated; only their coefficient buffers are freed.
     *
     * @warning Takes no lock: no other thread may use the allocator at the same time.
     *
     * @warning Shared coefficients are freed by deleting the @ref SharedMemory object, which
     * is a collective operation of all ranks that share the memory. The owner must not delete it again.
     */
    void deallocAllCoeff();

    /**
     * @brief Pre-allocate a number of chunks
     * @param[in] nChunks Total number of chunks required, including the existing ones
     * @param[in] coefs   If 'true', allocate coefficient chunks as well
     *
     * @details It reinitializes the allocator, appending chunks until there are
     * @p nChunks (both nodes and coefficients, if @p coefs is true). Existing
     * chunks are kept. All slots are marked as free. Aborts if nChunks <= 0.
     *
     * @note Typically followed by filling the chunks with the nodes of another
     * tree and calling @ref reassemble.
     *
     * @warning All nodes must be deleted before: this method does not destroy them,
     * and it does not reset the number of nodes.
     */
    void init(int nChunks, bool coefs = true);

    /**
     * @brief Fill all holes in the chunks with occupied nodes, then remove all empty chunks
     * @return Number of chunks deleted during compaction
     *
     * @details After compaction, serial indices may change internally; users
     * should refresh any external mappings that depend on 'sIdx'. The end node
     * table of the tree is made again. Nothing is done if no chunk can be saved.
     *
     * @warning Nodes are moved in memory: pointers and references to nodes and
     * coefficients from before the call are no longer valid.
     *
     * @warning Shared coefficients are moved by rank 0 of the sharing ranks only: call this either on all
     * sharing ranks, or on rank 0 followed by @ref share_tree on all of them.
     */
    int compress();

     /**
     * @brief Drop trailing unused chunks to release memory.
     * @return Number of chunks deleted
     * 
     * @details Deletes all chunks after the one with the last occupied node.
     * Shared coefficients are not freed, only the end of the used part of the
     * shared memory is moved back.
     *
     * @warning Takes no lock: no other thread may use the allocator at the same time.
     */
    int deleteUnusedChunks();

    /**
     * @brief Traverse tree and redefine pointer, counter and tables
     * @details Typically invoked after the chunks have been filled with the nodes of
     * another tree, read from file or received from another MPI rank. The root
     * nodes must come first. Pointers, node locks, node counters, end node table and
     * square norm of the tree are set from the serial indices and norms of the nodes.
     */
    void reassemble();



    
    int getNNodes() const { return this->nNodes; } ///< @return Number of nodes currently in use (allocated and not freed).
    int getNCoefs() const { return this->coefsPerNode; } ///< @return Number of coefficients per node.
    int getNChunks() const { return this->nodeChunks.size(); } ///< @return Total number of allocated node chunks.
    int getNChunksUsed() const { return (this->topStack + this->maxNodesPerChunk - 1) / this->maxNodesPerChunk; } ///< @return Number of chunks currently used by active nodes.
    int getNodeChunkSize() const { return this->maxNodesPerChunk * this->sizeOfNode; } ///< @return Size in bytes of one node chunk (nodes only).
    int getCoefChunkSize() const { return this->maxNodesPerChunk * this->coefsPerNode * sizeof(T); } ///< @return Size in bytes of one coefficient chunk.
    int getMaxNodesPerChunk() const { return this->maxNodesPerChunk; } ///< @return Maximum number of nodes that fit in a single chunk.



    /// @return Pointer to the i-th coefficient chunk (contiguous block).
    T *getCoefChunk(int i) { return this->coefChunks[i]; }
    /// @return Pointer to the i-th node chunk (contiguous block).
    MWNode<D, T> *getNodeChunk(int i) { return this->nodeChunks[i]; }

    /// Print status, serial indices and @ref NodeIndex of every slot, chunk by chunk.
    void print() const;

protected:
    int nNodes{0};           ///< Number of nodes actually in use.
    int topStack{0};         ///< Index of the next free slot (stack top).
    int sizeOfNode{0};       ///< `sizeof(NodeType)` used in chunks.
    int coefsPerNode{0};     ///< Number of coefficients per node.
    int maxNodesPerChunk{0}; ///< Capacity (in nodes) of each chunk.

    std::vector<int> stackStatus{};          ///< Slot state (1: occupied, 0: free).
    std::vector<T *> coefChunks{};           ///< Coefficient chunk base pointers.
    std::vector<MWNode<D, T> *> nodeChunks{};///< Node chunk base pointers.

    char *cvptr{nullptr};              ///< Vtable cookie to initialize node objects.
    MWNode<D, T> *last_p{nullptr};     ///< Pointer just past the last active node.
    MWTree<D, T> *tree_p{nullptr};     ///< Back-pointer to owning tree.
    SharedMemory<T> *shmem_p{nullptr}; ///< Optional shared-memory backend.

    /// @return Whether coefficients are backed by @ref SharedMemory.
    bool isShared() const { return (this->shmem_p != nullptr); }
    /// @return Owning tree (non-const).
    MWTree<D, T> &getTree() { return *this->tree_p; }
    /// @return Shared-memory provider (non-const).
    SharedMemory<T> &getMemory() { return *this->shmem_p; }

    /// Internal: get coefficient pointer w/o locking (caller must synchronize).
    T *getCoefNoLock(int sIdx);
    /// Internal: get node pointer w/o locking (caller must synchronize).
    MWNode<D, T> *getNodeNoLock(int sIdx);

    /// Move a block of sibling nodes to free slots (used by @ref compress). Shared coefficients are copied by rank 0 only.
    void moveNodes(int nNodes, int srcIdx, int dstIdx);
    /// Append a new chunk; if `coefs` is true, also append a coefficient chunk.
    void appendChunk(bool coefs);

    /// Find next free slot at or after `sIdx` with room for `nNodes` slots in the same chunk (at or above the stack top if none).
    int findNextAvailable(int sIdx, int nNodes) const;
    /// Find next occupied slot at or after `sIdx` (at or above the stack top if none).
    int findNextOccupied(int sIdx) const;

#ifdef MRCPP_HAS_OMP
    omp_lock_t omp_lock; ///< OpenMP lock for critical sections.
#endif
};

} // namespace mrcpp
