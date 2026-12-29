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

#include <map>
#include <memory>

#include "MWTree.h"
#include "NodeAllocator.h"

namespace mrcpp {

/**
 * @class FunctionTree
 * @tparam D Spatial dimension (1, 2, or 3).
 * @tparam T Coefficient type (e.g. double, ComplexDouble).
 * @brief Function representation in the MW basis with adaptive topology.
 *
 * @details
 * The class derives from MWTree (topology and node management) and
 * RepresentableFunction (evaluation interface). Typical workflows build
 * or refine the tree via calculators/adaptors and then apply algebraic
 * transforms in place.
 */
template <int D, typename T>
class FunctionTree final : public MWTree<D, T>, public RepresentableFunction<D, T> {
public:
    /**
     * @brief Construct a tree bound to an MRA with a user label.
     * @param mra Multi-resolution analysis (domain and basis function used).
     * @param name Textual name of the function.
     *
     * @note This will only create the object. To compute coefficients,
     *       use a tree builder or calculator afterwards (e.g., projectors).
     */
    FunctionTree(const MultiResolutionAnalysis<D> &mra, const std::string &name)
            : FunctionTree(mra, nullptr, name) {}

    /**
     * @brief Construct a tree bound to an MRA with optional shared memory and name.
     * @param[in] mra: Which MRA the function is defined
     * @param[in] sh_mem: Pointer to MPI shared memory block (not owned, must exist as long as the tree is used).
     * Without MPI it must be `nullptr`, otherwise the constructor aborts.
     * @param name Optional textual name of the function
     *
     * @details Constructs an uninitialized tree, containing only empty root nodes. 
     * If a shared memory pointer is provided the coefficients of the regular nodes will be
     * allocated in this shared memory window, otherwise they will be local to each MPI process.
     * The node objects and the generated nodes are always local to each MPI process.
     *
     * @warning Shared coefficients exist only once: only one of the sharing ranks may change the tree,
     * and all of them call @ref share_tree afterwards.
     */
    FunctionTree(const MultiResolutionAnalysis<D> &mra,
                 SharedMemory<T> *sh_mem = nullptr,
                 const std::string &name = "nn");

    /**
     * @brief Construct a complex tree from two real trees
     * @param[in] realTree Real part of the function
     * @param[in] imagTree Imaginary part of the function
     * @param[in] sh_mem Pointer to MPI shared memory block (not owned, must exist as long as the tree is used).
     * Without MPI it must be `nullptr`, otherwise the constructor aborts.
     * @param[in] name Optional textual name of the function
     *
     * @details Only available for complex coefficients. The new tree gets the union
     * of the two grids, and both input trees must have the same MRA. If a shared memory
     * pointer is provided the coefficients of the regular nodes will be allocated in this shared memory
     * window, otherwise they will be local to each MPI process.
     *
     * @warning This constructor also computes the coefficients. With shared memory only one
     * of the sharing ranks may call it: the others construct an empty shared tree, and all
     * of them call @ref share_tree afterwards.
     */
    template <typename U = T,
              typename = std::enable_if_t<std::is_same_v<U, ComplexDouble>>>
    FunctionTree(FunctionTree<D, double> &realTree,
                 FunctionTree<D, double> &imagTree,
                 SharedMemory<T> *sh_mem = nullptr, const std::string &name = "nn");
    FunctionTree(const FunctionTree<D, T> &tree) = delete;
    FunctionTree<D, T> &operator=(const FunctionTree<D, T> &tree) = delete;

    /// FunctionTree destructor
    ~FunctionTree() override;

    /**
     * @brief Integrate the represented function over the MRA box
     * @returns Integral of the function over the entire computational domain 
     */
    T integrate() const;

    /** 
     * @brief Integrate over half of the space
     * @param dim Dimension along which to split
     * @param positiveSide If true, integrate over the positive side (x>0 if dim=0 and the world is centered at the origin)
     * @return Integral of the function over parts of the computational domain
     *
     * @details Sums the root nodes that touch the upper (positive side) or lower face of the world
     * along @p dim. This is half of the space if the world has two root boxes along @p dim.
     */
    T integrateSide(int dim, bool positiveSide) const;
     /**
     * @brief Integrate a representable function using this tree's grid
     * @param[in] f RepresentableFunction used as integrand partner
     * @returns Integral of the representable function
     *
     * @details You can evaluate the integral of any RepresentableFunction_M
     * over the most refined scale of the 'this' FunctionTree's grid. The function is evaluated in the
     * quadrature points of the children of the end nodes. Only implemented for `FunctionTree<3, double>`.
     *
     * @warning The values are stored in the end nodes during the call: no other thread may use the tree at the same time.
     */
    double integrateEndNodes(RepresentableFunction_M &f);

    /**
     * @brief Fast but approximate evaluation of this FunctionTree at a given coordinate.
     * @param[in] r: Cartesian coordinate to be evaluated
     * @return Approximate Function value, zero outside a non-periodic world
     * 
     * @note This will only evaluate the _scaling_ part of the
     *       leaf nodes in the tree, which means that the function
     *       values will not be fully accurate.
     *       This is done to allow a fast and const function evaluation
     *       that can be done in OMP parallel. If you want to include
     *       also the _final_ wavelet part you can call the corresponding
     *       evalf_precise function, _or_ you can manually extend
     *       the MW grid by one level before evaluating, using
     *       `mrcpp::refine_grid(tree, 1)`
     */
    T evalf(const Coord<D> &r) const override;

    /** 
     * @brief Slow but high-accuracy evaluation of the function at a given coordinate
     * @param[in] r: Cartesian coordinate to be evaluated
     * @returns Exact value of this FunctionTree in the point r, zero outside a non-periodic world
     * @note This will evaluate the _true_ value (scaling + wavelet) of the
     *       leaf nodes in the tree. This requires an on-the-fly MW transform
     *       on the node which makes this function slow and non-const. If you
     *       need fast evaluation, use refine_grid(tree, 1) first, and then
     *       evalf.     
     * @warning Not for several threads on the same tree: all generated nodes of the tree are deleted
     *       at the end.
     */
    T evalf_precise(const Coord<D> &r);

    /**
     * @brief Number of generated (non-root) nodes currently alive
     * @return Count of nodes (managed by the generated-node allocator)
     */
    int getNGenNodes() const { return getGenNodeAllocator().getNNodes(); }

    /**
     * @brief Collect values on end nodes into a dense Eigen type vector
     * @param[out] data Column vector sized to the total number of end-node values
     *
     * @warning The coefficients of the end nodes are transformed in place and back again: no other thread
     * may use the tree at the same time.
     */
    void getEndValues(Eigen::Matrix<T, Eigen::Dynamic, 1> &data);

    /**
     * @brief Set end-node values as the components of the dense Eigen type vector
     * @param[in] data Column vector holding values; its size must match
     */
    void setEndValues(Eigen::Matrix<T, Eigen::Dynamic, 1> &data);

    /**
     * @brief Write the tree to disk in text/ASCII format in a representation
     *   using MADNESS conventions for n, l and index order.
     * @param file Output filename.
     *
     * @warning The coefficients of the end nodes are replaced during the call: no other thread may use the
     * tree at the same time.
     */
    void saveTreeTXT(const std::string &file);

    /**
     * @brief Write the tree structure to disk, for later use
     * @param[in] file: File name, will get ".tree" extension
     * @note A file that cannot be opened or written is only reported (`MSG_ERROR`), the program continues. If the file
     * cannot be opened, an older file with that name is left unchanged, and @ref loadTree will read it.
     * @warning All generated nodes of the tree are deleted first: no other thread may use the tree at the same time.
     * With MPI the ranks are not coordinated: each rank must use its own file name, or only one of them writes.
     */
    void saveTree(const std::string &file);

    /**
     * @brief Read a previously stored tree structure from disk
     * @param[in] file File name, will get ".tree" extension
     * @note This tree must have the same MRA as the one that was saved. Aborts if the file cannot be opened or read, if
     * the number of chunks stored in it is not positive, or if it does not fit the size of the file, e.g. for an
     * incomplete file, another polynomial order or coefficient type. Another basis type, world box or depth is not
     * detected.
     * @warning With MPI the file must be complete before another rank reads it.
     */
    void loadTree(const std::string &file);

    /**
     * @brief Read a previously stored tree assuming text/ASCII format, using MADNESS conventions (n, l and index order)
     * @param[in] file Input filename
     * @note Make sure that the MRA of this tree matches the one used to create the file
     */
    void loadTreeTXT(const std::string &file);


    /** @brief In-place square of MW function representations, fixed grid
     *
     * @details The leaf node point values of the function will be in-place
     * squared, no grid refinement.
     *
     */
    void square(); 
    /**
     * @brief In-place power of MW function representations, fixed grid
     * 
     * @param p Exponent
     * 
     * @details The leaf node point values of the function will be in-place raised
     * to the given power, no grid refinement.
     */
    void power(double p);
    /**
     * @brief In-place multiplication by a scalar, fixed grid
     * 
     * @param c Scaling factor (with the same data type as the coefficients)
     * 
     * @details The leaf node point values of the function will be
     * in-place multiplied by the given coefficient, no grid refinement.
     */
    void rescale(T c);  
    void normalize();  ///< In-place rescaling by a function norm \f$ ||f||^{-1} \f$, fixed grid
    
    /**
     * @brief this + inp (fixed grid)
     * 
     * @param c: Numerical coefficient of input function
     * @param[in] inp: Input function to be added on this FunctionTree
     * 
     * @details The input function will be added in-place on the current grid of
     * the function, i.e. no further grid refinement. Addition done within the MW representations.
     * The scaling and wavelet coefficients of @p inp, times c, are added in each end node of this tree. Details of
     * @p inp beyond the children of these nodes are lost: use @ref add_inplace to add on the union of the grids.
     *
     * @note Generated nodes are made in @p inp and deleted at the end: several threads must not use
     * the same @p inp at the same time.
     */
    void add(T c, FunctionTree<D, T> &inp);

    /**
     * @brief this + inp (uniting the two grids)
     
     * @param c: Numerical coefficient of input function
     * @param[in] inp: Input function to be added on this FunctionTree
     * 
     * @details The input function will be added to the union of the current grid
     * and the grid of the input function. Addition done within the MW representations.
     *
     * @note Generated nodes are made in @p inp and deleted at the end: several threads must not use
     * the same @p inp at the same time.
     */
    void add_inplace(T c, FunctionTree<D, T> &inp);

    /**
     * @brief |this|^2 + |c * inp|^2 (fixed grid)
     
     * @param c: Numerical coefficient of input function
     * @param[in] inp: Input function to be added on this FunctionTree
     * 
     * @details This function is replaced by the sum of the squared absolute values of both functions, on the
     * current grid of the output function, i.e. no further grid refinement. The sum is formed from the function
     * values in the quadrature points.
     *
     * @note Generated nodes are made in @p inp and deleted at the end: several threads must not use
     * the same @p inp at the same time.
     */
    void absadd(T c, FunctionTree<D, T> &inp);

    /**
     * @brief this * (c * inp), fixed grid
     * @param c: Numerical coefficient of input function
     * @param[in] inp: Input function to be multiplied with this FunctionTree
     * 
     * @details The input function will be multiplied in-place on the current grid
     * of the function, i.e. no further grid refinement.
     *
     * @note Generated nodes are made in @p inp and deleted at the end: several threads must not use
     * the same @p inp at the same time.
     */
    void multiply(T c, FunctionTree<D, T> &inp);

    /** 
     * @brief In-place mapping with a predefined function f(x), fixed grid
     * 
     * @param[in] fmap: mapping function, called by several threads at the same time
     *
     * @details The input function will be mapped in-place on the current grid
     * of the function, i.e. no further grid refinement.
     */
    void map(FMap<T, T> fmap);




    /**
     * @brief Number of memory chunks reserved for nodes.
     * @return Total chunk count.
     */
    int getNChunks() { return this->getNodeAllocator().getNChunks(); }

    /**
     * @brief Number of memory chunks currently in use.
     * @return Used chunk count.
     */
    int getNChunksUsed() { return this->getNodeAllocator().getNChunksUsed(); }

    /** @brief Reduce the precision of the tree by deleting nodes
     *
     * @param prec: New precision criterion, must be positive
     * @param splitFac: Splitting factor: 1, 2 or 3
     * @param absPrec: Use absolute precision
     *
     * @details This will run the tree building algorithm in "reverse", starting
     * from the leaf nodes, and perform split checks on each node based on the given
     * precision and the local wavelet norm. For relative precision the norm of the tree is computed first, if it
     * is undefined.
     *
     * @return The number of memory chunks that were freed
     *
     * @note The splitting factor appears in the threshold for the wavelet norm as
     * \f$ ||w|| < 2^{-s(n+1)/2} ||f|| \epsilon \f$. In principal, `s` should be equal
     * to the dimension; in practice, it is set to `s=1`. For absolute precision the factor \f$ ||f|| \f$ is left out.
     *
     * @warning Coefficients in shared memory are moved by rank 0 of the sharing ranks only: call this on
     * rank 0, followed by @ref share_tree on all of them.
     */
    int crop(double prec, double splitFac = 1.0, bool absPrec = true);

    /** @name Typed access to nodes */
    ///@{

    /// @return i-th end node cast to FunctionNode 
    FunctionNode<D, T> &getEndFuncNode(int i) { return static_cast<FunctionNode<D, T> &>(this->getEndMWNode(i)); }

    /// @return i-th root node cast to FunctionNode
    FunctionNode<D, T> &getRootFuncNode(int i) { return static_cast<FunctionNode<D, T> &>(this->rootBox.getNode(i)); }

    /// @return Allocator for generated nodes 
    NodeAllocator<D, T> &getGenNodeAllocator() { return *this->genNodeAllocator_p; }

    /// @return Allocator for generated nodes
    const NodeAllocator<D, T> &getGenNodeAllocator() const { return *this->genNodeAllocator_p; }

    /// @return i-th end node cast to FunctionNode 
    const FunctionNode<D, T> &getEndFuncNode(int i) const { return static_cast<const FunctionNode<D, T> &>(this->getEndMWNode(i)); }

    /// @return i-th root node cast to FunctionNode
    const FunctionNode<D, T> &getRootFuncNode(int i) const { return static_cast<const FunctionNode<D, T> &>(this->rootBox.getNode(i)); }

    ///@}

    /**
     * @brief Delete all generated nodes (GenNodes).
     * @details These are the temporary nodes below the end nodes, which are made on the fly when a
     * deeper node is requested, e.g. by @ref MWTree::getNode. The regular nodes and their data are
     * not touched.
     *
     * @warning No other thread may use the tree at the same time.
     */
    void deleteGenerated();

    /**
     * @brief Delete the nodes above the root nodes, i.e. at scales coarser than the root scale.
     * @details They are made on the fly by @ref MWTree::getNode, e.g. in periodic calculations.
     * @warning No other thread may use the tree at the same time.
     */
    void deleteGeneratedParents();

    /**
     * @brief Will fill the first 4 vectors with the coefficient pointers, indices, parent indices and scale factors
     *
     * @param[out] coefs      Pointers to coefficient blocks per node.
     * @param[out] indices    Serial index (serialIx) of the same node in refTree.
     * @param[out] parent_indices Serial index of the parent in refTree, -1 for root nodes.
     * @param[out] scalefac   Per-node scale factors \f$ 2^{-(n+1)/2} \f$, appended: pass an empty vector.
     * @param[out] max_index  Largest value in indices.
     * @param[in]  refTree    Reference tree defining the indices.
     * @param[out] refNodes   If given, pointers to the nodes of refTree are appended in the same order
     *                        (null pointer for nodes that are not present in refTree).
     *
     * @details Traverse this tree using BFS and returns an array with the address of the coefs.
     * Also returns an array with the corresponding indices defined as the
     * values of serialIx in refTree, and an array with the indices of the parent.
     * Set index -1 for nodes that are not present in refTree
     * Set parent_indices as -2 for nodes that are not present in refTree
     * Set scalefac as 1.0 for nodes that are not present in refTree
     * Used for linear algebra with many functions at once, e.g. in `rotate` and `calc_overlap_matrix`.
     */
    void makeCoeffVector(std::vector<T *> &coefs,
                         std::vector<int> &indices,
                         std::vector<int> &parent_indices,
                         std::vector<double> &scalefac,
                         int &max_index,
                         MWTree<D, double> &refTree,
                         std::vector<MWNode<D, double> *> *refNodes = nullptr);

    /**
     * @brief Reconstruct a tree, topology and coefficients, from a coefficient vector.
     * @param[in] refTree  Reference topology to follow.
     * @param coefpVec Pointers to coefficient blocks.
     * @param[in] ix2coef  Mapping from the serial index of a node in refTree to its coefpVec index.
     * @param absPrec  Absolute precision for adaptive creation, negative: no threshold. Not used in "copy" mode.
     * @param mode     Creation mode: "copy", or anything else for adaptive creation.
     * 
     * @details Traverse tree using DFS and reconstruct it using node info from the
     * reference tree and a list of coefficients.
     * It is the reference tree (refTree) which is traversed. One only descends into children which exist in
     * refTree and are listed in ix2coef (only the first child is tested), and, in adaptive mode, only if the
     * wavelet norm of the node is larger than \f$ 2^{-(n+1)/2} \f$ absPrec.
     *
     * In adaptive mode coefpVec holds all coefficients for the root nodes, but only the wavelet coefficients
     * for the other nodes; the scaling coefficients are computed from the parent. In "copy" mode it holds
     * all coefficients. They are used for the end nodes only, the other nodes are set to zero.
     * The end-node table and the squared norm are set.
     *
     * @note This tree must contain only root nodes at the start.
     */
    void makeTreefromCoeff(MWTree<D, double> &refTree,
                           std::vector<T *> coefpVec,
                           std::map<int, int> &ix2coef,
                           double absPrec,
                           const std::string &mode = "adaptive");


    /**
     * @brief Append topology from another tree with real-type coefficients (no coefficients copied)
     * @param[in] inTree Input tree.
     * 
     * @note It will append only the nodes structure, without copying any coefficient data,
     * therefore it won't matter the datatype of the input tree for the result.
     */
    void appendTreeNoCoeff(MWTree<D, double> &inTree);

    /**
     * @brief Append topology from another tree with complex-type coefficients (no coefficients copied)
     * @param[in] inTree Input tree.
     * 
     * @note It will append only the nodes structure, without copying any coefficient data,
     * therefore it won't matter the datatype of the input tree for the result.
     */
    void appendTreeNoCoeff(MWTree<D, ComplexDouble> &inTree);

    /**
     * @brief Copy topology AND coefficients from a real-valued tree
     * @param[in] inTree Source tree.
     *
     * @warning This method is currently not implemented.
     */
    void CopyTree(FunctionTree<D, double> &inTree);

    /**
     * @brief Move all node coefficients to a bank and remove them from nodes
     *
     * @details Only for D = 3. The coefficients are taken from worker 0, the other workers get a copy of its
     * nodes without coefficients. Afterwards @ref isLocal is true and `getNode` with a NodeIndex aborts.
     *
     * @return Number of entries in the table used by @ref getIx.
     * @warning Collective: all workers must call it. It needs MPI and at least one bank; without
     * MPI the coefficients are lost.
     * @warning The tree must not have generated nodes, see @ref deleteGenerated.
     * @warning The coefficient pointers of the nodes are invalid afterwards, although @ref MWNode::hasCoefs is
     * still true: functions that read coefficients, e.g. @ref evalf, must not be used any more.
     */
    int saveNodesAndRmCoeff();

    /**
     * @brief Deep-copy entire tree into out (topology and data)
     * @param[out] out Destination tree pointer (must be non-null and compatible)
     * 
     * @details Exact copy without any binding between old and new tree
     */
    void deep_copy(FunctionTree<D, T> *out);

    /**
     * @brief Extract real part into a newly allocated real tree
     * @return Pointer to a new FunctionTree of type double, to be deleted by the caller
     */
    FunctionTree<D, double> *Real();

    /**
     * @brief Extract imaginary part into a newly allocated real tree
     * @return Pointer to a new FunctionTree of type double, to be deleted by the caller
     */
    FunctionTree<D, double> *Imag();

    /**
     * @brief Copy this real tree into a new complex tree
     *
     * @details Only available for real coefficients. Copies nodes and coefficients, with
     * imaginary parts set to zero. Generated nodes are not copied.
     *
     * @return Pointer to a new tree, to be deleted by the caller
     */
    template <typename U = T,
              typename = std::enable_if_t<std::is_same_v<U, double>>>
        FunctionTree<D, ComplexDouble>* CopyTreeToComplex();
    /**
     * @brief Copy this real tree into a new real tree
     *
     * @details Only available for real coefficients. Copies nodes and coefficients. Generated nodes are not copied.
     *
     * @return Pointer to a new tree, to be deleted by the caller
     */
     template <typename U = T,
              typename = std::enable_if_t<std::is_same_v<U, double>>>
       FunctionTree<D, double>* CopyTreeToReal(); // for testing

protected:
    /// Allocator for generated nodes.
    std::unique_ptr<NodeAllocator<D, T>> genNodeAllocator_p{nullptr};

    /// Print a short, human-readable description of the tree.
    std::ostream &print(std::ostream &o) const override;

    /// Allocate and initialize root nodes according to the MRA.
    void allocRootNodes();
};

} // namespace mrcpp
