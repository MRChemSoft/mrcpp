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

#include "mpi_utils.h"
#include "trees/FunctionTreeVector.h"

using namespace Eigen;

namespace mrcpp {

/**
 * @class CompFunctionData
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief Metadata of a @ref CompFunction
 *
 * @details The structure has a fixed size, such that it can be copied and sent with MPI as a block of bytes. Many of
 * the numbers are free for the host program, e.g. for occupations or quantum numbers. MRCPP copies them, but does not
 * use them. Arrays with four elements have one entry for each component.
 */
template <int D> struct CompFunctionData {
    int Ncomp{0};        ///< Number of components
    int rank{-1};        ///< Index if the function is part of a vector
    int conj{0};         ///< Mark for complex conjugation of all components
    int CompFn1{0};      ///< Free for the host program
    int CompFn2{0};      ///< Free for the host program
    int isreal{0};       ///< 1 if the trees are real
    int iscomplex{0};    ///< 1 if the trees are complex
    double CompFd1{0.0}; ///< Free for the host program
    double CompFd2{0.0}; ///< Free for the host program
    double CompFd3{0.0}; ///< Free for the host program
    /// @brief Label for orthogonal functions: scalar products are zero for different values, 0 is neutral
    int n1[4]{0, 0, 0, 0};
    int n2[4]{0, 0, 0, 0}; ///< Free for the host program
    int n3[4]{0, 0, 0, 0}; ///< Free for the host program
    int n4[4]{0, 0, 0, 0}; ///< Free for the host program
    /// @brief Prefactor of each component, e.g. for the imaginary unit in the momentum operator
    ComplexDouble c1[4]{{1.0, 0.0}, {1.0, 0.0}, {1.0, 0.0}, {1.0, 0.0}};
    double d1[4]{0.0, 0.0, 0.0, 0.0}; ///< Free for the host program
    double d2[4]{0.0, 0.0, 0.0, 0.0}; ///< Free for the host program
    double d3[4]{0.0, 0.0, 0.0, 0.0}; ///< Free for the host program
    int type{0};                      ///< Type of the scaling basis, for storage on disk
    int order{1};                     ///< Polynomial order, for storage on disk
    int scale{0};                     ///< Root scale of the world box, for storage on disk
    int depth{0};                     ///< Maximum depth, for storage on disk
    int boxes[3] = {0, 0, 0};         ///< Number of root boxes in each direction, for storage on disk
    int corner[3] = {0, 0, 0};        ///< Lower corner of the world box, for storage on disk
    int shared{0};                    ///< 1 if the trees are in shared memory
    int Nchunks[4]{0, 0, 0, 0};       ///< Number of memory chunks of each tree
};

/**
 * @class TreePtr
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief Owner of the trees and metadata of a @ref CompFunction
 *
 * @details All shallow copies of a function point to the same object of this class. The trees, and the shared memory if
 * there is any, are deleted together with this object when the last copy is destroyed.
 */
template <int D> class TreePtr final {
public:
    /**
     * @brief Construct the object without trees
     * @param share True: the trees will be in shared memory
     *
     * @details With MPI and several workers on the compute node, two blocks of shared memory of the size
     * `mpi::shared_memory_size` are allocated, one for real and one for complex trees.
     *
     * @warning With @p share all ranks of `mpi::comm_share` must call this constructor and the destructor.
     */
    explicit TreePtr(bool share)
            : shared_mem_real(nullptr)
            , shared_mem_cplx(nullptr) {
        for (int i = 0; i < 4; i++) real[i] = nullptr;
        for (int i = 0; i < 4; i++) cplx[i] = nullptr;
        is_shared = share;
        if (is_shared and mpi::share_size > 1) {
            // Memory size in MB defined in input. Virtual memory, does not cost anything if not used.
#ifdef MRCPP_HAS_MPI
            this->shared_mem_real = new mrcpp::SharedMemory<double>(mpi::comm_share, mpi::shared_memory_size);
            this->shared_mem_cplx = new mrcpp::SharedMemory<ComplexDouble>(mpi::comm_share, mpi::shared_memory_size);
#endif
        }
    }

    /// @brief Delete all trees and the shared memory
    ~TreePtr() {
        if (this->shared_mem_real != nullptr) delete this->shared_mem_real;
        if (this->shared_mem_cplx != nullptr) delete this->shared_mem_cplx;
        for (int i = 0; i < 4; i++) {
            if (this->real[i] != nullptr) delete this->real[i];
            if (this->cplx[i] != nullptr) delete this->cplx[i];
            this->real[i] = nullptr;
            this->cplx[i] = nullptr;
        }
    }
    CompFunctionData<D> data;        ///< Metadata
    int &Ncomp = data.Ncomp;         ///< Number of components
    int &rank = data.rank;           ///< Index if the function is part of a vector
    int &conj = data.conj;           ///< Mark for complex conjugation
    int &isreal = data.isreal;       ///< 1 if the trees are real
    int &iscomplex = data.iscomplex; ///< 1 if the trees are complex
    int &share = data.shared;        ///< 1 if the trees are in shared memory
    int *Nchunks = data.Nchunks;     ///< Number of memory chunks of each tree

    bool is_shared = false; ///< Whether the trees are in shared memory
    friend class CompFunction<D>;

protected:
    FunctionTree<D, double> *real[4];             ///< Real trees, null if not present
    FunctionTree<D, ComplexDouble> *cplx[4];      ///< Complex trees, null if not present
    SharedMemory<double> *shared_mem_real;        ///< Shared memory for real trees, null if not used
    SharedMemory<ComplexDouble> *shared_mem_cplx; ///< Shared memory for complex trees, null if not used
};

/**
 * @class CompFunction
 * @tparam D Spatial dimension (1, 2, or 3)
 *
 * @brief Function with up to four components, each of them a real or complex @ref FunctionTree
 *
 * @details This class combines the trees with metadata, see @ref CompFunctionData. All components are either real or
 * complex. The type must be set before trees are allocated, e.g. with @ref defreal. New trees use the default MRA,
 * which is set by `SetdefaultMRA`.
 *
 * Copies are shallow: they have the same trees and metadata, and a change of one of them changes all. This also holds
 * for functions that are passed by value. The trees are deleted with the last copy. Use `deep_copy` for an independent
 * function, and @ref paramCopy for a new function with the same metadata.
 *
 * Each component has a prefactor (`c1` in the metadata), which is not contained in the coefficients of the tree. It is
 * included in the scalar products, but not in the norm and the integral.
 *
 * With MPI a function can be in shared memory. It is then changed by one rank only, and updated on the others with
 * @ref mpi::share_function.
 *
 * @note Complex conjugation only sets a mark (@ref dagger), the coefficients are not changed.
 */
template <int D> class CompFunction {
public:
    /**
     * @brief Construct a function without components and set the default MRA
     * @param[in] mra New default MRA for all functions with this dimension, must exist as long as functions are used
     *
     * @details The type is not set, neither real nor complex.
     */
    CompFunction(MultiResolutionAnalysis<D> &mra);
    /// @brief Construct a function without components and without a type, neither real nor complex
    CompFunction();

    /**
     * @brief Construct a real function without components
     * @param n1 Value for `n1` of the first component, see @ref CompFunctionData
     */
    CompFunction(int n1);

    /**
     * @brief Construct a real function without components, optionally for shared memory
     * @param n1 Value for `n1` of the first component, see @ref CompFunctionData
     * @param share True: the trees will be in shared memory
     *
     * @warning With @p share all ranks of `mpi::comm_share` must call this constructor.
     */
    CompFunction(int n1, bool share);

    /**
     * @brief Construct a function with given metadata
     * @param[in] indata Metadata, they are copied
     * @param alloc True: allocate the number of components given in the metadata, set to zero, false: no components
     *
     * @warning If the metadata are those of a function in shared memory, all ranks of `mpi::comm_share` must call this
     * constructor.
     */
    CompFunction(const CompFunctionData<D> &indata, bool alloc = false);

    /**
     * @brief Construct a shallow copy, with the same trees and metadata
     * @param[in] compfunc Function to be copied
     */
    CompFunction(const CompFunction<D> &compfunc);

    /**
     * @brief Move constructor
     * @param compfunc Function to be moved
     *
     * @warning This method is currently not implemented.
     */
    CompFunction(CompFunction<D> &&compfunc);

    /**
     * @brief Replace this function by a shallow copy of another one
     * @param[in] compfunc Function to be copied
     *
     * @details The previous trees are deleted if no other copy uses them.
     *
     * @return Reference to this function
     */
    CompFunction<D> &operator=(const CompFunction<D> &compfunc);
    /// @brief Destroy the function, the trees are deleted if no other copy uses them
    virtual ~CompFunction() = default;

    FunctionTree<D, double> **CompD;        ///< Real trees of the four components, null if not present
    FunctionTree<D, ComplexDouble> **CompC; ///< Complex trees of the four components, null if not present

    std::string name; ///< Name of the function, not copied

    CompFunctionData<D> data() const { return func_ptr->data; } ///< @return Copy of the metadata
    int Ncomp() const { return func_ptr->data.Ncomp; }          ///< @return Number of components
    int rank() const { return func_ptr->data.rank; }            ///< @return Index if the function is part of a vector
    int conj() const { return func_ptr->data.conj; }            ///< @return 1 if the function is marked as conjugated
    int isreal() const { return func_ptr->data.isreal; }        ///< @return 1 if the function is real
    int iscomplex() const { return func_ptr->data.iscomplex; }  ///< @return 1 if the function is complex
    /// @brief Set the type to real, the trees are not changed
    void defreal() { func_ptr->data.isreal = 1;
                     func_ptr->data.iscomplex = 0;}
    /// @brief Set the type to complex, the trees are not changed
    void defcomplex() { func_ptr->data.isreal = 0;
                        func_ptr->data.iscomplex = 1;}
    int share() const { return func_ptr->data.shared; }           ///< @return 1 if the function is in shared memory
    int *Nchunks() const { return func_ptr->data.Nchunks; }       ///< @return Number of memory chunks of each tree
    ComplexDouble getFac() const { return func_ptr->data.c1[0]; } ///< @return Prefactor of the first component

    /**
     * @brief Set the prefactor of the first component
     * @param fac New prefactor
     */
    void setFac(ComplexDouble fac) { func_ptr->data.c1[0] = fac; }

    /**
     * @brief Construct a new function with the same metadata, but without the values
     * @param alloc True: allocate the same number of components, set to zero, false: no components
     *
     * @return New function, independent of this one
     *
     * @warning For a function in shared memory all ranks of `mpi::comm_share` must call it.
     */
    CompFunction paramCopy(bool alloc = false) const;
    /// @return Integral of the first component over the whole domain, without the prefactor
    ComplexDouble integrate() const;

    /**
     * @brief Integrate the first component over half of the space, without the prefactor
     * @param dim Direction along which the space is divided
     * @param positiveSide True: integrate over positive coordinates in this direction, false: over negative ones
     *
     * @return Integral
     */
    ComplexDouble integrateSide(int dim, bool positiveSide) const;  //LUCA: This should rather become a utility function instead of being a member function, as it is not required for the "exsistence" of the CompFunction, but only a specific operation on it. 
    /// @return Norm of the function, without the prefactors
    double norm() const;
    /// @return Squared norm, the sum over all components, without the prefactors
    double getSquareNorm() const;

    /**
     * @brief Allocate new trees for the first components
     * @param nalloc Number of components, at most 4
     * @param zero True: the functions are zero, false: the root nodes have no coefficients
     *
     * @details All present trees are deleted. Aborts if the default MRA or the type of the function is not set.
     */
    void alloc(int nalloc = 1, bool zero = true);

    /**
     * @brief Allocate a new tree for one component, set to zero
     * @param i Index of the component (0 to 3), its present tree is deleted
     *
     * @details Aborts if the default MRA or the type of the function is not set.
     */
    void alloc_comp(int i = 0);

    /**
     * @brief Use an existing real tree for a component
     * @param[in] tree Tree, owned by this function afterwards. With a null pointer this and all following components
     * are no longer counted
     * @param i Index of the component (0 to 3)
     *
     * @details The type of the function is set as well.
     *
     * @warning The present tree of the component is not deleted.
     */
    void setReal(FunctionTree<D, double> *tree, int i = 0);

    /**
     * @brief Use an existing complex tree for a component
     * @param[in] tree Tree, owned by this function afterwards. With a null pointer this and all following components
     * are no longer counted
     * @param i Index of the component (0 to 3)
     *
     * @details The type of the function is set as well.
     *
     * @warning The present tree of the component is not deleted.
     */
    void setCplx(FunctionTree<D, ComplexDouble> *tree, int i = 0);

    /**
     * @brief Set the index of this function in a vector, which determines the worker that owns it
     * @param i Index, see @ref mpi::my_func
     */
    void setRank(int i) { func_ptr->rank = i; };
    /// @return Index if the function is part of a vector
    int getRank() const { return func_ptr->rank; };

    /**
     * @brief Add another function to this one, on the union of both grids
     * @param c Coefficient
     * @param[in] inp Function to be added, with the same number of components
     *
     * @details If this function is real and the other one complex, this function becomes complex. The prefactors are
     * multiplied into the coefficients of this function, except for two real functions with the same prefactor. If this
     * function is zero, it gets the metadata of the other one. Aborts for a complex coefficient with two real functions
     * and for a real function that is added to a complex one.
     */
    void add(ComplexDouble c, CompFunction<D> inp);

    /**
     * @brief Remove nodes that are not needed for a given precision
     * @param prec Precision (negative: nothing is done)
     * @param absPrec True: absolute precision, false: relative to the norm of each component
     *
     * @return Number of memory chunks that have been freed
     */
    int crop(double prec, bool absPrec = true);

    /**
     * @brief Multiply the coefficients of all components by a number
     * @param c Number. If it is complex, a real function becomes complex
     *
     * @warning A function in shared memory must be rescaled by the first rank of `mpi::comm_share` only, the others
     * abort. Afterwards all of them must call @ref mpi::share_function.
     */
    void rescale(ComplexDouble c);

    /**
     * @brief Delete the trees of all components
     *
     * @details The other metadata are kept. All shallow copies lose their trees as well.
     */
    void free();
    int getSizeNodes() const; ///< @return Size of the coefficients of all components, in kB
    int getNNodes() const;    ///< @return Number of nodes of all components

    /**
     * @brief Write the parameters of the default MRA into the metadata, for storage on disk
     *
     * @details These are the basis, the maximum depth and the world box. The default MRA for D = 3 must be set.
     */
    void flushMRAData();

    /**
     * @brief Write the number of memory chunks of each component into the metadata, for storage on disk
     *
     * @details For D = 3 the parameters of the default MRA are written as well, see @ref flushMRAData.
     */
    void flushFuncData();

    /**
     * @brief Get metadata with the parameters of the default MRA and the number of memory chunks of each component
     *
     * @details All other entries have their default values. The default MRA for D = 3 must be set.
     *
     * @return New metadata, those of this function are not changed
     */
    CompFunctionData<D> getFuncData() const;

    /**
     * @brief Get the real tree of a component
     * @param i Index of the component (0 to 3)
     *
     * @details Aborts if the function is not real. If there is no tree, it is allocated and set to zero.
     *
     * @return Reference to the tree
     */
    FunctionTree<D, double> &real(int i = 0);

    /**
     * @brief Get the complex tree of a component
     * @param i Index of the component (0 to 3)
     *
     * @details Aborts if the function is not complex. If there is no tree, it is allocated and set to zero.
     *
     * @return Reference to the tree
     */
    FunctionTree<D, ComplexDouble> &complex(int i = 0);

    /**
     * @brief Get the real tree of a component
     * @param i Index of the component (0 to 3)
     *
     * @details Aborts if the function is not real. The tree must exist.
     *
     * @return Reference to the tree
     */
    const FunctionTree<D, double> &real(int i = 0) const;

    /**
     * @brief Get the complex tree of a component
     * @param i Index of the component (0 to 3)
     *
     * @details Aborts if the function is not complex. The tree must exist.
     *
     * @return Reference to the tree
     */
    const FunctionTree<D, ComplexDouble> &complex(int i = 0) const;

    // NB: All below should be revised. Now only for backwards compatibility to ComplexFunction class

    /**
     * @brief Delete the trees of all components
     * @param type Not used
     */
    void free(int type) { (void)type; free(); }
    bool hasReal() const { return isreal(); }    ///< @return True if the function is real
    bool hasImag() const { return iscomplex(); } ///< @return True if the function is complex
    bool isShared() const { return share(); }    ///< @return True if the function is in shared memory
    bool conjugate() const { return conj(); }    ///< @return True if the function is marked as conjugated

    /**
     * @brief Change the mark for complex conjugation of all components
     *
     * @details The coefficients are not changed. Complex trees that are allocated get the same mark
     * (@ref MWTree::setConjugate), which some of the operations take into account.
     */
    void dagger();

    /**
     * @brief Get the imaginary part
     * @param i Index of the component
     *
     * @return Reference to a tree
     *
     * @warning This method is currently not implemented.
     */
    FunctionTree<D, double> &imag(int i = 0);

    /**
     * @brief Get the imaginary part
     * @param i Index of the component
     *
     * @return Reference to a tree
     *
     * @warning This method is currently not implemented.
     */
    const FunctionTree<D, double> &imag(int i = 0) const;
    std::shared_ptr<mrcpp::TreePtr<D>> func_ptr; ///< Trees and metadata, common to all shallow copies
    /// @brief Convert a real function to a complex one with the same values, all components must exist
    void upgradeToComplex();
};

/**
 * @brief Copy a real or complex function into a complex one
 * @tparam D Spatial dimension, only available for D = 3
 * @param[in,out] out Output function, its trees and metadata are replaced
 * @param[in] inp Function to be copied
 */
template <int D> void CopyToComplex(CompFunction<D> &out, const CompFunction<D> &inp);

/**
 * @brief Copy a function with all trees and metadata
 * @tparam D Spatial dimension, only available for D = 3
 * @param[in,out] out Pointer to the output function, its trees and metadata are replaced
 * @param[in] inp Function to be copied
 */
template <int D> void deep_copy(CompFunction<D> *out, const CompFunction<D> &inp);

/**
 * @brief Copy a function with all trees and metadata
 * @tparam D Spatial dimension, only available for D = 3
 * @param[in,out] out Output function, its trees and metadata are replaced
 * @param[in] inp Function to be copied
 */
template <int D> void deep_copy(CompFunction<D> &out, const CompFunction<D> &inp);

/**
 * @brief Compute the linear combination of two functions, out = a A + b B
 * @tparam D Spatial dimension, only available for D = 3
 * @param[in,out] out Output function, its trees and metadata are replaced
 * @param a Coefficient of the first function
 * @param[in,out] inp_a First function A
 * @param b Coefficient of the second function
 * @param[in,out] inp_b Second function B
 * @param prec Precision relative to the norm of the output function (negative: use the union of both grids)
 * @param conjugate Only for complex functions: take the complex conjugate of both functions
 *
 * @details See `linear_combination`.
 */
template <int D> void add(CompFunction<D> &out, ComplexDouble a, 
                          CompFunction<D> inp_a, ComplexDouble b, 
                          CompFunction<D> inp_b, double prec, bool conjugate = false);

/**
 * @brief Compute the linear combination of several functions, component by component
 * @tparam D Spatial dimension, only available for D = 3
 * @param[in,out] out Output function, its trees and metadata are replaced
 * @param[in] c Coefficients
 * @param[in,out] inp Functions, all with the same number of components
 * @param prec Precision relative to the norm of the output function (negative: use the union of all grids)
 * @param conjugate Only for complex functions: take the complex conjugate of all functions
 *
 * @details The metadata are copied from the first function, except for the information on shared memory. If one of the
 * functions or coefficients is complex, the output is complex, and all real input functions are converted to complex
 * ones. The prefactors of the input functions are not multiplied into the coefficients, so they must all be equal. The
 * output must not be one of the input functions.
 *
 * @note Uses several threads, but there is no distribution over MPI: all functions must be present on this rank.
 *
 * @warning If the output is in shared memory, all ranks of `mpi::comm_share` must call this function. The result is
 * computed by the first of them.
 */
template <int D> void linear_combination(CompFunction<D> &out, const std::vector<ComplexDouble> &c, 
                                         std::vector<CompFunction<D>> &inp, double prec, bool conjugate = false);

/**
 * @brief Compute the product of two functions, component by component
 * @tparam D Spatial dimension, only available for D = 3
 * @param[in,out] out Output function, without components or with new trees
 * @param[in,out] inp_a First factor A
 * @param[in,out] inp_b Second factor B
 * @param prec Precision of the output function (negative: use the union of both grids)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 * @param useMaxNorms True: use the maximum norms of the factors for the refinement (@ref MultiplicationAdaptor)
 * @param conjugate Only for complex functions: take the complex conjugate of the first factor
 *
 * @details See the function with a coefficient.
 */
template <int D> void multiply(CompFunction<D> &out, CompFunction<D> inp_a, CompFunction<D> inp_b, 
                               double prec, bool absPrec = false, bool useMaxNorms = false, bool conjugate = false);

/**
 * @brief Compute the product of two functions and a coefficient, component by component
 * @tparam D Spatial dimension, only available for D = 3
 * @param prec Precision of the output function (negative: use the union of both grids)
 * @param[in,out] out Output function, without components or with new trees
 * @param coef Coefficient, must be 1 if one of the functions is complex
 * @param[in,out] inp_a First factor A
 * @param[in,out] inp_b Second factor B, must not be marked as conjugated
 * @param maxIter Maximum number of refinements (0: only the root nodes, negative: no limit)
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 * @param useMaxNorms True: use the maximum norms of the factors for the refinement (@ref MultiplicationAdaptor)
 * @param conjugate Only for complex functions: take the complex conjugate of the first factor
 *
 * @details The metadata are copied from the first factor, and the prefactors of both functions are multiplied, without
 * complex conjugate. If one of the factors is complex, the output is complex. A real factor is then converted
 * temporarily. The output is not marked as conjugated, also if the first factor is.
 *
 * @warning Nodes are generated in the input functions during the calculation, and all generated nodes are deleted at
 * the end. Do not use the same input function in two calls at the same time.
 *
 * @warning If the output is in shared memory, all ranks of `mpi::comm_share` must call this function. The result is
 * computed by the first of them. The trees of the output must be allocated before.
 */
template <int D> void multiply(double prec, CompFunction<D> &out, double coef, CompFunction<D> inp_a, 
                               CompFunction<D> inp_b, int maxIter = -1, bool absPrec = false, bool useMaxNorms = false, 
                               bool conjugate = false);

/**
 * @brief Compute the product of two functions
 * @tparam D Spatial dimension, only available for D = 3
 * @param[in,out] out Output function
 * @param[in,out] inp_a First factor A
 * @param[in,out] inp_b Second factor B
 * @param absPrec True: absolute precision, false: precision relative to the norm of the output function
 * @param useMaxNorms True: use the maximum norms of the factors for the refinement
 * @param conjugate Only for complex functions: take the complex conjugate of the first factor
 *
 * @warning This method is currently not implemented.
 */
template <int D> void multiply(CompFunction<D> &out, CompFunction<D> inp_a,
                               CompFunction<D> inp_b, bool absPrec = false, 
                               bool useMaxNorms = false, bool conjugate = false);

/**
 * @brief Multiply a real function with one component by an analytic function
 * @tparam D Spatial dimension, only available for D = 3
 * @param[out] out Output function, gets a new tree
 * @param[in,out] inp_a Input function, its grid can be changed
 * @param[in] f Analytic function
 * @param prec Relative precision for the grid of the input function afterwards, not for the product
 * @param nrefine Maximum number of times that the grid of the input function is refined where f is too narrow for it
 * @param conjugate Must be false
 *
 * @details See the function for a @ref CompFunctionVector. With MPI only the function of the first worker is used, and
 * all workers get the result.
 *
 * @warning Collective: with MPI all workers must call it. With several workers at least one bank is needed
 * (@ref Bank).
 */
template <int D> void multiply(CompFunction<D> &out, CompFunction<D> &inp_a, 
                               RepresentableFunction<D, double> &f, double prec, 
                               int nrefine = 0, bool conjugate = false);

/**
 * @brief Multiply a complex function by an analytic function
 * @tparam D Spatial dimension, only available for D = 3
 * @param[out] out Output function
 * @param[in] inp_a Input function
 * @param[in] f Analytic function
 * @param prec Precision
 * @param nrefine Maximum number of refinements
 * @param conjugate Take the complex conjugate of the input function
 *
 * @warning This method is currently not implemented.
 */
template <int D> void multiply(CompFunction<D> &out, CompFunction<D> &inp_a, 
                               RepresentableFunction<D, ComplexDouble> &f, 
                               double prec, int nrefine = 0, bool conjugate = false);

/**
 * @brief Multiply a real tree by an analytic function
 * @tparam D Spatial dimension, only available for D = 3
 * @param[out] out Output function, gets a new tree
 * @param[in,out] inp_a Input tree, its grid can be changed
 * @param[in] f Analytic function
 * @param prec Relative precision for the grid of the input function afterwards, not for the product
 * @param nrefine Maximum number of times that the grid of the input function is refined where f is too narrow for it
 * @param conjugate Must be false
 *
 * @details See the function for a @ref CompFunctionVector. With MPI only the function of the first worker is used, and
 * all workers get the result.
 *
 * @warning Collective: with MPI all workers must call it. With several workers at least one bank is needed
 * (@ref Bank).
 */
template <int D> void multiply(CompFunction<D> &out, FunctionTree<D, double> &inp_a, 
                               RepresentableFunction<D, double> &f, double prec, int nrefine = 0, 
                               bool conjugate = false);

/**
 * @brief Multiply a complex tree by an analytic function
 * @tparam D Spatial dimension, only available for D = 3
 * @param[out] out Output function
 * @param[in] inp_a Input tree
 * @param[in] f Analytic function
 * @param prec Precision
 * @param nrefine Maximum number of refinements
 * @param conjugate Take the complex conjugate of the input function
 *
 * @warning This method is currently not implemented.
 */
template <int D> void multiply(CompFunction<D> &out, FunctionTree<D, ComplexDouble> &inp_a, 
                               RepresentableFunction<D, ComplexDouble> &f, double prec, int nrefine = 0, 
                               bool conjugate = false);

/**
 * @brief Compute the squared absolute value of a function, component by component
 * @tparam D Spatial dimension, only available for D = 3
 * @param[in,out] out Output function, always real, without components or with new trees
 * @param[in,out] inp Input function
 * @param prec Precision relative to the norm of the output function (negative: use the grid of the input function)
 *
 * @details Computed as product of the function and its complex conjugate, see `multiply`. Aborts if the function is
 * marked as conjugated.
 */
template <int D> void make_density(CompFunction<D> &out, CompFunction<D> inp, double prec);

/**
 * @brief Compute the scalar product of two functions, the sum over all components
 * @tparam D Spatial dimension, only available for D = 3
 * @param[in] bra First function, its complex conjugate is used
 * @param[in] ket Second function, with the same number of components
 *
 * @details The prefactors are included. The result is zero if `n1` of the first component is different for the two
 * functions and not zero for one of them (@ref CompFunctionData). Aborts if one of the functions is marked as
 * conjugated.
 *
 * @return Scalar product
 */
template <int D> ComplexDouble dot(CompFunction<D> bra, CompFunction<D> ket);

/**
 * @brief Estimate the overlap of the absolute values of two functions, the sum over all components
 * @tparam D Spatial dimension, only available for D = 3
 * @param[in] bra First function
 * @param[in] ket Second function, must have the same type and number of components
 *
 * @details The norms of the nodes are used, see the function for two @ref FunctionTree objects.
 *
 * @return Sum of products of node norms, not negative
 */
template <int D> double node_norm_dot(CompFunction<D> bra, CompFunction<D> ket);

/**
 * @brief Project a real function onto the multiwavelet basis
 * @param[in,out] out Output function, of which the first component is computed. It is allocated if there is none
 * @param f Function of the coordinates
 * @param prec Precision relative to the norm of the output function (negative: no refinement)
 *
 * @details The calculation starts from the present grid. The output is real.
 *
 * @warning The function is evaluated by several threads at the same time. It must not change common data without
 * protection.
 *
 * @warning If the output is in shared memory, all ranks of `mpi::comm_share` must call this function. The result is
 * computed by the first of them.
 */
void project(CompFunction<3> &out, std::function<double(const Coord<3> &r)> f, double prec); //LUCA Why is this only defined for D=3? It should be defined for any D.

/**
 * @brief Project a real function onto the multiwavelet basis
 * @param[in,out] out Output function, of which the first component is computed. It is allocated if there is none
 * @param f Function of the coordinates
 * @param prec Precision relative to the norm of the output function (negative: no refinement)
 *
 * @details The calculation starts from the present grid. The output is real. The same as `project`, for arguments whose
 * type the compiler cannot distinguish.
 *
 * @warning The function is evaluated by several threads at the same time. It must not change common data without
 * protection.
 *
 * @warning If the output is in shared memory, all ranks of `mpi::comm_share` must call this function. The result is
 * computed by the first of them.
 */
void project_real(CompFunction<3> &out, std::function<double(const Coord<3> &r)> f, double prec); //overload of project is not always recognized by the compiler

/**
 * @brief Project a complex function onto the multiwavelet basis
 * @param[in,out] out Output function, of which the first component is computed. It is allocated if there is none
 * @param f Function of the coordinates
 * @param prec Precision relative to the norm of the output function (negative: no refinement)
 *
 * @details The calculation starts from the present grid. The output is complex.
 *
 * @warning The function is evaluated by several threads at the same time. It must not change common data without
 * protection.
 *
 * @warning If the output is in shared memory, all ranks of `mpi::comm_share` must call this function. The result is
 * computed by the first of them.
 */
void project(CompFunction<3> &out, std::function<ComplexDouble(const Coord<3> &r)> f, double prec);

/**
 * @brief Project a complex function onto the multiwavelet basis
 * @param[in,out] out Output function, of which the first component is computed. It is allocated if there is none
 * @param f Function of the coordinates
 * @param prec Precision relative to the norm of the output function (negative: no refinement)
 *
 * @details The calculation starts from the present grid. The output is complex. The same as `project`, for arguments
 * whose type the compiler cannot distinguish.
 *
 * @warning The function is evaluated by several threads at the same time. It must not change common data without
 * protection.
 *
 * @warning If the output is in shared memory, all ranks of `mpi::comm_share` must call this function. The result is
 * computed by the first of them.
 */
void project_cplx(CompFunction<3> &out, std::function<ComplexDouble(const Coord<3> &r)> f, double prec); //overload of project is not always recognized by the compiler

/**
 * @brief Project a real analytic function onto the multiwavelet basis
 * @tparam D Spatial dimension, only available for D = 3
 * @param[in,out] out Output function, of which the first component is computed. It is allocated if there is none
 * @param[in] f Analytic function
 * @param prec Precision relative to the norm of the output function (negative: no refinement)
 *
 * @details The calculation starts from the present grid, which is first extended such that it resolves the function
 * (`build_grid`). The output is real.
 *
 * @warning The function is evaluated by several threads at the same time. It must not change common data without
 * protection.
 *
 * @warning If the output is in shared memory, all ranks of `mpi::comm_share` must call this function. The result is
 * computed by the first of them.
 */
template <int D> void project(CompFunction<D> &out, RepresentableFunction<D, double> &f, double prec);

/**
 * @brief Project a complex analytic function onto the multiwavelet basis
 * @tparam D Spatial dimension, only available for D = 3
 * @param[in,out] out Output function, of which the first component is computed. It is allocated if there is none
 * @param[in] f Analytic function
 * @param prec Precision relative to the norm of the output function (negative: no refinement)
 *
 * @details The calculation starts from the present grid, which is first extended such that it resolves the function
 * (`build_grid`). The output is complex.
 *
 * @warning The function is evaluated by several threads at the same time. It must not change common data without
 * protection.
 *
 * @warning If the output is in shared memory, all ranks of `mpi::comm_share` must call this function. The result is
 * computed by the first of them.
 */
template <int D> void project(CompFunction<D> &out, RepresentableFunction<D, ComplexDouble> &f, double prec);

/**
 * @brief Make a function orthogonal to another one
 * @tparam D Spatial dimension, only available for D = 3
 * @param prec Not used
 * @param[in,out] Bra Function to be changed, its grid is extended by that of the other function
 * @param[in] Ket Other function K, must not be zero
 *
 * @details The projection \f$ K \, \langle K | B \rangle / \langle K | K \rangle \f$ is subtracted from the first
 * function B. Aborts if this function is real and the scalar product is not, or if it is complex and the other function
 * is real. The prefactors of both functions must be 1.
 */
template <int D> void orthogonalize(double prec, CompFunction<D> &Bra, CompFunction<D> &Ket);

/**
 * @class CompFunctionVector
 *
 * @brief Vector of functions, which can be distributed over the MPI workers
 *
 * @details The function with the index j belongs to the worker j modulo `mpi::wrk_size` (@ref mpi::my_func). Usually
 * only this worker has the trees, while the length of the vector and the metadata of the functions are the same on all
 * workers. The functions for this class work on one node after the other, for all functions at the same time. This
 * allows for matrix multiplications with all functions that have coefficients on the node.
 */
class CompFunctionVector : public std::vector<CompFunction<3>> {//LUCA: Why is this only defined for D=3? It should be defined for any D.
public:
    /**
     * @brief Construct a vector of functions without components
     * @param N Number of functions, their indices (@ref CompFunction::setRank) are set to 0, ..., N-1
     *
     * @details The present default MRA is used for @ref vecMRA.
     */
    CompFunctionVector(int N = 0);
    MultiResolutionAnalysis<3> *vecMRA; ///< MRA of the functions, not owned
    /// @brief Set the index of each function (@ref CompFunction::setRank) to its position in the vector
    void distribute();
};

/**
 * @brief Replace the functions by linear combinations of them, \f$ \phi_j \leftarrow \sum_i \phi_i U_{ij} \f$
 * @param[in,out] Phi Functions
 * @param[in] U Matrix, must be at least as large as the number of functions in both directions
 * @param prec Precision, see the function with separate output
 *
 * @warning Collective: with MPI all workers must call it. With several workers at least one bank is needed
 * (@ref Bank).
 */
void rotate(CompFunctionVector &Phi, const ComplexMatrix &U, double prec = -1.0);

/**
 * @brief Compute linear combinations of functions, \f$ \psi_j = \sum_i \phi_i U_{ij} \f$
 * @param[in] Phi Input functions, either all real or all complex, with one component
 * @param[in] U Matrix with at least as many rows as input functions and as many columns as output functions
 * @param[in,out] Psi Output functions, the length of the vector must be set. Can be the same object as the input
 * @param prec Absolute precision: nodes below those with a small wavelet norm are left out (negative: keep all nodes)
 *
 * @details The calculation runs over the nodes of the union of all grids. On each node the coefficients of all
 * functions are multiplied by the matrix. For real functions and a complex matrix, complex copies of the functions are
 * used and a warning is printed. The prefactors of the input functions must be 1. Aborts if a complex function is
 * marked as conjugated.
 *
 * With MPI each function must be present on the worker that owns it (@ref mpi::my_func with the position in the
 * vector). The metadata, e.g. the type, must be set on all workers. The nodes are then exchanged by the banks, and each
 * output function is constructed on its owner.
 *
 * @warning Collective: with MPI all workers must call it. With several workers at least one bank is needed
 * (@ref Bank).
 *
 * @warning The functions must not contain generated nodes, see @ref FunctionTree::deleteGenerated.
 */
void rotate(CompFunctionVector &Phi, const ComplexMatrix &U, CompFunctionVector &Psi, double prec = -1.0);

/**
 * @brief Store the coefficients of all functions that belong to this worker in the banks, node by node
 * @param[in] Phi Functions, only the first component is stored
 * @param[in] refTree Tree that contains the grids of all functions, e.g. from `mpi::allreduce_Tree_noCoeff`. The
 * indices of its nodes are the identifiers of the nodes in the banks, so it must be the same on all workers
 * @param[in,out] account Account for the data, see @ref BankAccount::put_nodedata
 * @param sizes Number of coefficients for each node (zero or negative: only the wavelet coefficients, for root nodes
 * all coefficients)
 *
 * @warning The functions must not contain generated nodes, see @ref FunctionTree::deleteGenerated.
 */
void save_nodes(CompFunctionVector &Phi, mrcpp::FunctionTree<3, double> &refTree, BankAccount &account, int sizes = -1);

/**
 * @brief Multiply several real functions by an analytic function f
 * @param[in,out] Phi Functions with one component, all real. Their grids can be changed
 * @param[in] f Analytic function
 * @param prec Relative precision to crop the input functions after they were refined, should be positive. It is not
 * used for the products, and only relevant with several workers
 * @param[in,out] Func Null pointer, or a representation of f as a real function. It is intended to be used instead of
 * evaluating f on all nodes that it contains
 * @param nrefine Maximum number of times that the grids of the input functions are refined where f is too narrow for
 * them (@ref AnalyticAdaptor)
 * @param all True: compute all products on all workers, false: only on the owner of each function
 *
 * @details The functions are multiplied at the quadrature points of each node. Each product has the grid of its input
 * function, possibly refined as described for @p nrefine. There is no further adaptive refinement. Aborts for complex
 * functions.
 *
 * With MPI each function must be present on the worker that owns it (@ref mpi::my_func with the position in the
 * vector). The metadata, e.g. the type, must be set on all workers.
 *
 * @return Products
 *
 * @warning Collective: with MPI all workers must call it. With several workers at least one bank is needed
 * (@ref Bank).
 *
 * @warning With several workers the coefficients of @p Func are moved to the banks
 * (@ref FunctionTree::saveNodesAndRmCoeff), and it cannot be used for other calculations afterwards.
 *
 * @warning The function is evaluated by several threads at the same time. It must not change common data without
 * protection.
 */
CompFunctionVector multiply(CompFunctionVector &Phi, RepresentableFunction<3> &f, double prec = -1.0, CompFunction<3> *Func = nullptr, int nrefine = 1, bool all = false);

/**
 * @brief Set the default MRA for all three-dimensional functions
 * @param[in] MRA Pointer to the MRA, not owned. It must exist as long as functions are used
 *
 * @details All new trees of a @ref CompFunction use this MRA. With MPI it must be set before @ref mpi::initialize.
 */
void SetdefaultMRA(MultiResolutionAnalysis<3> *MRA);

/**
 * @brief Compute the scalar products of pairs of functions
 * @param[in,out] Bra First functions, their complex conjugates are used. Functions that do not belong to this worker
 * are deleted
 * @param[in] Ket Second functions, with the same length and distribution as the first ones
 *
 * @details With MPI each function must be present only on the worker that owns it (@ref mpi::my_func with the position
 * in the vector). The metadata, e.g. the type, must be set on all workers.
 *
 * @return Vector with the scalar products of functions with the same position, the same on all workers
 *
 * @warning Collective: with MPI all workers must call it.
 */
ComplexVector dot(CompFunctionVector &Bra, CompFunctionVector &Ket);

/**
 * @brief Compute the matrix for the symmetric (Loewdin) orthonormalization
 * @param[in] Phi Functions, must be linearly independent
 *
 * @details The matrix can be used in `rotate` to get orthonormal functions.
 *
 * @return Inverse square root of the overlap matrix
 *
 * @warning Collective: with MPI all workers must call it. With several workers at least one bank is needed
 * (@ref Bank).
 */
ComplexMatrix calc_lowdin_matrix(CompFunctionVector &Phi);

/**
 * @brief Compute the overlap matrix of functions, \f$ S_{ij} = \langle \phi_i | \phi_j \rangle \f$
 * @param[in] BraKet Functions with one component, either all real or all complex
 *
 * @details The prefactors are included. Elements are zero if `n1` is different for the two functions and not zero for
 * one of them (@ref CompFunctionData).
 *
 * With MPI each function must be present on the worker that owns it (@ref mpi::my_func with the position in the
 * vector). The metadata, e.g. the type, must be set on all workers.
 *
 * @return Overlap matrix, the same on all workers
 *
 * @warning Collective: with MPI all workers must call it. With several workers at least one bank is needed
 * (@ref Bank).
 *
 * @warning The functions must not contain generated nodes, see @ref FunctionTree::deleteGenerated.
 */
ComplexMatrix calc_overlap_matrix(CompFunctionVector &BraKet);

/**
 * @brief Compute the overlap matrix between two sets of functions, \f$ S_{ij} = \langle B_i | K_j \rangle \f$
 * @param[in] Bra Functions B with one component, their complex conjugates are used
 * @param[in] Ket Functions K with one component
 *
 * @details The prefactors are included. Elements are zero if `n1` is different for the two functions and not zero for
 * one of them (@ref CompFunctionData). The functions of each set must be either all real or all complex.
 *
 * With MPI each function must be present on the worker that owns it (@ref mpi::my_func with the position in the
 * vector). The metadata, e.g. the type, must be set on all workers.
 *
 * @return Overlap matrix, the same on all workers
 *
 * @warning Collective: with MPI all workers must call it. With several workers at least one bank is needed
 * (@ref Bank).
 *
 * @warning The functions must not contain generated nodes, see @ref FunctionTree::deleteGenerated.
 */
ComplexMatrix calc_overlap_matrix(CompFunctionVector &Bra, CompFunctionVector &Ket);

/**
 * @brief Make functions orthogonal to all functions of another set
 * @param prec Precision of the projections that are subtracted
 * @param[in,out] Bra Functions to be changed
 * @param[in] Ket Other functions, must be orthogonal to each other, but not normalized
 *
 * @details The projections of each function onto all functions of the second set are computed with `rotate` and
 * subtracted. The prefactors of all functions must be 1.
 *
 * With MPI each function must be present on the worker that owns it (@ref mpi::my_func with the position in the
 * vector). The metadata, e.g. the type, must be set on all workers.
 *
 * @warning Collective: with MPI all workers must call it. With several workers at least one bank is needed
 * (@ref Bank).
 */
void orthogonalize(double prec, CompFunctionVector &Bra, CompFunctionVector &Ket);

} // namespace mrcpp
