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

class CompFunctionVector;

template <int D> struct CompFunctionData {
    // additional data that describe the overall multicomponent function (defined by user):
    // occupancy, quantum number, norm, etc.
    int Ncomp{0}; // number of components defined
    int rank{-1}; // rank (index) if part of a vector
    int conj{0};  // soft conjugate (all components)
    int CompFn1{0};
    int CompFn2{0};
    int isreal{0};    // trees are defined for T=double
    int iscomplex{0}; // trees are defined for T=DoubleComplex
    double CompFd1{0.0};
    double CompFd2{0.0};
    double CompFd3{0.0};
    // additional data that describe each component (defined by user):
    // occupancy, quantum number, norm, etc.
    // Note: defined with fixed size to ease copying and MPI send
    int n1[4]{0, 0, 0, 0}; // 0: neutral. otherwise different values are orthogonal to each other (product = 0)
    int n2[4]{0, 0, 0, 0};
    int n3[4]{0, 0, 0, 0};
    int n4[4]{0, 0, 0, 0};
    // multiplicative scalar for the function. So far only actively used to take care of imag factor in momentum operator.
    ComplexDouble c1[4]{{1.0, 0.0}, {1.0, 0.0}, {1.0, 0.0}, {1.0, 0.0}};
    double d1[4]{0.0, 0.0, 0.0, 0.0};
    double d2[4]{0.0, 0.0, 0.0, 0.0};
    double d3[4]{0.0, 0.0, 0.0, 0.0};
    // used for storage on disk
    int type{0};
    int order{1};
    int scale{0};
    int depth{0};
    int boxes[3] = {0, 0, 0};
    int corner[3] = {0, 0, 0};

    CompFunctionVector *Vec = {nullptr};

    // used internally
    int shared{0};
    int Nchunks[4]{0, 0, 0, 0}; // number of chunks of each component tree
};

template <int D> class TreePtr final {
public:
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
    CompFunctionData<D> data;
    int &Ncomp = data.Ncomp;         // number of components defined
    int &rank = data.rank;           // rank (index) if part of a vector
    int &conj = data.conj;           // soft conjugate
    int &isreal = data.isreal;       // T=double
    int &iscomplex = data.iscomplex; // T=DoubleComplex
    int &share = data.shared;
    int *Nchunks = data.Nchunks;

    bool is_shared = false;
    friend class CompFunction<D>;

protected:
    FunctionTree<D, double> *real[4];        // Real function
    FunctionTree<D, ComplexDouble> *cplx[4]; // Complex function
    SharedMemory<double> *shared_mem_real;
    SharedMemory<ComplexDouble> *shared_mem_cplx;
};

template <int D> class CompFunction {
public:
    CompFunction(MultiResolutionAnalysis<D> &mra);
    CompFunction();
    CompFunction(int n1);
    CompFunction(int n1, bool share);
    CompFunction(const CompFunctionData<D> &indata, bool alloc = false);
    CompFunction(const CompFunction<D> &compfunc);
    CompFunction(CompFunction<D> &&compfunc);
    CompFunction<D> &operator=(const CompFunction<D> &compfunc);
    CompFunction(const CompFunction<D> &compfunc, int comp);
    virtual ~CompFunction() = default;

    FunctionTree<D, double> **CompD;        //  = func_ptr->real so that we can use name CompD instead of func_ptr.real
    FunctionTree<D, ComplexDouble> **CompC; // = func_ptr->cplx

    std::string name;

    // additional data that describe each component (defined by user):
    CompFunctionData<D> data() const { return func_ptr->data; }
    int Ncomp() const { return func_ptr->data.Ncomp; }         // number of components defined
    int rank() const { return func_ptr->data.rank; }           // rank (index) if part of a vector
    int conj() const { return func_ptr->data.conj; }           // soft conjugate
    int isreal() const { return func_ptr->data.isreal; }       // T=double
    int iscomplex() const { return func_ptr->data.iscomplex; } // T=DoubleComplex
    void defreal() { func_ptr->data.isreal = 1;                // define as real
                     func_ptr->data.iscomplex = 0;}
    void defcomplex() { func_ptr->data.isreal = 0;             // define as complex
                        func_ptr->data.iscomplex = 1;}
    int share() const { return func_ptr->data.shared; }
    int *Nchunks() const { return func_ptr->data.Nchunks; } // number of chunks of each component tree
    ComplexDouble getFac() const { return func_ptr->data.c1[0]; } // returns the overall multiplicative factor
    void setFac(ComplexDouble fac) { func_ptr->data.c1[0] = fac; } // sets the overall multiplicative
    CompFunction paramCopy(bool alloc = false) const;
    ComplexDouble integrate() const;

    /**
     * @brief Integrate over half of the space
     * @param dim Dimension along which to split
     * @param positiveSide If true, integrate over the positive side (x>0 if dim=0)
     * @return Resulting integral
     */
    ComplexDouble integrateSide(int dim, bool positiveSide) const;  //LUCA: This should rather become a utility function instead of being a member function, as it is not required for the "exsistence" of the CompFunction, but only a specific operation on it.
    double norm() const;
    double getSquareNorm() const;
    void calcSquareNorm(); // should normally not be necessary, as trees should already have norms
    void alloc(int nalloc = 1, bool zero = true);
    void alloc_comp(int i = 0); // allocate one specific component
    void setReal(FunctionTree<D, double> *tree, int i = 0);
    void setCplx(FunctionTree<D, ComplexDouble> *tree, int i = 0);
    void setRank(int i) { func_ptr->rank = i; };
    void setNcomp(int i) {func_ptr->data.Ncomp = i;};
    const int getRank() const { return func_ptr->rank; };
    void add(ComplexDouble c, CompFunction<D> inp);

    int crop(double prec, bool absPrec = true);
    void rescale(ComplexDouble c);
    void free(bool del = true);
    int getSizeNodes() const;
    int getNNodes() const;
    void flushMRAData();
    void flushFuncData();
    CompFunctionData<D> getFuncData() const;
    FunctionTree<D, double> &real(int i = 0);
    FunctionTree<D, ComplexDouble> &complex(int i = 0);
    const FunctionTree<D, double> &real(int i = 0) const;
    const FunctionTree<D, ComplexDouble> &complex(int i = 0) const;

    // NB: All below should be revised. Now only for backwards compatibility to ComplexFunction class

    bool hasReal() const { return isreal(); }
    bool hasImag() const { return iscomplex(); }
    bool isShared() const { return share(); }
    bool conjugate() const { return conj(); }
    void dagger();
    FunctionTree<D, double> &imag(int i = 0);             // does not make sense now
    const FunctionTree<D, double> &imag(int i = 0) const; // does not make sense now
    std::shared_ptr<mrcpp::TreePtr<D>> func_ptr;
    void upgradeToComplex();
};

template <int D> void CopyToComplex(CompFunction<D> &out, const CompFunction<D> &inp);
template <int D> void deep_copy(CompFunction<D> *out, const CompFunction<D> &inp);
template <int D> void deep_copy(CompFunction<D> &out, const CompFunction<D> &inp);
template <int D> void add(CompFunction<D> &out, ComplexDouble a,
                          CompFunction<D> inp_a, ComplexDouble b,
                          CompFunction<D> inp_b, double prec, bool conjugate = false);
template <int D> void linear_combination(CompFunction<D> &out, const std::vector<ComplexDouble> &c,
                                         std::vector<CompFunction<D>> &inp, double prec, bool conjugate = false);
template <int D> void multiply(CompFunction<D> &out, CompFunction<D> inp_a, CompFunction<D> inp_b,
                               double prec, bool absPrec = false, bool useMaxNorms = false, bool conjugate = false);
template <int D> void multiply(double prec, CompFunction<D> &out, double coef, CompFunction<D> inp_a,
                               CompFunction<D> inp_b, int maxIter = -1, bool absPrec = false, bool useMaxNorms = false,
                               bool conjugate = false);
template <int D> void multiply(CompFunction<D> &out, CompFunction<D> inp_a,
                               CompFunction<D> inp_b, bool absPrec = false,
                               bool useMaxNorms = false, bool conjugate = false);
template <int D> void multiply(CompFunction<D> &out, CompFunction<D> &inp_a,
                               RepresentableFunction<D, double> &f, double prec,
                               int nrefine = 0, bool conjugate = false);
template <int D> void multiply(CompFunction<D> &out, CompFunction<D> &inp_a,
                               RepresentableFunction<D, ComplexDouble> &f,
                               double prec, int nrefine = 0, bool conjugate = false);
template <int D> void multiply(CompFunction<D> &out, FunctionTree<D, double> &inp_a,
                               RepresentableFunction<D, double> &f, double prec, int nrefine = 0,
                               bool conjugate = false);
template <int D> void multiply(CompFunction<D> &out, FunctionTree<D, ComplexDouble> &inp_a,
                               RepresentableFunction<D, ComplexDouble> &f, double prec, int nrefine = 0,
                               bool conjugate = false);
template <int D> void make_density(CompFunction<D> &out, CompFunction<D> inp, double prec, std::vector<bool> contrib = std::vector<bool>(4, true));
template <int D> ComplexDouble dot(CompFunction<D> bra, CompFunction<D> ket);
template <int D> double node_norm_dot(CompFunction<D> bra, CompFunction<D> ket);
void project(CompFunction<3> &out, std::function<double(const Coord<3> &r)> f, double prec); //LUCA Why is this only defined for D=3? It should be defined for any D.
void project_real(CompFunction<3> &out, std::function<double(const Coord<3> &r)> f, double prec); //overload of project is not always recognized by the compiler
void project(CompFunction<3> &out, std::function<ComplexDouble(const Coord<3> &r)> f, double prec);
void project_cplx(CompFunction<3> &out, std::function<ComplexDouble(const Coord<3> &r)> f, double prec); //overload of project is not always recognized by the compiler
template <int D> void project(CompFunction<D> &out, RepresentableFunction<D, double> &f, double prec);
template <int D> void project(CompFunction<D> &out, RepresentableFunction<D, ComplexDouble> &f, double prec);
template <int D> void orthogonalize(double prec, CompFunction<D> &Bra, CompFunction<D> &Ket);
template <int D>     void apply_gamma(CompFunction<D> &inp, int index);
void normalize_spinor(CompFunction<3> &inp, double prec);

class CompFunctionVector : public std::vector<CompFunction<3>> {//LUCA: Why is this only defined for D=3? It should be defined for any D.
public:
    CompFunctionVector(int N = 0, int Ncomp = 1);
    MultiResolutionAnalysis<3> *vecMRA;
    void distribute();
    void setNcomp(int Ncomp = 1);
    int getNcomp() const { return Ncomponents; };
    void free(bool del = true);
    void push_back(CompFunction<3> &compfunc) {
        compfunc.func_ptr->data.Vec = this;
        std::vector<CompFunction<3>>::push_back(compfunc);
    }
protected:
    int Ncomponents = 0; // shows the max number of components among all elements of the vector
};

// shallow copy one component (comp_Psi) of a CompFunctionVector (Psi) into another component (comp_Phi)
// of another CompFunctionVector (Phi)
void copyComponent(CompFunctionVector &Phi, CompFunctionVector &Psi, int comp_Phi = 0, int comp_Psi = 0);
void initComp(CompFunctionVector &Phi, int Ncomp);
void rotate(CompFunctionVector &Phi, const ComplexMatrix &U, double prec = -1.0);
void rotate(CompFunctionVector &Phi, const ComplexMatrix &U, CompFunctionVector &Psi, double prec = -1.0);
void save_nodes(CompFunctionVector &Phi, mrcpp::FunctionTree<3, double> &refTree, BankAccount &account, int sizes = -1);
CompFunctionVector multiply(CompFunctionVector &Phi, RepresentableFunction<3> &f, double prec = -1.0, CompFunction<3> *Func = nullptr, int nrefine = 1, bool all = false);
void SetdefaultMRA(MultiResolutionAnalysis<3> *MRA);
ComplexVector dot(CompFunctionVector &Bra, CompFunctionVector &Ket);
ComplexMatrix calc_lowdin_matrix(CompFunctionVector &Phi);
ComplexMatrix calc_overlap_matrix(CompFunctionVector &BraKet);
ComplexMatrix calc_overlap_matrix(CompFunctionVector &Bra, CompFunctionVector &Ket);
void orthogonalize(double prec, CompFunctionVector &Bra, CompFunctionVector &Ket);
ComplexMatrix calc_kramers_overlap_matrix(CompFunctionVector &bra, CompFunctionVector &ket);
} // namespace mrcpp
