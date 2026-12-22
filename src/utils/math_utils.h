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
#include <Eigen/Eigenvalues>

#include "MRCPP/mrcpp_declarations.h"

using IntVector = Eigen::VectorXi;        ///< Vector of integers
using DoubleVector = Eigen::VectorXd;     ///< Vector of real numbers
using ComplexVector = Eigen::VectorXcd;   ///< Vector of complex numbers

using IntMatrix = Eigen::MatrixXi;        ///< Matrix of integers
using DoubleMatrix = Eigen::MatrixXd;     ///< Matrix of real numbers
using ComplexMatrix = Eigen::MatrixXcd;   ///< Matrix of complex numbers

using ComplexDouble = std::complex<double>; ///< Complex number with double precision

namespace mrcpp {
/// @brief Mathematical functions: combinatorics, tensor products, matrix norms and diagonalization
namespace math_utils {

/**
 * @brief Compute the binomial coefficient n! / ((n-j)! j!)
 * @param n Upper number, not negative
 * @param j Lower number, from 0 to n
 *
 * @return Binomial coefficient. For other arguments an error message is printed and 1 is returned
 */
double binomial_coeff(int n, int j);

/**
 * @brief Compute all binomial coefficients of a given order
 * @param order Upper number n
 * @return Vector with the n+1 coefficients for j = 0, ..., n
 */
Eigen::VectorXd get_binomial_coefs(unsigned int order);

/**
 * @brief Compute the factorial n!
 * @param n Integer, aborts if it is negative
 * @return Factorial as floating point number
 */
double factorial(int n);

/**
 * @brief Compute the integer power m^e by repeated multiplication
 * @param m Base
 * @param e Exponent, aborts if it is negative
 * @return Power, 1 for e = 0
 */
int ipow(int m, int e);

/**
 * @brief Compute the tensor product (Kronecker product) of two matrices
 * @param[in] A First matrix
 * @param[in] B Second matrix
 * @return Matrix of the blocks \f$ A_{ij} B \f$
 *
 * @note Currently not used.
 */
Eigen::MatrixXd tensor_product(const Eigen::MatrixXd &A, const Eigen::MatrixXd &B);

/**
 * @brief Compute the tensor product of a matrix and a column vector
 * @param[in] A Matrix, with as many rows as @p B has elements
 * @param[in] B Vector
 * @return Matrix of the blocks \f$ B_i A \f$, one below the other
 *
 * @note Currently not used.
 */
Eigen::MatrixXd tensor_product(const Eigen::MatrixXd &A, const Eigen::VectorXd &B);

/**
 * @brief Compute the tensor product of a column vector and a matrix
 * @param[in] A Vector
 * @param[in] B Matrix, with as many columns as @p A has elements
 * @return Matrix of the blocks \f$ A_i B \f$, one below the other
 *
 * @note Currently not used.
 */
Eigen::MatrixXd tensor_product(const Eigen::VectorXd &A, const Eigen::MatrixXd &B);

/**
 * @brief Compute the tensor product of a column vector and a row vector
 * @param[in] A Column vector
 * @param[in] B Row vector
 * @return Matrix with the elements \f$ A_i B_j \f$
 *
 * @note Currently not used.
 */
Eigen::MatrixXd tensor_product(const Eigen::VectorXd &A, const Eigen::VectorXd &B);

/**
 * @brief Compute the tensor product of a vector with itself, as a vector
 * @param[in] A Vector with n elements
 * @param[out] B Vector with the elements \f$ B_{i n + j} = A_i A_j \f$, must have the size \f$ n^2 \f$
 *
 * @note Currently not used.
 */
void tensor_self_product(const Eigen::VectorXd &A, Eigen::VectorXd &B);

/**
 * @brief Tensor product of a vector with itself, as a matrix
 * @param[in] A Vector with n elements
 * @param[out] B Matrix, must have the size n x n
 *
 * @note Currently not used.
 */
void tensor_self_product(const Eigen::VectorXd &A, Eigen::MatrixXd &B);

/**
 * @brief Compute the infinity norm of a matrix, the largest sum of absolute values in a row
 * @param[in] M Matrix
 * @return Infinity norm
 */
double matrix_norm_inf(const Eigen::MatrixXd &M);

/**
 * @brief Compute the one-norm of a matrix, the largest sum of absolute values in a column
 * @param[in] M Matrix
 * @return One-norm
 */
double matrix_norm_1(const Eigen::MatrixXd &M);

/**
 * @brief Compute the Frobenius norm of a matrix, the square root of the sum of all squared elements
 * @param[in] M Matrix
 * @return Frobenius norm. It is an upper bound of the two-norm (the largest singular value)
 */
double matrix_norm_2(const Eigen::MatrixXd &M);

/**
 * @brief Apply a filter matrix to the first direction of a set of coefficients, and rotate the directions
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param[in,out] out Output coefficients, \f$ (k+1)^D \f$ elements
 * @param[in] in Input coefficients, \f$ (k+1)^D \f$ elements. The index of the first direction runs fastest
 * @param[in] filter Filter matrix of size (k+1) x (k+1)
 * @param kp1 Number of scaling functions per direction, k+1
 * @param kp1_dm1 Number of coefficients for the other directions, \f$ (k+1)^{D-1} \f$
 * @param fac If zero, the output is overwritten, otherwise the result is added to it
 *
 * @details With the input written as a matrix with k+1 rows, the function computes
 * \f[
 *   out = in^T \, filter
 * \f]
 * The transformed direction becomes the last one in the output. After D calls, one for each direction, the original
 * order is restored.
 *
 * @note The result is not multiplied with @p fac.
 */
template <typename T> void apply_filter(T *out, T *in, const Eigen::MatrixXd &filter, int kp1, int kp1_dm1, double fac);

/**
 * @brief Expand one-dimensional coefficients of a separable function into a D-dimensional tensor product
 * @param dim Spatial dimension D
 * @param dir Direction that is already done, the recursion starts with 0
 * @param kp1 Number of scaling functions per direction, k+1
 * @param kp1_d Number of coefficients in the product, \f$ (k+1)^D \f$
 * @param[in] primitive One-dimensional coefficients, one column for each direction
 * @param[in,out] expanded Product with \f$ (k+1)^D \f$ elements. The first direction runs fastest
 *
 * @details The function works in place to avoid temporary arrays: the result of the previous directions stands in the
 * last elements of @p expanded. Before the first call, the last k+1 elements must be set to the coefficients of
 * direction 0.
 *
 * @note Currently not used.
 */
void tensor_expand_coefs(int dim, int dir, int kp1, int kp1_d, const Eigen::MatrixXd &primitive, Eigen::VectorXd &expanded);

/**
 * @brief Expand one-dimensional points into a two-dimensional grid of all combinations
 * @param kp1 Number of points per direction
 * @param[in] primitive One-dimensional points, one row for each direction
 * @param[out] expanded Grid with one point per column, must have the size 2 x kp1^2. The first direction runs fastest
 */
void tensor_expand_coords_2D(int kp1, const Eigen::MatrixXd &primitive, Eigen::MatrixXd &expanded);

/**
 * @brief Expand one-dimensional points into a three-dimensional grid of all combinations
 * @param kp1 Number of points per direction
 * @param[in] primitive One-dimensional points, one row for each direction
 * @param[out] expanded Grid with one point per column, must have the size 3 x kp1^3. The first direction runs fastest
 */
void tensor_expand_coords_3D(int kp1, const Eigen::MatrixXd &primitive, Eigen::MatrixXd &expanded);

/**
 * @brief Compute the power A^b of a Hermitian matrix
 * @param[in] A Hermitian matrix
 * @param b Exponent
 *
 * @details The matrix is diagonalized, the eigenvalues are raised to the given power, and the result is transformed
 * back. Eigenvalues with an absolute value below `MachineZero` give zero, also for negative exponents.
 *
 * @return Matrix A^b
 *
 * @warning If b is not an integer, the matrix must not have negative eigenvalues.
 */
ComplexMatrix hermitian_matrix_pow(const ComplexMatrix &A, double b);

/**
 * @brief Compute the eigenvalues and eigenvectors of a Hermitian matrix
 * @param[in] A Hermitian matrix
 * @param[out] diag Eigenvalues in increasing order
 * @return Unitary matrix U with the eigenvectors as columns, \f$ A = U \, diag \, U^\dagger \f$
 */
ComplexMatrix diagonalize_hermitian_matrix(const ComplexMatrix &A, DoubleVector &diag);

/**
 * @brief Diagonalize a block on the diagonal of a matrix
 * @param[in,out] M Matrix, the block must be Hermitian. It is replaced by the diagonal matrix of its eigenvalues
 * @param[in,out] U Matrix of the same size. The same block is replaced by the eigenvectors, as columns
 * @param nstart Index of the first row and column of the block
 * @param nsize Size of the block
 *
 * @details The other elements of both matrices are not changed, also not the elements of M that couple the block to the
 * rest.
 */
void diagonalize_block(ComplexMatrix &M, ComplexMatrix &U, int nstart, int nsize);

/**
 * @brief Compute the Cartesian product A x B, all pairs with one element of each vector
 * @tparam T Type of the elements
 * @param A First vector
 * @param B Second vector
 * @return Vector of pairs, the element of B runs fastest
 */
template <class T> std::vector<std::vector<T>> cartesian_product(std::vector<T> A, std::vector<T> B);

/**
 * @brief Extend each tuple of a list with each element of a vector
 * @tparam T Type of the elements
 * @param l_A List of tuples
 * @param B Vector with the new elements
 * @return List of the longer tuples, the element of B runs fastest
 */
template <class T> std::vector<std::vector<T>> cartesian_product(std::vector<std::vector<T>> l_A, std::vector<T> B);

/**
 * @brief Compute the Cartesian product of a vector with itself, a x a x ... x a
 * @tparam T Type of the elements
 * @param a Vector
 * @param dim Number of factors, 1 or larger
 * @return List of all tuples with @p dim elements, the last element runs fastest
 */
template <class T> std::vector<std::vector<T>> cartesian_product(std::vector<T> a, int dim);

/**
 * @brief Compute the distance between two points
 * @tparam D Spatial dimension (1, 2, or 3)
 * @param[in] a First point
 * @param[in] b Second point
 * @return Euclidean distance
 */
template <int D> double calc_distance(const Coord<D> &a, const Coord<D> &b);

} // namespace math_utils
} // namespace mrcpp
