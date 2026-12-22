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

#include <string>
#include <vector>

#include <Eigen/Core>

#include "MRCPP/config.h"

namespace mrcpp {

/**
 * @class MWFilter
 *
 * @brief Matrix of the multiwavelet transform between two neighbouring scales
 *
 * @details The filter relates the K = k+1 scaling functions \f$ \phi_i \f$ and wavelet functions \f$ \psi_i \f$ on the
 * unit interval to the scaling functions on its two halves (child 0 and child 1):
 * \f[
 *   \phi_i(x) = \sqrt{2} \sum_{j=0}^k \left[ H^0_{ij} \phi_j(2x) + H^1_{ij} \phi_j(2x-1) \right] , \qquad
 *   \psi_i(x) = \sqrt{2} \sum_{j=0}^k \left[ G^0_{ij} \phi_j(2x) + G^1_{ij} \phi_j(2x-1) \right]
 * \f]
 * This is also the definition of the wavelet functions, which MRCPP never constructs explicitly. They are orthogonal
 * to all polynomials of degree up to k. The four K x K blocks form the orthogonal matrix
 * \f[
 *   F = \begin{pmatrix} G^0 & G^1 \\ H^0 & H^1 \end{pmatrix}
 * \f]
 * With the scaling coefficients \f$ s_0, s_1 \f$ of the children, and the scaling and wavelet coefficients s and d of
 * the parent, the transforms in one dimension are
 * \f[
 *   \mathrm{Compression:} \quad s = H^0 s_0 + H^1 s_1 , \quad d = G^0 s_0 + G^1 s_1 , \qquad
 *   \mathrm{Reconstruction:} \quad s_c = (H^c)^T s + (G^c)^T d , \quad c = 0, 1
 * \f]
 *
 * A @ref MultiResolutionAnalysis gets the filter of its scaling basis from the @ref FilterCache. The nodes apply the
 * blocks one direction at a time, see @ref MWNode::mwTransform.
 *
 * @note In F, @ref apply and @ref applyInverse the wavelet part comes first, while the nodes store the scaling
 * coefficients first. The nodes use @ref getSubFilter, while @ref apply, @ref applyInverse,
 * @ref getCompressionSubFilter and @ref getReconstructionSubFilter are currently not used.
 */
class MWFilter final {
public:
    /**
     * @brief Construct the filter for a given scaling basis from the filter files
     * @param k Polynomial order, from 0 to `MaxOrder`
     * @param t Type of scaling basis (`Legendre` or `Interpol`)
     *
     * @details The files are read from the first of these directories that exists: the one in the environment variable
     * `MWFILTERS_DIR`, that of the MRCPP source, that of the installation. Aborts if the order or type is invalid, or
     * if a file cannot be opened.
     */
    MWFilter(int k, int t);

    /**
     * @brief Construct a filter from a given matrix
     * @param t Type of scaling basis (`Legendre` or `Interpol`)
     * @param[in] data The full matrix F, with 2K rows and columns
     *
     * @details The polynomial order follows from the number of columns. Aborts if it is larger than `MaxOrder`. An error is
     * printed if the type is unknown.
     */
    MWFilter(int t, const Eigen::MatrixXd &data);

    /**
     * @brief Compress each column of a matrix, multiplication with F from the left
     * @param[in,out] data Matrix with 2K rows, \f$ (s_0, s_1) \f$ is overwritten with \f$ (d, s) \f$
     *
     * @details Aborts if the number of rows is wrong.
     */
    void apply(Eigen::MatrixXd &data) const;

    /**
     * @brief Compress a vector, multiplication with F from the left
     * @param[in,out] data Vector of length 2K, \f$ (s_0, s_1) \f$ is overwritten with \f$ (d, s) \f$
     *
     * @details Aborts if the length is wrong.
     */
    void apply(Eigen::VectorXd &data) const;

    /**
     * @brief Reconstruct each column of a matrix, multiplication with the transpose of F from the left
     * @param[in,out] data Matrix with 2K rows, \f$ (d, s) \f$ is overwritten with \f$ (s_0, s_1) \f$
     *
     * @details Aborts if the number of rows is wrong.
     */
    void applyInverse(Eigen::MatrixXd &data) const;

    /**
     * @brief Reconstruct a vector, multiplication with the transpose of F from the left
     * @param[in,out] data Vector of length 2K, \f$ (d, s) \f$ is overwritten with \f$ (s_0, s_1) \f$
     *
     * @details Aborts if the length is wrong.
     */
    void applyInverse(Eigen::VectorXd &data) const;

    int getOrder() const { return this->order; } ///< @return Polynomial order k
    int getType() const { return this->type; }   ///< @return Type of scaling basis (`Legendre` or `Interpol`)

    const Eigen::MatrixXd &getFilter() const { return this->filter; } ///< @return The full matrix F

    /**
     * @brief Get one block of the filter, in the form needed by @ref math_utils::apply_filter
     * @param i Index of the block, from 0 to 3
     * @param oper Direction of the transform (`Compression`, the default, or `Reconstruction`)
     *
     * @details For coefficients c, @ref math_utils::apply_filter computes \f$ c^T M \f$ with the block M to the right. The
     * blocks are therefore transposed compared to the equations in the class description. The two bits of the index give the output and input:
     * - `Compression`: \f$ i = 2w + c \f$ for the contribution from child c to the scaling (w = 0) or wavelet (w = 1)
     *   part of the parent. The blocks are \f$ (H^0)^T, (H^1)^T, (G^0)^T, (G^1)^T \f$.
     * - `Reconstruction`: \f$ i = 2c + w \f$ for the contribution from the scaling or wavelet part of the parent to
     *   child c. The blocks are \f$ H^0, G^0, H^1, G^1 \f$.
     *
     * Aborts if one of the arguments is invalid.
     *
     * @return The K x K matrix
     */
    const Eigen::MatrixXd &getSubFilter(int i, int oper = 0) const;

    /**
     * @brief Get one block of the filter for compression, see @ref getSubFilter
     * @param i Index of the block, from 0 to 3
     * @return The K x K matrix
     */
    const Eigen::MatrixXd &getCompressionSubFilter(int i) const;

    /**
     * @brief Get one block of the filter for reconstruction, see @ref getSubFilter
     * @param i Index of the block, from 0 to 3
     * @return The K x K matrix
     */
    const Eigen::MatrixXd &getReconstructionSubFilter(int i) const;

protected:
    int type;  ///< Type of scaling basis (`Legendre` or `Interpol`)
    int order; ///< Polynomial order k
    int dim;   ///< Currently not used

    Eigen::MatrixXd filter; ///< Full MW-transformation matrix F
    Eigen::MatrixXd G0;     ///< Wavelet functions of the parent, child 0
    Eigen::MatrixXd G1;     ///< Wavelet functions of the parent, child 1
    Eigen::MatrixXd H0;     ///< Scaling functions of the parent, child 0
    Eigen::MatrixXd H1;     ///< Scaling functions of the parent, child 1
    // Transpose
    Eigen::MatrixXd G0t; ///< Transpose of @ref G0
    Eigen::MatrixXd G1t; ///< Transpose of @ref G1
    Eigen::MatrixXd H0t; ///< Transpose of @ref H0
    Eigen::MatrixXd H1t; ///< Transpose of @ref H1

private:
    /**
     * @brief Set the names of the filter files for the type and order of this filter
     * @param[in] lib Directory with the filter files
     */
    void setFilterPaths(const std::string &lib);

    /// @brief Copy the blocks and their transposes from the full matrix
    void fillFilterBlocks();

    /**
     * @brief Read the blocks for child 0 from file, and compute those for child 1 and the transposes
     *
     * @details The blocks for child 1 follow from the symmetry of the basis functions around the center of the interval:
     * - Legendre: \f$ H^1_{ij} = (-1)^{i+j} H^0_{ij} \f$ and \f$ G^1_{ij} = (-1)^{i+j+K} G^0_{ij} \f$
     * - Interpolating: \f$ H^1_{ij} = H^0_{k-i,k-j} \f$ and \f$ G^1_{ij} = (-1)^{i+K} G^0_{i,k-j} \f$
     */
    void generateBlocks();

    std::string H_path; ///< File with the block @ref H0
    std::string G_path; ///< File with the block @ref G0
};

} // namespace mrcpp
