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
 * @class CrossCorrelation
 *
 * @brief Cross-correlation coefficients of the scaling functions, used to construct convolution operators
 *
 * @details The matrix elements of a convolution with a kernel g, between two boxes with distance l at the same scale,
 * are (in units of the box size)
 * \f[
 *   \int_0^1 \int_0^1 \phi_i(x) \, g(x-y+l) \, \phi_j(y) \, dx \, dy
 *   = \sum_{p=0}^{2k+1} \left[ L_{ij,p} \, g^{l-1}_p + R_{ij,p} \, g^l_p \right] , \qquad
 *   g^l_p = \int_0^1 \Phi_p(z) \, g(z+l) \, dz
 * \f]
 * Here \f$ \phi_i \f$ are the scaling functions of order k, and \f$ \Phi_p \f$ those of order 2k+1 and the same type. The
 * two-dimensional integrals are thus reduced to the scaling coefficients \f$ g^l_p \f$ of the one-dimensional kernel in
 * two neighbouring boxes. The matrices do not depend on the kernel:
 * \f[
 *   L_{ij,p} = \int_0^1 \Phi_p(z) \int_0^z \phi_i(x) \, \phi_j(x-z+1) \, dx \, dz , \qquad
 *   R_{ij,p} = \int_0^1 \Phi_p(z) \int_z^1 \phi_i(x) \, \phi_j(x-z) \, dx \, dz
 * \f]
 * The relation is exact, because the inner integrals are polynomials in z of degree up to 2k+1.
 *
 * With K = k+1, both matrices have \f$ K^2 \f$ rows and 2K columns. The row index is iK + j, the column index p.
 *
 * The matrices are used by the @ref CrossCorrelationCalculator and the @ref TimeEvolution_CrossCorrelationCalculator,
 * which get them from the @ref CrossCorrelationCache.
 */
class CrossCorrelation final {
public:
    /**
     * @brief Construct the matrices for a given scaling basis from the filter files
     * @param k Polynomial order, from 1 to `MaxOrder`
     * @param t Type of scaling basis (`Legendre` or `Interpol`)
     *
     * @details The files are read from the first of these directories that exists: the one in the environment variable
     * `MWFILTERS_DIR`, that of the MRCPP source, that of the installation. Aborts if the order or type is invalid, or
     * if a file cannot be opened.
     */
    CrossCorrelation(int k, int t);

    /**
     * @brief Construct from given matrices
     * @param t Type of scaling basis (`Legendre` or `Interpol`)
     * @param[in] ldata The left matrix L, with \f$ K^2 \f$ rows and 2K columns
     * @param[in] rdata The right matrix R, with \f$ K^2 \f$ rows and 2K columns
     *
     * @details The polynomial order follows from the number of columns. Aborts if the order is not from 1 to `MaxOrder`,
     * or if the matrices have a different number of columns. An error is printed if the type is unknown.
     */
    CrossCorrelation(int t, const Eigen::MatrixXd &ldata, const Eigen::MatrixXd &rdata);

    int getType() const { return this->type; }                        ///< @return Type of scaling basis (`Legendre` or `Interpol`)
    int getOrder() const { return this->order; }                      ///< @return Polynomial order k
    const Eigen::MatrixXd &getLMatrix() const { return this->Left; }  ///< @return The left matrix L
    const Eigen::MatrixXd &getRMatrix() const { return this->Right; } ///< @return The right matrix R

protected:
    int type;  ///< Type of scaling basis (`Legendre` or `Interpol`)
    int order; ///< Polynomial order k

    Eigen::MatrixXd Left;  ///< Left matrix L, for the kernel in box l-1
    Eigen::MatrixXd Right; ///< Right matrix R, for the kernel in box l

private:
    /**
     * @brief Set the names of the files for the type and order of this object
     * @param[in] lib Directory with the filter files
     */
    void setCCCPaths(const std::string &lib);

    /// @brief Read both matrices from file, elements with absolute value below `MachinePrec` are set to zero
    void readCCCBin();

    std::string L_path; ///< File with the left matrix
    std::string R_path; ///< File with the right matrix
};

} // namespace mrcpp
