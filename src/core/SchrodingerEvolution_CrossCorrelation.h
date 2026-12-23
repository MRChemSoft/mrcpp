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
 * @class SchrodingerEvolution_CrossCorrelation
 *
 * @brief Moments of products of Legendre scaling functions, used to construct the time evolution operator
 *
 * @details The matrix elements of the @ref TimeEvolutionOperator for the time t, between two boxes of size h with
 * distance l, can be written as a series of the power integrals \f$ \widetilde J_m \f$ (see @ref JpowerIntegrals):
 * \f[
 *   \int_0^1 \int_0^1 \phi_p(x) \, g(x-y+l) \, \phi_j(y) \, dx \, dy
 *   = \sum_{n=0}^{\infty} C^{2n}_{jp} \, \widetilde J_{2n+j+p}(l, a) , \qquad
 *   g(u) = \frac{1}{\sqrt{4 \pi i a}} \exp \left( \frac{i u^2}{4a} \right) , \quad a = \frac{t}{h^2}
 * \f]
 * This is the Taylor expansion of the kernel \f$ g(x-y+l) \f$ in x-y. The coefficients are the moments
 * \f[
 *   C^{2n}_{jp} = (m+1)(m+2) \int_0^1 \int_0^1 \phi_p(x) \, (x-y)^m \, \phi_j(y) \, dx \, dy , \qquad m = 2n+j+p
 * \f]
 * of the Legendre scaling functions. The moments with other powers are zero.
 *
 * This class reads the first @ref amount matrices from file and stores them. It is created by the
 * @ref TimeEvolutionOperator and used by the @ref TimeEvolution_CrossCorrelationCalculator. The calculator uses the
 * series where the kernel varies slowly within a box, and the matrices of @ref CrossCorrelation elsewhere.
 *
 * @note Implemented for Legendre scaling functions only.
 */
class SchrodingerEvolution_CrossCorrelation final
{
public:
    /**
     * @brief Read the matrices for a given polynomial order from file
     * @param amount Number of matrices
     * @param k Polynomial order, at least 1
     * @param t Type of scaling basis, must be `Legendre`
     *
     * @details The file is read from the first of these directories that exists: the one in the environment variable
     * `MWFILTERS_DIR`, that of the MRCPP source, that of the installation. Aborts if the order is invalid, if the file
     * cannot be opened, or if it contains fewer matrices than requested.
     */
    SchrodingerEvolution_CrossCorrelation(int amount, int k, int t);
    //SchrodingerEvolution_CrossCorrelation(int t, const Eigen::MatrixXd &ldata, const Eigen::MatrixXd &rdata);

    int getType() const { return this->type; }     ///< @return Type of scaling basis
    int getOrder() const { return this->order; }   ///< @return Polynomial order k
    int getAmount() const { return this->amount; } ///< @return Number of matrices

    const std::vector<Eigen::MatrixXd> &getMatrix() const { return this->Matrix; } ///< @return All matrices, see @ref Matrix
    
//protected:
    int type;   ///< Type of scaling basis
    int order;  ///< Polynomial order k
    int amount; ///< Number of matrices

    std::vector<Eigen::MatrixXd> Matrix; ///< Element n holds \f$ C^{2n}_{jp} \f$ in row p and column j

//private:
    /**
     * @brief Set the name of the file for the type of scaling basis
     * @param[in] lib Directory with the filter files
     */
    void setCCCPath(const std::string &lib);

    /**
     * @brief Read the matrices from file
     *
     * @details The file starts with a description as text, followed by the number and size of the matrices and all their
     * elements. Only the first @ref amount matrices are kept, and of these the part for polynomials up to order k.
     */
    void readCCCBin();

    std::string path; ///< File with the matrices
};

} // namespace mrcpp
