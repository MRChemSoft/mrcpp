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

#include <iostream>
#include <complex>
#include <vector>
#include <cmath>

namespace mrcpp {

/**
 * @class JpowerIntegrals
 *
 * @brief Power integrals, used to construct the time evolution operator
 *
 * @details The power integrals for the distance l between two boxes and the parameter a > 0 are
 * \f[
 *   \widetilde J_m(l, a) = \frac{e^{i \pi (m-1) / 4}}{2 \pi (m+2)!}
 *   \int_{-\infty}^{\infty} \rho^m \exp \left( \rho \, l \, e^{i \pi / 4} - a \rho^2 \right) d \rho
 *   , \qquad m = 0, 1, 2, \ldots
 * \f]
 * For boxes of size h and the time t the parameter is \f$ a = t / h^2 \f$. The matrix elements of the
 * @ref TimeEvolutionOperator are series of these integrals, see @ref SchrodingerEvolution_CrossCorrelation.
 *
 * The integrals are computed by recursion:
 * \f[
 *   \widetilde J_0 = \frac{e^{-i \pi / 4}}{4 \sqrt{\pi a}} \exp \left( \frac{i l^2}{4a} \right) , \qquad
 *   \widetilde J_{m+1} = \frac{i}{2a (m+3)} \left( l \, \widetilde J_m + \frac{m}{m+2} \, \widetilde J_{m-1} \right)
 * \f]
 *
 * The @ref TimeEvolution_CrossCorrelationCalculator uses only the static function @ref calculate_J_power_integrals. An
 * object of this class stores the integrals for all distances at one scale. Such objects are currently not used.
 */
class JpowerIntegrals
{
public:
    /**
     * @brief Compute the integrals for all distances at one scale
     * @param a Parameter \f$ a > 0 \f$
     * @param scaling Scale n, the distances are \f$ |l| < 2^n \f$
     * @param M Largest order of the integrals
     * @param threshold Currently not used
     */
    JpowerIntegrals(double a, int scaling, int M, double threshold = 1.0e-15);
    //JpowerIntegrals(const JpowerIntegrals& other);

    
    int scaling; ///< Scale n, only stored
    /// Integrals for each distance, in the order \f$ l = 0, 1, \ldots, 2^n - 1, 1 - 2^n, \ldots, -2, -1 \f$
    std::vector<std::vector<std::complex<double>>> integrals;

    /**
     * @brief Get the integrals for one distance
     * @param index Distance l, \f$ |l| < 2^n \f$ (not checked)
     * @return Integrals \f$ \widetilde J_0, \widetilde J_1, \ldots \f$
     */
    std::vector<std::complex<double>> & operator[](int index);

    /**
     * @brief Compute the integrals for one distance
     * @param l Distance between the boxes
     * @param a Parameter \f$ a > 0 \f$
     * @param M Largest order of the integrals
     * @return The M+1 integrals \f$ \widetilde J_0, \ldots, \widetilde J_M \f$
     */
    static std::vector<std::complex<double>> calculate_J_power_integrals(int l, double a, int M);

private:
    /**
     * @brief Remove the integrals at the end of a vector that are negligible
     * @param[in,out] J Integrals
     * @param threshold Integrals are negligible if their real and imaginary part are smaller than this
     *
     * @note Currently not used.
     */
    void crop(std::vector<std::complex<double>> & J, double threshold);
};

} // namespace mrcpp
