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

#include "TreeCalculator.h"
#include "core/CrossCorrelationCache.h"
#include "core/SchrodingerEvolution_CrossCorrelation.h"
#include "functions/JpowerIntegrals.h"

#include <vector>

namespace mrcpp {

/** @class TimeEvolution_CrossCorrelationCalculator
 *
 * @brief Calculator of the operator tree of a TimeEvolutionOperator
 *
 * @details A scaling block of \f$ \exp(i t \partial_x^2) \f$ with translation \f$ l \f$ is the series
 * \f[
 *   \left[ \sigma_l^{\mathfrak n} \right]_{pj}
 *   =
 *   \sum_{k = 0}^{\infty}
 *   C_{jp}^{2k}
 *   \widetilde J_{2k + j + p}(l, a)
 *   ,
 * \f]
 * where \f$ a = t / h^2 \f$ for boxes of length \f$ h \f$, the matrices \f$ C^{2k} \f$ come from
 * SchrodingerEvolution_CrossCorrelation and the integrals \f$ \widetilde J_m \f$ from JpowerIntegrals.
 * Where the kernel turns too fast across a box, the series loses accuracy and the block is computed
 * from the Legendre coefficients of the kernel instead.
 */
class TimeEvolution_CrossCorrelationCalculator final : public TreeCalculator<2, ComplexDouble> {
public:
    /// @param[in] time: the time step \f$ t \f$ of the semigroup \f$ \exp(i t \partial_x^2) \f$.
    /// @param[in] max_Jpower: highest power integral \f$ \widetilde J_m \f$ kept in the expansion.
    /// @param[in] cross_correlation: the matrices \f$ C^{2k} \f$ of the expansion.
    /// @details The power integrals are computed node by node, only for the translations
    /// each node needs.
    TimeEvolution_CrossCorrelationCalculator(double time, int max_Jpower, SchrodingerEvolution_CrossCorrelation *cross_correlation);

    void calcNode(MWNode<2, ComplexDouble> &node) override;

    void applyCcc(MWNode<2, ComplexDouble> &node);

private:
    double time;
    int max_Jpower;
    SchrodingerEvolution_CrossCorrelation *cross_correlation;

    Eigen::MatrixXcd lMat;           ///< Left cross-correlation matrix of the scaling basis
    Eigen::MatrixXcd rMat;           ///< Right cross-correlation matrix of the scaling basis
    std::vector<double> quadRoots;   ///< Gauss-Legendre points on [0, 1] for calcKernelCoefs
    std::vector<double> quadWeights; ///< Gauss-Legendre weights on [0, 1] for calcKernelCoefs

    Eigen::VectorXcd calcKernelCoefs(int m, double a) const;
};

} // namespace mrcpp
