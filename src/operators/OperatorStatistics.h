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
#include <iomanip>

#include "MRCPP/mrcpp_declarations.h"

namespace mrcpp {

/**
 * @class OperatorStatistics
 *
 * @brief Counters for the nodes and components involved in the application of an operator
 *
 * @details Each @ref ConvolutionCalculator and @ref DerivativeCalculator has one object of this class. It counts the output nodes
 * g and the contributions from the input nodes f, in total and for each pair of components. Every thread has its own
 * counters, so that no locks are needed while the operator is applied. They are added up by @ref flushNodeCounters.
 *
 * The calculators print the result in their destructor at print level 10.
 */
class OperatorStatistics final {
public:
    OperatorStatistics();  ///< @brief Allocate the counters for all threads and set them to zero
    ~OperatorStatistics(); ///< @brief Free the counters

    /**
     * @brief Add the counters of all threads to the total numbers, and set them to zero
     *
     * @warning Must not be called while other threads use this object.
     */
    void flushNodeCounters();

    /**
     * @brief Count one contribution from an input node, for the calling thread
     * @param[in] fNode Input node
     * @param ft Component of the input node
     * @param gt Component of the output node
     *
     * @details The contributions from generated nodes are also counted separately.
     */
    template <int D, typename T> void incrementFNodeCounters(const MWNode<D, T> &fNode, int ft, int gt);

    /**
     * @brief Count one output node, for the calling thread
     * @param[in] gNode Output node (not used)
     */
    template <int D, typename T> void incrementGNodeCounters(const MWNode<D, T> &gNode);

    /// @brief Print the total numbers
    friend std::ostream &operator<<(std::ostream &o, const OperatorStatistics &os) { return os.print(o); }

protected:
    int nThreads;                            ///< Number of threads with own counters
    int totFCount;                           ///< Total number of contributions from input nodes
    int totGCount;                           ///< Total number of output nodes
    int totGenCount;                         ///< Total number of contributions from generated input nodes
    int *fCount;                             ///< Number of contributions from input nodes for each thread
    int *gCount;                             ///< Number of output nodes for each thread
    int *genCount;                           ///< Number of contributions from generated input nodes for each thread
    Eigen::Matrix<int, 8, 8> *totCompCount;  ///< Total number of contributions, input component as row and output component as column
    Eigen::Matrix<int, 8, 8> **compCount;    ///< Number of contributions between each pair of components for each thread

    /**
     * @brief Print the total numbers
     * @param[in,out] o Output stream
     * @return The output stream
     */
    std::ostream &print(std::ostream &o) const;
};

} // namespace mrcpp
