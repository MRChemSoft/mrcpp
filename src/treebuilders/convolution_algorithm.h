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

namespace mrcpp {

/** @brief Algorithm used by ConvolutionCalculator to apply an operator to the f-nodes in a band.
 *
 * - Original: each f-node, (ft, gt) component pair and term is applied separately, as D
 *   products of (k+1) x (k+1) operator blocks, with screening per pair.
 * - FactorizedBand (default): same blocks and same screening per pair as Original, but the
 *   sum over the f-nodes in the band is factorised direction by direction: for each term and
 *   gt, the (f-node, ft) items that differ only in (l_d, ft_d) are summed over the directions
 *   after d first, and then contracted in direction d together. These are stacked (up to
 *   MaxChunkSize at a time) along the contracted index, giving fewer, larger matrix products.
 *
 * The choice is read when an operator application starts (ConvolutionCalculator construction).
 * Complex operators always use Original.
 */
enum class ConvolutionAlgorithm { Original, FactorizedBand };

void set_convolution_algorithm(ConvolutionAlgorithm alg);
ConvolutionAlgorithm get_convolution_algorithm();

} // namespace mrcpp
