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

#include "MRCPP/mrcpp_declarations.h"
namespace mrcpp {
/// @brief Functions for periodic worlds. The unit cell reaches from -1 to 1 in each direction, in units of the root boxes
namespace periodic {
/**
 * @brief Check if a node lies inside of the unit cell
 * @tparam D Spatial dimension (1, 2, or 3)
 * @param idx Index of the node, aborts if the scale is negative
 * @return True if the translation is inside of the cell in all directions, \f$ -2^n \leq l < 2^n \f$ for scale n
 */
template <int D> bool in_unit_cell(NodeIndex<D> idx);

/**
 * @brief Move a node index into the unit cell
 * @tparam D Spatial dimension (1, 2, or 3)
 * @param[in,out] idx Index of the node, the scale is not changed
 * @param[in] periodic True for each periodic direction, the first direction must be periodic
 *
 * @details A multiple of the cell length is added to the translation in each periodic direction, such that
 * \f$ -2^n \leq l < 2^n \f$ for scale n. At negative scales a box is at least as large as half of the cell: then the
 * translation becomes -1 if it is negative and 0 otherwise, in all directions.
 */
template <int D> void index_manipulation(NodeIndex<D> &idx, const std::array<bool, D> &periodic);

/**
 * @brief Move a point into the unit cell
 * @tparam D Spatial dimension (1, 2, or 3)
 * @param[in,out] r Coordinates in units of the root boxes, i.e. divided by the scaling factors of the world
 * @param[in] periodic True for each periodic direction, the other directions are not changed
 *
 * @details A multiple of the cell length 2 is added in each periodic direction, such that the point lies between -1 and
 * 1.
 */
template <int D> void coord_manipulation(Coord<D> &r, const std::array<bool, D> &periodic);
} // namespace periodic
} // namespace mrcpp
