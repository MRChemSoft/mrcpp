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

#include <functional>

#include "SeparableConvolution.h"
#include "functions/GaussExp.h"

namespace mrcpp {

/** @brief 1D Slater kernel e^{-mu|x|}/mu as a sum of Gaussians.
 *
 * @details e^{-mu|x|}/mu = 2/(sqrt(pi) mu) int_0^inf e^{-tau^2} e^{-mu^2 x^2/(4 tau^2)} dtau.
 * With tau = e^u and the trapezoid rule in u (step h):
 *   e^{-mu|x|}/mu ~ sum_k c_k e^{-s_k x^2},
 *   c_k = 2 h/(sqrt(pi) mu) tau_k e^{-tau_k^2},  s_k = mu^2/(4 tau_k^2),  all c_k > 0.
 * This is the Green's function of (-1/2 d^2/dx^2 + mu^2/2) and has L1 norm 2/mu^2.
 * The relative L1 weight of the integrand above tau is e^{-tau^2} and below tau
 * it is 1 - e^{-tau^2} ~ tau^2, so the range is cut at
 *   tau_min = sqrt(prec/2) (narrow end: smooths the cusp over |x| < 2 tau_min/mu),
 *   tau_max = sqrt(ln(2/prec)) (wide end: the tail),
 * each end contributing a relative L1 error of about prec/2. The trapezoid error
 * for h = 0.2 is about 1e-9 relative in L1 (1e-10 pointwise), so h = 0.2 serves
 * prec >= 1e-8; use h = 0.1 below that. Measured relative L1 errors (h = 0.2):
 * prec 1e-4: 3.7e-5 (32 terms), 1e-6: 3.1e-7 (45), 1e-8: 4.5e-9 (57).
 * The relative errors do not depend on mu. The u grid is anchored at u = 0 (tau = 1).
 *
 * @param mu Decay rate (> 0)
 * @param prec Relative L1 precision of the truncation
 * @param h Step in u = ln(tau)
 * @returns A GaussExp<1> for SeparableTerm::factors
 *
 * Introduced for the multiwavelet treatment of strong magnetic fields; see
 * E. Dinvay, "On multiresolution of Hartree-Fock theory in strong magnetic fields",
 * arXiv:2612.41066 (https://arxiv.org/abs/2612.41066).
 */
GaussExp<1> slater1d_gauss_exp(double mu, double prec, double h = 0.2);

/** @brief e^{-mu|x|}/mu as a function, the Green's function of (-1/2 d^2/dx^2 + mu^2/2).
 *
 * @param mu Decay rate (> 0)
 * @returns The kernel function, for a general-kernel factor (SeparableTerm::funcs);
 * use the width hint 1/mu.
 */
std::function<double(double)> slater1d_function(double mu);

/** @brief The 1D resolvent R(mu) = (-1/2 d^2/dx^2 + mu^2/2)^{-1} as a one-term kernel.
 *
 * @details One term with slater1d_function(mu) as a general factor (width hint 1/mu),
 * projected directly (no Gaussian sum), so the cusp at 0 is represented exactly to
 * the projection precision. Example: the solution of (-1/2 u'' + mu^2/2 u) = f,
 * @code
 * SeparableConvolution<1> R(mra, slater1d_kernel(mu), prec);
 * apply(prec, u, R, f);
 * @endcode
 * @param mu Decay rate (> 0)
 *
 * Introduced for the multiwavelet treatment of strong magnetic fields; see
 * E. Dinvay, "On multiresolution of Hartree-Fock theory in strong magnetic fields",
 * arXiv:2612.41066 (https://arxiv.org/abs/2612.41066).
 */
SeparableKernel<1> slater1d_kernel(double mu);

/** @brief R(mu) in direction `dir` of 3D and the exact identity in the other two.
 *
 * @details The kernel of R_dir(mu) (x) I (x) I, i.e. slater1d_kernel(mu) applied along
 * one axis to every line of a 3D function. See SeparableConvolution for the
 * identity_depth that the structure of the input in the other directions needs; the
 * directly projected cusp kernel is deep, so give identity_depth explicitly for speed.
 * @param mu Decay rate (> 0)
 * @param dir Direction of R (0, 1 or 2)
 *
 * Introduced for the multiwavelet treatment of strong magnetic fields; see
 * E. Dinvay, "On multiresolution of Hartree-Fock theory in strong magnetic fields",
 * arXiv:2612.41066 (https://arxiv.org/abs/2612.41066).
 */
SeparableKernel<3> slater1d_kernel_3d(double mu, int dir = 2);

} // namespace mrcpp
