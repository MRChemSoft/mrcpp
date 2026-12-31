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

#include "SeparableKernels.h"

#include <cmath>

#include "functions/GaussFunc.h"
#include "utils/Printer.h"
#include "utils/math_utils.h"

namespace mrcpp {

GaussExp<1> slater1d_gauss_exp(double mu, double prec, double h) {
    if (mu <= 0.0) MSG_ABORT("Slater kernel needs mu > 0");
    if (prec <= 0.0 or prec >= 1.0) MSG_ABORT("Slater kernel needs 0 < prec < 1");
    if (h <= 0.0) MSG_ABORT("Slater kernel needs h > 0");
    double u_min = std::log(std::sqrt(prec / 2.0));
    double u_max = std::log(std::sqrt(std::log(2.0 / prec)));
    int k_min = static_cast<int>(std::floor(u_min / h));
    int k_max = static_cast<int>(std::ceil(u_max / h));

    GaussExp<1> out;
    for (int k = k_min; k <= k_max; k++) {
        double tau = std::exp(k * h);
        double c = 2.0 * h / (std::sqrt(pi) * mu) * tau * std::exp(-tau * tau);
        double s = mu * mu / (4.0 * tau * tau);
        out.append(GaussFunc<1>(s, c));
    }
    return out;
}

std::function<double(double)> slater1d_function(double mu) {
    if (not(mu > 0.0)) MSG_ABORT("slater1d_function: mu must be > 0");
    return [mu](double x) { return std::exp(-mu * std::abs(x)) / mu; };
}

SeparableKernel<1> slater1d_kernel(double mu) {
    SeparableTerm<1> t;
    t.funcs[0] = slater1d_function(mu);
    t.widths[0] = 1.0 / mu;
    return {t};
}

SeparableKernel<3> slater1d_kernel_3d(double mu, int dir) {
    if (dir < 0 or dir > 2) MSG_ABORT("slater1d_kernel_3d: dir must be 0, 1 or 2");
    SeparableTerm<3> t;
    for (int d = 0; d < 3; d++) t.identity[d] = (d != dir);
    t.funcs[dir] = slater1d_function(mu);
    t.widths[dir] = 1.0 / mu;
    return {t};
}

} // namespace mrcpp
