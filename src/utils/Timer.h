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

#include <chrono>

namespace mrcpp {

using timeT = std::chrono::time_point<std::chrono::high_resolution_clock>; ///< Time point of the clock used by @ref Timer

/**
 * @class Timer
 *
 * @brief Records wall time between the execution of two lines of source code
 *
 * @details The timer measures the time between @ref start and @ref stop. With @ref resume further intervals can be
 * added. The time is obtained with @ref elapsed. The functions of the namespace `mrcpp::print` accept a timer directly.
 *
 * @note One timer must not be changed by several threads at the same time. The calculators have one timer for each
 * thread.
 */

class Timer final {
public:
    /**
     * @brief Construct a timer
     * @param start_timer If true, the timer is started immediately
     */
    Timer(bool start_timer = true);

    /**
     * @brief Copy a timer with its present state
     * @param[in] timer Timer to be copied. If it is running, the copy is running, too
     */
    Timer(const Timer &timer);

    /**
     * @brief Copy the present state of a timer
     * @param[in] timer Timer to be copied. If it is running, this timer is running afterwards, too
     * @return Reference to this timer
     */
    Timer &operator=(const Timer &timer);

    void start();           ///< @brief Set the time to zero, and start the timer
    void resume();          ///< @brief Continue a stopped timer. Prints a warning if it is running
    void stop();            ///< @brief Stop the timer, and add the last interval to the time. Prints a warning if it is not running

    double elapsed() const; ///< @return Time in seconds. After @ref resume, the timer must be stopped first to get the sum of all intervals

private:
    bool running{false};    ///< True while the timer is running
    double time_used{0.0};  ///< Sum of all finished intervals in seconds
    timeT clock_start;      ///< Start of the last interval

    timeT now() const; ///< @return Present time
    /**
     * @brief Compute the time between two time points
     * @param t2 Second time point
     * @param t1 First time point
     * @return Time from t1 to t2 in seconds
     */
    double diffTime(timeT t2, timeT t1) const;
};

} // namespace mrcpp
