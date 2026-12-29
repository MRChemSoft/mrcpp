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

#include <cassert>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <execinfo.h>
#include <unistd.h>
#include <string>
#include <complex>

namespace mrcpp {

class Timer;
template <int D, typename T> class MWTree;

/**
 * @class Printer
 *
 * @brief Settings for all printed output of MRCPP
 *
 * @details The class has only static members, there are no objects of it. It stores the output stream, the print level
 * and the format of numbers. The functions of the namespace `mrcpp::print` and the macros `println` and `printout` have
 * an integer level as first argument. Text is printed if its level is lower than or equal to the print level of the
 * printer. The calculations in MRCPP print mostly at level 10 or higher, so that levels 0 to 9 are left to the program
 * that uses MRCPP.
 *
 * Before the first call of @ref init the print level is -1, so that nothing is printed at the levels 0 and higher.
 * Messages of the macros `MSG_INFO`, `MSG_WARN`, `MSG_ERROR` and `MSG_ABORT` do not have a level, they are always
 * printed. In MPI runs a message comes only from the process that calls the macro, and the macros with `_ABORT` end
 * only this process. The MPI launcher then normally ends the others.
 *
 * @warning The settings are shared by all threads and not protected by a lock: change them only outside of parallel
 * regions. Text that is printed by several threads at the same time can be mixed.
 */
class Printer final {
public:
    /**
     * @brief Initialize the printer
     * @param level Print level, only text with this level or a lower one is printed
     * @param rank MPI rank of the present process
     * @param size Number of MPI processes
     * @param[in] file Name of the output file without extension, or `nullptr` for the standard output
     *
     * @details With a file name, each process prints to its own file: `<file>-<rank>.out`, or `<file>.out` if there is
     * only one process. An existing file is overwritten. Without a file name, all processes use the standard output,
     * and the print level is set to -1 for all ranks except 0. These print only messages of the macros and text with a
     * negative level, unless @ref setPrintLevel is called later. With the default arguments all processes have rank 0,
     * thus all of them print.
     *
     * Numbers are printed in scientific notation afterwards.
     */
    static void init(int level = 0, int rank = 0, int size = 1, const char *file = nullptr);

    static void setScientific() { *out << std::scientific; } ///< @brief Use scientific notation for floating point numbers, e.g. 1.0e-2
    static void setFixed() { *out << std::fixed; }           ///< @brief Use fixed notation for floating point numbers, e.g. 0.01

    /**
     * @brief Set the line width
     * @param i New width, in number of characters
     * @return Old width
     */
    static int setWidth(int i) {
        int oldWidth = printWidth;
        printWidth = i;
        return oldWidth;
    }

    /**
     * @brief Set the precision of floating point numbers
     * @param i New precision, in number of digits after the decimal point
     *
     * @details Applies to the present output stream, so call it after @ref init. The same holds for @ref setScientific
     * and @ref setFixed.
     *
     * @return Old precision
     */
    static int setPrecision(int i) {
        int oldPrec = printPrec;
        printPrec = i;
        *out << std::setprecision(i);
        return oldPrec;
    }

    /**
     * @brief Set the print level
     * @param i New print level
     * @return Old print level
     */
    static int setPrintLevel(int i) {
        int oldLevel = printLevel;
        printLevel = i;
        return oldLevel;
    }

    static int getWidth() { return printWidth; }      ///< @return Line width, in number of characters
    static int getPrecision() { return printPrec; }   ///< @return Precision given to @ref setPrecision, in digits after the decimal point
    static int getPrintLevel() { return printLevel; } ///< @return Print level

    static std::ostream *out; ///< Output stream, the standard output by default

private:
    static int printWidth; ///< Line width, 60 by default
    static int printLevel; ///< Print level, -1 by default
    static int printPrec;  ///< Precision given to @ref setPrecision, 12 at the start
    static int printRank;  ///< MPI rank given to @ref init
    static int printSize;  ///< Number of MPI processes given to @ref init

    Printer() = delete; // No instances of this class

    static void setOutputStream(std::ostream &o) { out = &o; } ///< @param[in] o New output stream, must exist as long as it is used
};

/// @brief Formatted output at a given print level, with the settings of the @ref Printer
namespace print {

/**
 * @brief Print version, git commit and build configuration of MRCPP
 * @param level Print level of the text
 *
 * @details Contains the version of Eigen and the parallelization (MPI, OpenMP, number of threads).
 */
void environment(int level);

/**
 * @brief Print a line that consists of a single character
 * @param level Print level of the text
 * @param[in] c Character
 * @param newlines Number of empty lines after it
 */
void separator(int level, const char &c, int newlines = 0);

/**
 * @brief Print a centered title between two lines
 * @param level Print level of the text
 * @param[in] txt Title
 * @param newlines Number of empty lines after it
 * @param[in] c Character of the first line, the second one consists of `-`
 */
void header(int level, const std::string &txt, int newlines = 0, const char &c = '=');

/**
 * @brief Print the time of a timer between two lines
 * @param level Print level of the text
 * @param[in] timer Timer
 * @param newlines Number of empty lines after it
 * @param[in] c Character of the last line, the first one consists of `-`
 */
void footer(int level, const Timer &timer, int newlines = 0, const char &c = '=');

/**
 * @brief Print the memory used by this process
 * @param level Print level of the text
 * @param[in] txt Text in front of the value
 *
 * @details The value of @ref details::get_memory_usage is printed in kB, MB or GB.
 */
void memory(int level, const std::string &txt);

/**
 * @brief Print a real number with its unit
 * @param level Print level of the text
 * @param[in] txt Text in front of the value
 * @param v Value
 * @param[in] unit Unit, printed in front of the value
 * @param p Number of digits after the decimal point (negative: precision of the @ref Printer)
 * @param sci True: scientific notation, false: fixed notation
 */
void value(int level, const std::string &txt, double v, const std::string &unit = "", int p = -1, bool sci = true);

/**
 * @brief Print a complex number with its unit
 * @param level Print level of the text
 * @param[in] txt Text in front of the value
 * @param v Value
 * @param[in] unit Unit, printed in front of the value
 * @param p Number of digits after the decimal point (negative: precision of the @ref Printer)
 * @param sci True: scientific notation, false: fixed notation
 */
void complex_value(int level, const std::string &txt, std::complex<double> v, const std::string &unit = "", int p = -1, bool sci = true);

/**
 * @brief Print the time of a timer in seconds
 * @param level Print level of the text
 * @param[in] txt Text in front of the time
 * @param[in] timer Timer
 */
void time(int level, const std::string &txt, const Timer &timer);

/**
 * @brief Print number of nodes, memory and time for a tree
 * @param level Print level of the text
 * @param[in] txt Text in front of the values
 * @param n Number of nodes
 * @param m Memory in kB
 * @param t Time in seconds
 *
 * @details The memory is printed in kB, MB or GB, the time in milliseconds, seconds or minutes, depending on the value.
 */
void tree(int level, const std::string &txt, int n, int m, double t);

/**
 * @brief Print number of nodes, memory and time for a tree
 * @tparam D Spatial dimension (1, 2, or 3)
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 * @param level Print level of the text
 * @param[in] txt Text in front of the values
 * @param[in] tree Tree, its number of nodes and memory are printed
 * @param[in] timer Timer, its time is printed
 *
 * @note Only available for trees with real coefficients.
 */
template <int D, typename T> void tree(int level, const std::string &txt, const MWTree<D, T> &tree, const Timer &timer);
} // namespace print

// clang-format off

/** @brief Print text with a line break, if the level is not higher than the print level of the @ref mrcpp::Printer "Printer" */
#define println(level, STR)                                                                                                               \
    { if (level <= mrcpp::Printer::getPrintLevel()) *mrcpp::Printer::out << STR << std::endl; }

/** @brief Print text without a line break, if the level is not higher than the print level of the @ref mrcpp::Printer "Printer" */
#define printout(level, STR)                                                                                                              \
    { if (level <= mrcpp::Printer::getPrintLevel()) *mrcpp::Printer::out << STR; }

/** @brief Print an info message with file, function and line, and continue */
#define MSG_INFO(STR)                                                                                                                     \
    {                                                                                                                                     \
        *mrcpp::Printer::out << "Info: " << __FILE__ << ": " << __func__ << "(), line " << __LINE__ << ": " << STR << std::endl;          \
    }

/** @brief Print a warning with function and line, and continue */
#define MSG_WARN(STR)                                                                                                                     \
    {                                                                                                                                     \
        *mrcpp::Printer::out << "Warning: " << __func__ << "(), line " << __LINE__ << ": " << STR << std::endl;                           \
    }

/** @brief Print an error message with function and line, and continue */
#define MSG_ERROR(STR)                                                                                                                    \
    {                                                                                                                                     \
        *mrcpp::Printer::out << "Error: " << __func__ << "(), line " << __LINE__ << ": " << STR << std::endl;                             \
    }

/** @brief Print an error message with file, function and line, and abort. The backtrace is printed to the standard output */
#define MSG_ABORT(STR)                                                                                                                    \
    {                                                                                                                                     \
        *mrcpp::Printer::out << "Error: " << __FILE__ << ": " << __func__ << "(), line " << __LINE__ << ": " << STR << std::endl;         \
        void* array[15]; \
        size_t size = backtrace(array, 15); \
        backtrace_symbols_fd(array, size, STDOUT_FILENO); \
        abort();                                                                                                                          \
    }

/** @brief Print a message that a function was called with an invalid argument, and abort */
#define INVALID_ARG_ABORT                                                                                                                 \
    {                                                                                                                                     \
        *mrcpp::Printer::out << "Error, invalid argument passed: " << __func__ << "(), line " << __LINE__ << std::endl;                   \
        abort();                                                                                                                          \
    }

/** @brief Print a message that this part of the code is not implemented, and abort */
#define NOT_IMPLEMENTED_ABORT                                                                                                             \
    {                                                                                                                                     \
        *mrcpp::Printer::out << "Error: Not implemented, " << __FILE__ ", " << __func__ << "(), line " << __LINE__ << std::endl;          \
        abort();                                                                                                                          \
    }

/** @brief Print a message that this point of the code should never be reached (bug or inconsistency), and abort */
#define NOT_REACHED_ABORT                                                                                                                 \
    {                                                                                                                                     \
        *mrcpp::Printer::out << "Error, should not be reached: " << __func__ << "(), line " << __LINE__ << std::endl;                     \
        abort();                                                                                                                          \
    }

/** @brief Print a message once per process that this part of the code is experimental and needs testing, and continue */
#define NEEDS_TESTING                                                                                                                     \
    {                                                                                                                                     \
        static bool __once = true;                                                                                                        \
        if (__once) {                                                                                                                     \
            __once = false;                                                                                                               \
            *mrcpp::Printer::out << "NEEDS TESTING: " << __FILE__ << ", " << __func__ << "(), line " << __LINE__ << std::endl;            \
        }                                                                                                                                 \
    }

/** @brief Print a message once per process that this part of the code has a known problem, and continue */
#define NEEDS_FIX(STR)                                                                                                                    \
    {                                                                                                                                     \
        static bool __once = true;                                                                                                        \
        if (__once) {                                                                                                                     \
            __once = false;                                                                                                               \
            *mrcpp::Printer::out << "NEEDS FIX: " << __FILE__ << ", " << __func__ << "(), line " << __LINE__ << ": " << STR << std::endl; \                                                                        \
        }                                                                                                                                 \
    }
// clang-format on

} // namespace mrcpp
