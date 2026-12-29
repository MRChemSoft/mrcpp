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

#include <fstream>
#include <iostream>
#include <map>
#include <string>

#include "MRCPP/mrcpp_declarations.h"

namespace mrcpp {

/**
 * @class Plotter
 * @tparam D Spatial dimension of the function (1, 2, or 3), not of the plot
 * @tparam T Coefficient type (e.g. double, ComplexDouble)
 *
 * @brief Writes function values on equidistant points, or the grid of a tree, to a file
 *
 * @details The points are generated from the origin O and the vectors A, B and C (@ref setRange), which do not have to
 * be orthogonal:
 * - @ref linePlot uses the line spanned by A, starting from O
 * - @ref surfPlot uses the area spanned by A and B, starting from O
 * - @ref cubePlot uses the volume spanned by A, B and C, starting from O
 *
 * The first and the last point of each direction lie at the ends of the vector. The function is evaluated with
 * @ref RepresentableFunction::evalf.
 *
 * @ref gridPlot does not use the function values and vectors, but shows the nodes of a tree.
 *
 * @note For a @ref FunctionTree only the scaling part of the end nodes is evaluated, see @ref FunctionTree::evalf. To
 * include the wavelet part, refine the grid by one scale before (`refine_grid`).
 *
 * @warning The function is evaluated by several threads at the same time. It must not change common data without
 * protection.
 *
 * @warning With MPI each process that calls one of the functions writes the file, and an existing file is overwritten.
 * Let only one process plot, or use different file names.
 */
template <int D, typename T> class Plotter {
public:
    /**
     * @brief Construct a plotter with the default file extensions
     * @param[in] o Origin O
     *
     * @details The vectors are zero, they must be set with @ref setRange.
     */
    explicit Plotter(const Coord<D> &o = {});
    virtual ~Plotter() = default;

    /**
     * @brief Register the file extension for a type of plot
     * @param t Type of the plot, see @ref type
     * @param[in] s Extension with the dot
     *
     * @details The constructor registers `.line`, `.surf`, `.cube` and `.grid`.
     */
    void setSuffix(int t, const std::string &s);

    /**
     * @brief Set the origin of the plots
     * @param[in] o Origin O
     */
    void setOrigin(const Coord<D> &o);

    /**
     * @brief Set the vectors that span the plots
     * @param[in] a Vector A
     * @param[in] b Vector B, not used by @ref linePlot
     * @param[in] c Vector C, only used by @ref cubePlot
     */
    void setRange(const Coord<D> &a, const Coord<D> &b = {}, const Coord<D> &c = {});

    /**
     * @brief Write the grid of a tree to a file that can be read by geomview
     * @param[in] tree Tree
     * @param[in] fname File name without extension
     *
     * @details The root nodes and the end nodes are written as cubes with different colors. The extension is `.grid` by
     * default. The coordinates in the file are divided by the scaling factors of the world.
     *
     * @note Only implemented for D = 3 and real functions, aborts otherwise.
     */
    void gridPlot(const MWTree<D, T> &tree, const std::string &fname);

    /**
     * @brief Write the values of a function along a line to a file
     * @param[in] npts Number of points along A
     * @param[in] func Function to be plotted
     * @param[in] fname File name without extension
     *
     * @details Each line of the file contains the D coordinates of a point and the function value, `(re,im)` for
     * complex functions. The extension is `.line` by default. If the vector is zero, an error message is printed and no
     * file is written.
     */
    void linePlot(const std::array<int, 1> &npts, const RepresentableFunction<D, T> &func, const std::string &fname);

    /**
     * @brief Write the values of a function on a parallelogram to a file
     * @param[in] npts Number of points along A and B
     * @param[in] func Function to be plotted
     * @param[in] fname File name without extension
     *
     * @details Each line of the file contains the D coordinates of a point and the function value, `(re,im)` for
     * complex functions. The points along B run fastest. The extension is `.surf` by default. If one of the vectors is
     * zero, an error message is printed and no file is written.
     *
     * @note Only for D = 2 and 3, prints an error message for D = 1.
     */
    void surfPlot(const std::array<int, 2> &npts, const RepresentableFunction<D, T> &func, const std::string &fname);

    /**
     * @brief Write the values of a function in a parallelepiped to a cube file
     * @param[in] npts Number of points along A, B and C
     * @param[in] func Function to be plotted
     * @param[in] fname File name without extension
     *
     * @details The file has the Gaussian cube format without atoms: origin, number of points and step for each
     * direction, and then the values, six per line. The points along C run fastest. The extension is `.cube` by
     * default. If one of the vectors is zero, an error message is printed and no file is written.
     *
     * @note Only implemented for D = 3 and real functions, aborts otherwise.
     */
    void cubePlot(const std::array<int, 3> &npts, const RepresentableFunction<D, T> &func, const std::string &fname);

    /// @brief Types of plots, used for the file extensions
    enum type {
        Line,    ///< Values along a line
        Surface, ///< Values on a surface
        Cube,    ///< Values in a volume
        Grid     ///< Nodes of a tree
    };

protected:
    Coord<D> O{};                        ///< Origin of the plots
    Coord<D> A{};                        ///< First vector, used for all plots of function values
    Coord<D> B{};                        ///< Second vector, used for surface and cube plots
    Coord<D> C{};                        ///< Third vector, used for cube plots
    std::ofstream fstrm{};               ///< Output file
    std::ofstream *fout{nullptr};        ///< Pointer to the output file, `nullptr` if none is open
    std::map<int, std::string> suffix{}; ///< File extension for each type of plot

    /**
     * @brief Compute the step between two points, such that the points reach from the start to the end of a vector
     * @param[in] vec Vector
     * @param pts Number of points
     * @return Vector divided by the number of intervals
     */
    Coord<D> calcStep(const Coord<D> &vec, int pts) const;

    /**
     * @brief Compute the points of a line plot
     * @param pts_a Number of points along A
     * @return Matrix with one point per row and D columns. If the number is not positive, an error message is printed
     * and the matrix is empty
     */
    Eigen::MatrixXd calcLineCoordinates(int pts_a) const;

    /**
     * @brief Compute the points of a surface plot
     * @param pts_a Number of points along A
     * @param pts_b Number of points along B
     * @return Matrix with one point per row and D columns, the points along B run fastest. If there are no points, an
     * error message is printed and the matrix is empty
     */
    Eigen::MatrixXd calcSurfCoordinates(int pts_a, int pts_b) const;

    /**
     * @brief Compute the points of a cube plot
     * @param pts_a Number of points along A
     * @param pts_b Number of points along B
     * @param pts_c Number of points along C
     * @return Matrix with one point per row and D columns, the points along C run fastest. If there are no points, an
     * error message is printed and the matrix is empty
     */
    Eigen::MatrixXd calcCubeCoordinates(int pts_a, int pts_b, int pts_c) const;

    /**
     * @brief Evaluate a function in all given points with several threads
     * @param[in] func Function
     * @param[in] coords Matrix with one point per row
     * @return Vector with the function values
     */
    Eigen::Matrix<T, Eigen::Dynamic, 1> evaluateFunction(const RepresentableFunction<D, T> &func, const Eigen::MatrixXd &coords) const;

    /**
     * @brief Write coordinates and function values to the open file, one point per line
     * @param[in] coords Matrix with one point per row
     * @param[in] values Function values, aborts if the number of points is different
     */
    void writeData(const Eigen::MatrixXd &coords, const Eigen::Matrix<T, Eigen::Dynamic, 1> &values);

    /**
     * @brief Write function values to the open file in the cube format
     * @param[in] npts Number of points along A, B and C
     * @param[in] values Function values, the points along C run fastest
     *
     * @note Only implemented for D = 3 and real functions, aborts otherwise.
     */
    virtual void writeCube(const std::array<int, 3> &npts, const Eigen::Matrix<T, Eigen::Dynamic, 1> &values);

    /**
     * @brief Write the root nodes and the end nodes of a tree to the open file
     * @param[in] tree Tree
     *
     * @note Only implemented for D = 3 and real functions, aborts otherwise.
     */
    void writeGrid(const MWTree<D, T> &tree);

    /**
     * @brief Write the six faces of a node to the open file
     * @param[in] node Node
     * @param[in] color Color as text, four numbers for red, green, blue and opacity
     *
     * @note Only implemented for D = 3 and real functions, aborts otherwise.
     */
    void writeNodeGrid(const MWNode<D, T> &node, const std::string &color);

private:
    /**
     * @brief Check that the vectors needed for a plot are not zero
     * @param dim Dimension of the plot: 1 checks A, 2 checks A and B, 3 checks all three
     * @return True if none of them is zero
     */
    bool verifyRange(int dim) const;

    /**
     * @brief Open a file for writing
     * @param[in] fname File name with extension. If it is empty, the file that is already open is used
     */
    void openPlot(const std::string &fname);
    void closePlot(); ///< @brief Close the output file
};

} // namespace mrcpp
