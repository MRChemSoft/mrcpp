----------------
Partial products
----------------

Products between function trees of different dimension, available by
including:

.. code-block:: cpp

    #include "MRCPP/MWFunctions"

* ``partial_dot``: the partial inner product of a 3D function with a 2D
  function, a 1D function

  .. math::

      c(z) = \int \overline{\chi(x, y)}\, \phi(x, y, z)\, dx\, dy ;

* ``outer``: the tensor product :math:`c(z)\,\chi(x, y)` of a 1D and a 2D
  function, a 3D function;
* ``outer_sum``: :math:`\sum_m w_m\, c_m(z)\, \chi_m(x, y)` built as one 3D
  tree, without a tree per term;
* ``add_outer``: :math:`f \leftarrow f + w\, c(z)\, \chi(x, y)` in place.

The 1D direction ``dir`` (0, 1 or 2) is free; the 2D functions live in the
other two directions in ascending order. The 1D, 2D and 3D trees must share
the polynomial order, the root scale and, in corresponding directions, the
root boxes and scaling factors. ``T`` is ``double`` or ``ComplexDouble``.

Both kinds of product are exact in the multiwavelet basis: ``partial_dot``
uses the scaling projection of :math:`\chi` on each end node of
:math:`\phi`, which does not change the integral, and ``outer`` forms the
coefficients of a 3D node as tensor products of the 1D and 2D node
coefficients of the same scale, refining adaptively, so the full product of
two deep grids is never built.

Example: project a 3D function on a 2D function along :math:`x` and rebuild
the separable part,

.. code-block:: cpp

    using namespace mrcpp;

    MultiResolutionAnalysis<1> mra1(BoundingBox<1>(std::array<int, 2>{-8, 8}), InterpolatingBasis(7));
    MultiResolutionAnalysis<2> mra2(BoundingBox<2>(std::array<int, 2>{-8, 8}), InterpolatingBasis(7));
    MultiResolutionAnalysis<3> mra3(BoundingBox<3>(std::array<int, 2>{-8, 8}), InterpolatingBasis(7));
    // phi on mra3 and chi on mra2 projected as usual
    FunctionTree<1> c(mra1);
    partial_dot<double>(c, chi, phi, 0);       // c(x) = int chi(y, z) phi(x, y, z) dy dz
    FunctionTree<3> back(mra3);
    outer<double>(prec, back, c, chi, 0);      // back(x, y, z) = c(x) chi(y, z)

For :math:`\phi = e^{-r^2}` and :math:`\chi = e^{-(y^2 + z^2)}` this gives
:math:`c(0) = \pi/2`.

A typical use is a projection on a set of 2D functions that are constant
along one axis, for example the lowest Landau level in a magnetic field
along :math:`z`. These operations were introduced for the multiwavelet
treatment of strong magnetic fields; see E. Dinvay, "On multiresolution of
Hartree-Fock theory in strong magnetic fields",
`arXiv:2612.41066 <https://arxiv.org/abs/2612.41066>`_.

.. doxygenfunction:: mrcpp::partial_dot(std::vector<FunctionTree<1, T> *> &out, std::vector<FunctionTree<2, T> *> &chi, FunctionTree<3, T> &phi, int dir)
.. doxygenfunction:: mrcpp::partial_dot(FunctionTree<1, T> &out, FunctionTree<2, T> &chi, FunctionTree<3, T> &phi, int dir)
.. doxygenfunction:: mrcpp::outer
.. doxygenfunction:: mrcpp::outer_sum
.. doxygenfunction:: mrcpp::add_outer
