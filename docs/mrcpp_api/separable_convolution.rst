---------------------
Separable convolution
---------------------

``SeparableConvolution`` applies a convolution whose kernel is a sum of
separable terms with a *different* one-dimensional factor in each direction:

.. math::

    K(\mathbf{r}) = \sum_t c_t \prod_{d=0}^{D-1} F_{t,d}(r_d).

Each factor :math:`F_{t,d}` is one of

* a sum of 1D Gaussians (``GaussExp<1>``), as in the isotropic operators;
* a general 1D kernel given as a function or as a ``FunctionTree<1>``,
  projected directly (for example the cusped :math:`e^{-\mu|x|}/\mu`);
* the exact identity: the operator then acts only in the other directions.

Typical uses are anisotropic Gaussian kernels, partial integrals and
one-dimensional resolvents applied along one axis of a 3D function. The
operator is available by including:

.. code-block:: cpp

    #include "MRCPP/MWOperators"

Example: the 1D resolvent :math:`R(\mu) = (-\tfrac12 \partial_z^2 + \tfrac12\mu^2)^{-1}`
along :math:`z`, with the identity in :math:`x` and :math:`y`,

.. code-block:: cpp

    #include "MRCPP/MWOperators"
    #include "MRCPP/MWFunctions"

    using namespace mrcpp;

    double prec = 1.0e-5;
    SeparableConvolution<3> R(mra, slater1d_kernel_3d(1.5, 2), prec, 8);  // identity_depth 8
    FunctionTree<3> g(mra);
    apply(prec, g, R, f);  // g(x, y, z) = int e^{-mu|z - z'|}/mu f(x, y, z') dz'

and an anisotropic Gaussian kernel with one term:

.. code-block:: cpp

    SeparableKernel<3> kern(1);
    kern[0].coef = 1.0;
    kern[0].factors[0].append(GaussFunc<1>(50.0, 1.0));  // narrow in x
    kern[0].factors[1].append(GaussFunc<1>(2.0, 1.0));
    kern[0].factors[2].append(GaussFunc<1>(0.02, 1.0));  // wide in z
    SeparableConvolution<3> S(mra, kern, prec);

Identity directions need the depth of the input function in those directions
(``identity_depth``); ``apply`` throws ``std::runtime_error`` when the input is
finer there than the operator resolves. The band screening of the convolution
uses the band width of every direction, so the factors may differ arbitrarily
between directions.

``GaussFunc`` also accepts a zero exponent in any direction (a function that is
constant there), which is convenient for polynomial potentials; its L2 norm
and the overlap of two such functions throw, since they diverge.

These operators were introduced for the multiwavelet treatment of strong
magnetic fields; see E. Dinvay, "On multiresolution of Hartree-Fock theory in
strong magnetic fields", `arXiv:2612.41066 <https://arxiv.org/abs/2612.41066>`_.

.. doxygenclass:: mrcpp::SeparableConvolution
   :members:

.. doxygenstruct:: mrcpp::SeparableTerm
   :members:

.. doxygenfunction:: mrcpp::kernel_from_tree

.. doxygenfunction:: mrcpp::slater1d_gauss_exp

.. doxygenfunction:: mrcpp::slater1d_function

.. doxygenfunction:: mrcpp::slater1d_kernel

.. doxygenfunction:: mrcpp::slater1d_kernel_3d
