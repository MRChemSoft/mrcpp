---------------------
InterpolatingBasis
---------------------

The InterpolatingBasis is one of the two scaling bases of an MRA, the other being the LegendreBasis.
Its scaling functions interpolate at the Gauss-Legendre points, so a scaling coefficient is the value of
the function at a quadrature point times the square root of the weight.

.. doxygenclass:: mrcpp::InterpolatingBasis
   :members:
   :protected-members:
   :private-members:

