---------------------
ConvolutionOperator
---------------------

ConvolutionOperator is the base class of the Poisson, Helmholtz and heat operators, among others, which
differ only in the Gaussian expansion of their kernel. Each Gaussian gives an OperatorTree, built from its
projection and the cross-correlation of the scaling basis. The TimeEvolutionOperator derives from it too,
but builds its single tree from a power-integral series.

.. doxygenclass:: mrcpp::ConvolutionOperator
   :members:
   :protected-members:
   :private-members:

