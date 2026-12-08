---------------------
ConvolutionCalculator
---------------------

The ConvolutionCalculator computes the nodes of the output tree when ``mrcpp::apply`` is called with a
ConvolutionOperator. For each output node it collects the input nodes within the band of the operator and
adds their contributions term by term, skipping those whose estimated norm is below the threshold.

.. doxygenclass:: mrcpp::ConvolutionCalculator
   :members:
   :protected-members:
   :private-members:

