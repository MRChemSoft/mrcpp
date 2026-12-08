---------------------
CrossCorrelationCache
---------------------

The CrossCorrelationCache holds the left and right cross-correlation matrices of a scaling basis, one pair
for each polynomial order. They are read from the filter library the first time an order is requested, and
the cache is a singleton for each basis type, so all operators share them.

.. doxygenclass:: mrcpp::CrossCorrelationCache
   :members:
   :protected-members:
   :private-members:

