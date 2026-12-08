---------------------
JpowerIntegrals
---------------------

JpowerIntegrals computes the power integrals :math:`\widetilde J_m(l, a)` in the expansion of the
TimeEvolutionOperator, by the recurrence below. The TimeEvolution_CrossCorrelationCalculator calls
``calculate_J_power_integrals`` for each translation :math:`l` it needs.

.. doxygenclass:: mrcpp::JpowerIntegrals
   :members:
   :protected-members:
   :private-members:

