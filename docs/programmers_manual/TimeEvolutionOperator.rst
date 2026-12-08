---------------------
TimeEvolutionOperator
---------------------

The TimeEvolutionOperator is the semigroup of the free-particle Schrödinger equation. Its single complex
tree, a CornerOperatorTree, is built by the TimeEvolution_CrossCorrelationCalculator, adaptively to the given
precision or uniformly down to a given finest scale.

.. graphviz::

   digraph {
       "ConvolutionOperator" -> "TimeEvolutionOperator"
   }

.. doxygenclass:: mrcpp::TimeEvolutionOperator
   :members:
   :protected-members:
   :private-members:

