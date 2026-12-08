---------------------
OperatorNode
---------------------

As a node of a two-dimensional tree, an OperatorNode has four components, which hold the blocks
:math:`T, A, B, C` of the non-standard form for one pair of translations.

.. graphviz::

   digraph {
       "MWNode" -> "FunctionNode"
       "MWNode" -> "OperatorNode"
   }

.. doxygenclass:: mrcpp::OperatorNode
   :members:
   :protected-members:
   :private-members:

