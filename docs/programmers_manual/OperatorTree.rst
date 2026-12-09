------------------
OperatorTree
------------------

OperatorTree is a one-dimensional operator in the non-standard form, stored as a two-dimensional MWTree of
OperatorNodes. A ConvolutionOperator holds one OperatorTree for each term of its expansion.

.. graphviz::

   digraph {
       "MWTree" -> "FunctionTree"
       "MWTree" -> "OperatorTree"
   }

.. doxygenclass:: mrcpp::OperatorTree
   :members:
   :protected-members:
   :private-members:

