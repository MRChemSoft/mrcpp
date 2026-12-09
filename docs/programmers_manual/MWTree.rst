------------------
MWTree
------------------

MWTree is the base class of FunctionTree and OperatorTree. Trees are grown by a TreeBuilder, which uses a
TreeAdaptor to decide which nodes to split and a TreeCalculator to compute the coefficients of the new nodes.

.. graphviz::

   digraph {
       "MWTree" -> "FunctionTree"
       "MWTree" -> "OperatorTree"
   }

.. doxygenclass:: mrcpp::MWTree
   :members:
   :protected-members:
   :private-members:
