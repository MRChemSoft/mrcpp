---------------------
MWNode
---------------------

MWNode is the base class of FunctionNode and OperatorNode. The NodeAllocator of a tree allocates its nodes
in chunks.

.. graphviz::

   digraph {
       "MWNode" -> "FunctionNode"
       "MWNode" -> "OperatorNode"
   }

.. doxygenclass:: mrcpp::MWNode
   :members:
   :protected-members:
   :private-members:

