------------------
CornerOperatorTree
------------------

This class inherits from OperatorTree and represents the non-standard form with
matrices :math:`A, B, C` having negligible matrix elements around their diagonals.
Note that only these three matrices can be considered narrow banded at the corners,
and so only for them we redefine the notion of a band width.
A band of one of them is the distance between the first non-negligible diagonal and the main diagonal.
The TimeEvolutionOperator is stored as a CornerOperatorTree.

.. doxygenclass:: mrcpp::CornerOperatorTree
   :members:
   :protected-members:
   :private-members:

