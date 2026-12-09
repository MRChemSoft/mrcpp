-----------------
Complex functions
-----------------

A complex function is represented by a ``FunctionTree<D, ComplexDouble>``. The
functions in the previous chapters take the coefficient type as a template
parameter, so complex trees are projected, added, multiplied and refined in the
same way as real ones. ``mrcpp::dot`` conjugates the bra. Real operators apply
to both real and complex trees, while the TimeEvolutionOperator, which has a
complex kernel, applies only to complex trees. ``CopyTreeToComplex`` copies a
real tree into a new complex one, and the parts of a complex tree are extracted
with

.. doxygenfunction:: mrcpp::FunctionTree::Real
.. doxygenfunction:: mrcpp::FunctionTree::Imag

A Gaussian wave packet with momentum :math:`k` along :math:`x`:

.. code-block:: cpp

    auto f = [k](const mrcpp::Coord<3> &r) {
        double r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
        return std::exp(ComplexDouble(-r2, k * r[0]));
    };
    mrcpp::FunctionTree<3, ComplexDouble> psi(MRA);         // Complex output tree
    mrcpp::project(prec, psi, f);                           // Project complex function

    ComplexDouble norm2 = mrcpp::dot(psi, psi);             // <psi|psi>
    std::unique_ptr<mrcpp::FunctionTree<3>> re(psi.Real()); // Real part, a new tree


CompFunction
------------

Besides the component trees, a ``CompFunction<D>`` holds data such as its rank
in a vector and a flag for complex conjugation. MRChem builds its orbitals
and densities on it. Operators are applied with the ``CompFunction`` versions of
``apply``, where the 4x4 ``metric`` gives the factor from each input component
to each output component.

.. doxygenclass:: mrcpp::CompFunction
    :members: CompFunction, Ncomp, isreal, iscomplex, real, complex, getSquareNorm, norm, integrate, rescale, crop, dagger

.. doxygenfunction:: mrcpp::SetdefaultMRA
.. doxygenfunction:: mrcpp::deep_copy(CompFunction<D> &out, const CompFunction<D> &inp)
.. doxygenfunction:: mrcpp::CopyToComplex
.. doxygenfunction:: mrcpp::project(CompFunction<3> &out, std::function<double(const Coord<3> &r)> f, double prec)
.. doxygenfunction:: mrcpp::project(CompFunction<3> &out, std::function<ComplexDouble(const Coord<3> &r)> f, double prec)
.. doxygenfunction:: mrcpp::project_real
.. doxygenfunction:: mrcpp::project_cplx
.. doxygenfunction:: mrcpp::add(CompFunction<D> &out, ComplexDouble a, CompFunction<D> inp_a, ComplexDouble b, CompFunction<D> inp_b, double prec, bool conjugate)
.. doxygenfunction:: mrcpp::linear_combination
.. doxygenfunction:: mrcpp::multiply(CompFunction<D> &out, CompFunction<D> inp_a, CompFunction<D> inp_b, double prec, bool absPrec, bool useMaxNorms, bool conjugate)
.. doxygenfunction:: mrcpp::make_density
.. doxygenfunction:: mrcpp::dot(CompFunction<D> bra, CompFunction<D> ket)
.. doxygenfunction:: mrcpp::apply(double prec, CompFunction<D> &out, ConvolutionOperator<D> &oper, const CompFunction<D> &inp, const ComplexDouble (*metric)[4], int maxIter, bool absPrec)
.. doxygenfunction:: mrcpp::apply(CompFunction<D> &out, DerivativeOperator<D> &oper, CompFunction<D> &inp, int dir, const ComplexDouble (*metric)[4])


CompFunctionVector
------------------

.. doxygenclass:: mrcpp::CompFunctionVector
    :members:

.. doxygenfunction:: mrcpp::dot(CompFunctionVector &Bra, CompFunctionVector &Ket)
.. doxygenfunction:: mrcpp::calc_overlap_matrix(CompFunctionVector &BraKet)
.. doxygenfunction:: mrcpp::calc_lowdin_matrix
.. doxygenfunction:: mrcpp::rotate(CompFunctionVector &Phi, const ComplexMatrix &U, CompFunctionVector &Psi, double prec)
.. doxygenfunction:: mrcpp::rotate(CompFunctionVector &Phi, const ComplexMatrix &U, double prec)
.. doxygenfunction:: mrcpp::orthogonalize(double prec, CompFunctionVector &Bra, CompFunctionVector &Ket)

Löwdin orthonormalization of two functions:

.. code-block:: cpp

    mrcpp::SetdefaultMRA(&MRA);                             // MRA for the trees of CompFunction<3>

    mrcpp::CompFunctionVector Phi(2);                       // Two functions with ranks 0 and 1
    mrcpp::project_real(Phi[0], f_0, prec);
    mrcpp::project_real(Phi[1], f_1, prec);

    ComplexMatrix U = mrcpp::calc_lowdin_matrix(Phi);       // U = S^(-1/2), S_ij = <Phi_i|Phi_j>
    mrcpp::rotate(Phi, U, prec);                            // Phi_j = sum_i Phi_i U_ij
