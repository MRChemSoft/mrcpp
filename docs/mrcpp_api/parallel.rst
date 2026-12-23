--------
Parallel
--------

The core features of MRCPP are parallelized using a shared memory model *only*
(OpenMP). This means that there is *no intrinsic* MPI parallelization (e.i. no
data distribution across machines) *within* the library routines, except for some
functions for a ``CompFunction`` or a ``CompFunctionVector``, whose documentation
says that they are collective. However, the code comes with a small set of features that facilitate MPI work and data
distribution in the host program, in the sense that *entire* ``FunctionTree``
objects can be located on different machines and communicated between them.
Also, a ``FunctionTree`` can be *shared* between several MPI processes
that are located on the *same* machine. This means that several processes have
read access to the same ``FunctionTree``, thus reducing the memory footprint,
as well as the need for communication.

The MPI features are available by including:

.. code-block:: cpp

    #include "MRCPP/Parallel"


The host program
----------------

In order to utilize the MPI features of MRCPP, the MPI instance must be
initialized (and finalized) by the host program, as usual:

.. code-block:: cpp

    MPI_Init(&argc, &argv);

    int size, rank;
    MPI_Comm_size(MPI_COMM_WORLD, &size); // Get MPI world size
    MPI_Comm_rank(MPI_COMM_WORLD, &rank); // Get MPI world rank

    MPI_Finalize();

Programs that use the banks or a ``CompFunctionVector`` in parallel call
``mrcpp::mpi::initialize`` and ``mrcpp::mpi::finalize`` instead of ``MPI_Init`` and
``MPI_Finalize``. Some of the processes are banks then. Use the communicators
``mrcpp::mpi::comm_wrk`` (all workers) and ``mrcpp::mpi::comm_share`` (workers on the
same machine) in this case, not ``MPI_COMM_WORLD`` as in the examples below.

For the shared memory features we must make sure that the ranks within a
communicator is actually located on the same machine. When running on
distributed architectures this can be achieved by creating separate
communicators for each physical machine, e.g. to split *MPI_COMM_WORLD*
into a new communicator group called *MPI_COMM_SHARE* that share the
same physical memory space:

.. code-block:: cpp

    // Initialize a new communicator called MPI_COMM_SHARE
    MPI_Comm MPI_COMM_SHARE;

    // Split MPI_COMM_WORLD into sub groups and assign to MPI_COMM_SHARE
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &MPI_COMM_SHARE);


Note that the main purpose of the shared memory feature of MRCPP is to avoid
memory duplication and reduce the memory footprint, it will **not**
automatically provide any work sharing parallelization for the construction of
the shared ``FunctionTree``.


Blocking communication
----------------------

.. doxygenfunction:: mrcpp::send_tree(FunctionTree<D, T> &tree, int dst, int tag, mrcpp::mpi_comm comm, int nChunks, bool coeff)
.. doxygenfunction:: mrcpp::recv_tree(FunctionTree<D, T> &tree, int src, int tag, mrcpp::mpi_comm comm, int nChunks, bool coeff)

Example
+++++++

A blocking send/receive means that the function call does not return until the
communication is completed. This is a simple and safe option, but can lead to
significant overhead if the communicating MPI processes are not synchronized.
The example needs at least two MPI processes.

.. code-block:: cpp

    mrcpp::FunctionTree<3> tree(MRA);

    
    // At this point tree is uninitialized on both rank 0 and 1


    // Only rank 0 projects the function
    if (rank == 0) mrcpp::project<3, double>(prec, tree, func);


    // At this point tree is projected on rank 0 but still uninitialized on rank 1


    // Sending tree from rank 0 to rank 1
    int tag = 111111; // Unique tag for each communication
    int src=0, dst=1; // Source and destination ranks
    if (rank == src) mrcpp::send_tree(tree, dst, tag, MPI_COMM_WORLD);
    if (rank == dst) mrcpp::recv_tree(tree, src, tag, MPI_COMM_WORLD);


    // At this point tree is projected on both rank 0 and 1


    // Rank 0 clear the tree
    if (rank == 0) tree.clear();


    // At this point tree is uninitialized on rank 0 but still projected on rank 1


Shared memory
-------------

.. doxygenclass:: mrcpp::SharedMemory
    :members:

.. doxygenfunction:: mrcpp::share_tree(FunctionTree<D, T> &tree, int src, int tag, mrcpp::mpi_comm comm)

Example
+++++++

The sharing of a ``FunctionTree`` happens in three steps: first a
``SharedMemory`` object is initialized with the appropriate shared memory
communicator; then this object is used in the ``FunctionTree`` constructor;
finally, *after* the ``FunctionTree`` has been properly computed, a call must
be made to the ``share_tree`` function. The reason for the last function call
is that the internal memory pointers needs to be updated *locally* on each MPI
process whenever the shared memory window has been updated.

The tree and the ``SharedMemory`` object must be destroyed before
``MPI_Finalize`` is called, here by putting them into a scope of their own. The
example needs at least two MPI processes on the same machine.

.. code-block:: cpp

    // Get rank within the shared group
    int rank;
    MPI_Comm_rank(MPI_COMM_SHARE, &rank);

    // Define master and worker ranks
    int master = 0;
    int worker = 1;

    {
        // The tree will be shared within the given communicator
        int mem_size = 1000; //MB
        mrcpp::SharedMemory<double> shared_mem(MPI_COMM_SHARE, mem_size);
        mrcpp::FunctionTree<3> tree(MRA, &shared_mem);

        // Master rank projects the tree
        if (rank == master) mrcpp::project<3, double>(prec, tree, func);

        // When a shared function is updated, it must be re-shared
        int tag = 333333; // Unique tag for each communication
        mrcpp::share_tree(tree, master, tag, MPI_COMM_SHARE);

        // Other ranks within the shared group can update the tree
        if (rank == worker) tree.rescale(2.0);

        // When a shared function is updated, it must be re-shared
        mrcpp::share_tree(tree, worker, tag, MPI_COMM_SHARE);
    } // The tree and the shared memory are deleted here
