/*
 * MRCPP, a numerical library based on multiresolution analysis and
 * the multiwavelet basis which provide low-scaling algorithms as well as
 * rigorous error control in numerical computations.
 * Copyright (C) 2021 Stig Rune Jensen, Jonas Juselius, Luca Frediani and contributors.
 *
 * This file is part of MRCPP.
 *
 * MRCPP is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * MRCPP is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with MRCPP.  If not, see <https://www.gnu.org/licenses/>.
 *
 * For information on the complete list of contributors to MRCPP, see:
 * <https://mrcpp.readthedocs.io/>
 */

#pragma once

#include "CompFunction.h"
#include "parallel.h"
#include "trees/NodeIndex.h"

namespace mrcpp {

using namespace mpi;

/**
 * @class deposit
 * @brief One entry of an account in the @ref Bank, either a function or an array
 */
struct deposit {
    CompFunction<3> *orb; ///< Function, for entries that store a function
    double *data;         ///< Array, for entries that store an array. The memory belongs to the account
    bool hasdata;         ///< Whether the entry stores an array
    int datasize;         ///< Size of the array, as a number of real numbers
    int id = -1;          ///< Identifier chosen by the worker
    int source;           ///< World rank of the worker that has stored the entry
};

/**
 * @class queue_struct
 * @brief Workers that wait for a function or an array that is not stored yet
 */
struct queue_struct {
    int id;                   ///< Identifier of the missing entry
    std::vector<int> clients; ///< World ranks of the waiting workers
};

/// @brief Messages from the workers to the banks. The values are used to interpret error messages
enum {
    CLOSE_BANK,              ///< 0: stop the bank
    CLEAR_BANK,              ///< 1: remove all data, currently not used
    NEW_ACCOUNT,             ///< 2: open an account
    CLOSE_ACCOUNT,           ///< 3: close an account
    GET_ORBITAL,             ///< 4: currently not used
    GET_FUNCTION_AND_WAIT,   ///< 5: get a function, wait until it is stored
    GET_FUNCTION_AND_DELETE, ///< 6: get a function if it is stored, and delete it in the bank
    SAVE_ORBITAL,            ///< 7: currently not used
    GET_FUNCTION,            ///< 8: get a function if it is stored
    SAVE_FUNCTION,           ///< 9: store a function
    GET_DATA,                ///< 10: get an array, wait until it is stored
    SAVE_DATA,               ///< 11: store an array
    SAVE_NODEDATA,           ///< 12: store the data of a function on a node
    GET_NODEDATA,            ///< 13: get the data of a function on a node
    GET_NODEBLOCK,           ///< 14: get the data of all functions on a node
    GET_ORBBLOCK,            ///< 15: get the data of a function on all nodes
    CLEAR_BLOCKS,            ///< 16: currently not used
    GET_MAXTOTDATA,          ///< 17: get the maximum size of the data
    GET_TOTDATA,             ///< 18: get the present size of the data
    INIT_TASKS,              ///< 19: set the number of tasks
    GET_NEXTTASK,            ///< 20: get the number of the next task
    PUT_READYTASK,           ///< 21: add an entry to a list of ready tasks
    DEL_READYTASK,           ///< 22: remove an entry from a list of ready tasks
    GET_READYTASK,           ///< 23: get a list of ready tasks
    GET_READYTASK_DEL,       ///< 24: get a list of ready tasks and empty it
};

/**
 * @class Bank
 *
 * @brief Storage for functions and arrays on separate MPI processes
 *
 * @details Some of the MPI processes are banks: they do not take part in the calculation, but store data that the
 * workers send to them, and send them back on request. In this way the workers can exchange data without knowing when
 * the others need them. The processes are divided by @ref mpi::initialize.
 *
 * There is one global object, `dataBank`. On a bank process it runs the function @ref open, which waits for messages.
 * On a worker it only sends messages. The data belong to accounts, which are independent of each other. The workers do
 * not use this class directly, but the classes @ref BankAccount for the data and @ref TaskManager for the distribution
 * of tasks.
 *
 * Functions and arrays are distributed over the banks by their identifiers. If there are more than two banks, one of
 * them is reserved for the tasks.
 *
 * @note Without MPI there are no banks, and nothing is stored.
 */
class Bank {
public:
    /// @brief Construct a bank without accounts
    Bank() = default;
    /// @brief Destroy the bank
    ~Bank();

    /**
     * @brief Wait for messages from the workers and answer them, until the bank is closed
     *
     * @details Called by @ref mpi::initialize on each bank process. Aborts if a message is for an account that does not
     * exist.
     */
    void open();

    /**
     * @brief Tell all banks to stop
     *
     * @warning Must be called by one worker only, after all others have finished their communication with the banks.
     * Called by @ref mpi::finalize, which does not wait for the other workers.
     */
    void close();
    /// @return Approximate maximum size of the data in MB, the largest value of all banks
    int get_maxtotalsize();
    /// @return Intended for the present size of the data in each bank, currently always empty
    std::vector<int> get_totalsize();

private:
    friend class BankAccount;
    friend class TaskManager;

    // used by BankAccount
    /**
     * @brief Open an account in all banks
     * @param iclient Rank of this process in @p comm
     * @param comm Communicator of the workers that use the account
     *
     * @return Identifier of the account, the same on all ranks and in all banks (not used without MPI)
     *
     * @warning Collective: all ranks of the communicator must call it.
     */
    int openAccount(int iclient, MPI_Comm comm);

    /**
     * @brief Close an account and open a new one
     * @param account Identifier of the account to be closed
     * @param iclient Rank of this process in @p comm
     * @param comm Communicator of the workers that use the account
     *
     * @return Identifier of the new account (not used without MPI)
     *
     * @warning Collective: all ranks of the communicator must call it.
     */
    int clearAccount(int account, int iclient, MPI_Comm comm);

    /**
     * @brief Close an account for this worker
     * @param account_id Identifier of the account
     *
     * @details The account is removed after all workers that use it have closed it.
     */
    void closeAccount(int account_id);

    // used by TaskManager;

    /**
     * @brief Open an account for the distribution of tasks
     * @param ntasks Number of tasks
     * @param iclient Rank of this process in @p comm
     * @param comm Communicator of the workers that share the tasks
     *
     * @return Identifier of the account (-1 without MPI)
     *
     * @warning Collective: all ranks of the communicator must call it.
     */
    int openTaskManager(int ntasks, int iclient, MPI_Comm comm);

    /**
     * @brief Close an account for the distribution of tasks for this worker
     * @param account_id Identifier of the account
     *
     * @details The account is removed after all workers that use it have closed it.
     */
    void closeTaskManager(int account_id);

    // used internally by Bank;
    /// @brief Remove all accounts in the list @ref accounts
    void clear_bank();

    /**
     * @brief Delete an account and all its data, on the bank itself
     * @param account Identifier of the account, aborts if it does not exist
     */
    void remove_account(int account);

    #ifdef MRCPP_HAS_MPI
    long long totcurrentsize = 0ll;                     ///< Size of the data in all accounts, in kB
    long long maxsize = 0;                              ///< Maximum of the total size of the data, in kB
    #endif
    std::vector<int> accounts;                          ///< List of accounts for @ref clear_bank
    std::map<int, std::vector<deposit> *> get_deposits; ///< Entries of each account, the first one is not used
    std::map<int, std::map<int, int> *> get_id2ix;     ///< For each account: position of an entry (zero: not stored)
    std::map<int, std::map<int, int> *> get_id2qu;     ///< For each account: position in the queue (zero: nobody waits)
    std::map<int, std::vector<queue_struct> *> get_queue;            ///< For each account: waiting workers, the first entry is not used
    std::map<int, std::map<int, std::vector<int>> *> get_readytasks; ///< For each account: lists of ready tasks
    std::map<int, long long> currentsize;                            ///< Size of the data in each account, in kB
};

/**
 * @class BankAccount
 *
 * @brief Account for functions and arrays in the @ref Bank, used by the workers
 *
 * @details The data are identified by a number that the caller chooses, and every worker of the communicator can read
 * what another one has stored.
 *
 * There are two independent types of data:
 * - functions and arrays, with one identifier (`put_func`, `put_data` etc.), which cannot be used for both,
 * - blocks of node data, with one identifier for the function and one for the node (`put_nodedata`, `get_nodeblock` and
 *   `get_orbblock`). They are used to transpose the data: stored for each function, and read for each node, or the
 *   other way round.
 *
 * Each identifier should be used only once. If a function or an array is stored again under the same identifier, it
 * must have the same type and size: the old data are then overwritten and a warning is printed. Node data must be
 * stored only once for each function and node. Use @ref clear to start again.
 *
 * The functions that store data do not wait until the bank has them. Another worker may not find them yet, unless it
 * uses a function that waits (`get_func` with @p wait, `get_data`). There is no such function for node data: all workers
 * must have stored them before, see @ref mpi::barrier.
 *
 * All data are deleted when the account is closed by all workers.
 *
 * @note Without MPI nothing is stored, and all functions return without changing their arguments.
 *
 * @warning With MPI there must be at least one bank. This is not the case if the program runs with a single process.
 *
 * @warning All functions communicate with a bank: they must not be called in a parallel region of OpenMP.
 *
 * @warning Do not copy the object, since each copy closes the account. Two groups of workers must not open accounts at
 * the same time.
 */
class BankAccount {
public:
    /**
     * @brief Open a new account
     * @param iclient Rank of this process in @p comm
     * @param comm Communicator of the workers that use the account, by default all workers
     *
     * @warning Collective: all ranks of the communicator must call it.
     */
    BankAccount(int iclient = wrk_rank, MPI_Comm comm = comm_wrk);
    /// @brief Close the account for this worker, it is removed after all workers have closed it
    ~BankAccount();
    int account_id = -1; ///< Identifier of the account, the same on all workers (not used without MPI)
    /**
     * @brief Delete all data and continue with a new, empty account
     * @param i Rank of this process in @p comm
     * @param comm Communicator, the same as in the constructor
     *
     * @details With MPI the identifier @ref account_id changes.
     *
     * @warning Collective: all ranks of the communicator must call it.
     */
    void clear(int i = wrk_rank, MPI_Comm comm = comm_wrk);
    //    int put_orb(int id, ComplexFunction &orb);
    //    int get_orb(int id, ComplexFunction &orb, int wait = 0);

    /**
     * @brief Get a function and delete it in the bank
     * @param id Identifier of the function, not negative
     * @param[in,out] orb Function to be overwritten, see @ref recv_function
     *
     * @return 1 if the function was found, 0 if not (the argument is then unchanged). Always 1 without MPI
     */
    int get_func_del(int id, CompFunction<3> &orb);

    /**
     * @brief Store a copy of a function in a bank
     * @param id Identifier of the function, not negative
     * @param[in] func Function with one component, without generated nodes
     *
     * @return Always 1
     */
    int put_func(int id, CompFunction<3> &func);

    /**
     * @brief Get a function
     * @param id Identifier of the function, not negative
     * @param[in,out] func Function to be overwritten, see @ref recv_function
     * @param wait Zero: return immediately if the function is not stored, otherwise: wait until a worker has stored it,
     * for ever if none does
     *
     * @return 1 if the function was found, 0 if not (the argument is then unchanged). Always 1 without MPI
     */
    int get_func(int id, CompFunction<3> &func, int wait = 0);

    /**
     * @brief Store an array in a bank under a given identifier
     * @param id Identifier of the array, not negative
     * @param size Number of elements
     * @param[in] data Array with real numbers
     *
     * @return Always 1
     */
    int put_data(int id, int size, double *data);

    /**
     * @brief Intended to store an array of complex numbers under a given identifier
     * @param id Identifier of the array, not negative
     * @param size Number of elements
     * @param[in] data Array with complex numbers
     *
     * @return Always 1
     *
     * @note Not tested, do not use it.
     */
    int put_data(int id, int size, ComplexDouble *data);

    /**
     * @brief Get an array that is stored under a given identifier
     * @param id Identifier of the array, not negative
     * @param size Number of elements, must be the same as in `put_data`
     * @param[out] data Array for the real numbers
     *
     * @details If there are no data yet, this function waits until a worker has stored them, for ever if none does.
     *
     * @return Always 1
     */
    int get_data(int id, int size, double *data);

    /**
     * @brief Intended to get an array of complex numbers that is stored under a given identifier
     * @param id Identifier of the array, not negative
     * @param size Number of elements, must be the same as in `put_data`
     * @param[out] data Array for the complex numbers
     *
     * @return Always 1
     *
     * @note Not tested, do not use it.
     */
    int get_data(int id, int size, ComplexDouble *data);

    /**
     * @brief Intended to store an array in a bank under the index of a node
     * @param nIdx Index of the node
     * @param size Number of elements
     * @param[in] data Array with real numbers
     *
     * @return Always 1
     *
     * @note Not tested, do not use it.
     */
    int put_data(NodeIndex<3> nIdx, int size, double *data);

    /**
     * @brief Intended to store an array in a bank under the index of a node
     * @param nIdx Index of the node
     * @param size Number of elements
     * @param[in] data Array with complex numbers
     *
     * @return Always 1
     *
     * @note Not tested, do not use it.
     */
    int put_data(NodeIndex<3> nIdx, int size, ComplexDouble *data);

    /**
     * @brief Intended to get an array by the index of a node
     * @param nIdx Index of the node
     * @param size Number of elements
     * @param[out] data Array for the real numbers
     *
     * @return Always 1
     *
     * @note Not tested, do not use it.
     */
    int get_data(NodeIndex<3> nIdx, int size, double *data);

    /**
     * @brief Intended to get an array by the index of a node
     * @param nIdx Index of the node
     * @param size Number of elements
     * @param[out] data Array for the complex numbers
     *
     * @return Always 1
     *
     * @note Not tested, do not use it.
     */
    int get_data(NodeIndex<3> nIdx, int size, ComplexDouble *data);

    /**
     * @brief Store the data of a function on one node
     * @param id Identifier of the function
     * @param nodeid Identifier of the node, not negative
     * @param size Number of elements, must be the same for all functions on this node
     * @param[in] data Array with real numbers
     *
     * @return Always 1
     */
    int put_nodedata(int id, int nodeid, int size, double *data);

    /**
     * @brief Store the data of a function on one node
     * @param id Identifier of the function
     * @param nodeid Identifier of the node, not negative
     * @param size Number of elements, must be the same for all functions on this node
     * @param[in] data Array with complex numbers
     *
     * @return Always 1
     */
    int put_nodedata(int id, int nodeid, int size, ComplexDouble *data);

    /**
     * @brief Intended to get the data of a function on one node, which must have been stored before
     * @param id Identifier of the function
     * @param nodeid Identifier of the node, not negative
     * @param size Number of elements
     * @param[out] data Array for the real numbers
     * @param[in] idVec Not used
     *
     * @return Always 1
     *
     * @note Not tested, do not use it.
     */
    int get_nodedata(int id, int nodeid, int size, double *data, std::vector<int> &idVec);

    /**
     * @brief Intended to get the data of a function on one node, which must have been stored before
     * @param id Identifier of the function
     * @param nodeid Identifier of the node, not negative
     * @param size Number of elements
     * @param[out] data Array for the complex numbers
     * @param[in] idVec Not used
     *
     * @return Always 1
     *
     * @note Not tested, do not use it.
     */
    int get_nodedata(int id, int nodeid, int size, ComplexDouble *data, std::vector<int> &idVec);

    /**
     * @brief Get the data of all functions on one node
     * @param nodeid Identifier of the node, not negative
     * @param[out] data Array for the real numbers, with space for all functions stored on the node. The data of the
     * functions follow each other
     * @param[out] idVec Identifiers of the functions, in the order of the data. Empty if nothing is stored for the node
     *
     * @details The functions are in the order in which the bank has received them. This function does not wait for data
     * that are not stored yet.
     *
     * @return Always 1
     */
    int get_nodeblock(int nodeid, double *data, std::vector<int> &idVec);

    /**
     * @brief Get the data of all functions on one node
     * @param nodeid Identifier of the node, not negative
     * @param[out] data Array for the complex numbers, with space for all functions stored on the node. The data of the
     * functions follow each other
     * @param[out] idVec Identifiers of the functions, in the order of the data. Empty if nothing is stored for the node
     *
     * @details The functions are in the order in which the bank has received them. This function does not wait for data
     * that are not stored yet.
     *
     * @return Always 1
     */
    int get_nodeblock(int nodeid, ComplexDouble *data, std::vector<int> &idVec);

    /**
     * @brief Get the data of one function on all nodes that are stored in one of the banks
     * @param orbid Identifier of the function
     * @param[out] data Array with the real numbers, allocated here. The data of the nodes follow each other
     * @param[out] nodeidVec Identifiers of the nodes, in the order of the data. Empty if nothing is stored for the
     * function
     * @param bankstart Number that selects the bank, from 0 to @ref bank_size - 1
     *
     * @details The nodes are distributed over all banks: call this function for each value of @p bankstart to get all
     * of them. The number of elements can be different for each node. Data that are not stored yet are missing.
     *
     * @return Always 1
     *
     * @warning The array must be deleted by the caller with `delete[]`, also if it is empty. Without MPI nothing is
     * allocated and the pointer is not changed.
     */
    int get_orbblock(int orbid, double *&data, std::vector<int> &nodeidVec, int bankstart);

    /**
     * @brief Get the data of one function on all nodes that are stored in one of the banks
     * @param orbid Identifier of the function
     * @param[out] data Array with the complex numbers, allocated here. The data of the nodes follow each other
     * @param[out] nodeidVec Identifiers of the nodes, in the order of the data. Empty if nothing is stored for the
     * function
     * @param bankstart Number that selects the bank, from 0 to @ref bank_size - 1
     *
     * @details The nodes are distributed over all banks: call this function for each value of @p bankstart to get all
     * of them. The number of elements can be different for each node. Data that are not stored yet are missing.
     *
     * @return Always 1
     *
     * @warning The array must be deleted by the caller with `delete[]`, also if it is empty. Without MPI nothing is
     * allocated and the pointer is not changed.
     */
    int get_orbblock(int orbid, ComplexDouble *&data, std::vector<int> &nodeidVec, int bankstart);
};

/**
 * @class TaskManager
 *
 * @brief Distribution of tasks to the workers during the calculation
 *
 * @details The tasks are numbered from 0. Each worker asks for the next number when it has finished its previous task,
 * such that fast workers get more tasks. The counter is on one of the banks (@ref mpi::task_bank).
 *
 * In addition the manager has lists of ready tasks: a worker can report that the result j is ready for the list i, and
 * another worker can ask for all entries of this list. The meaning of the two numbers is up to the caller.
 *
 * Without banks, i.e. without MPI or with a single process, the counter is local and there are no lists.
 *
 * @warning Use only one task manager at a time. All workers must have finished the loop over its tasks before the next
 * one is constructed, see @ref mpi::barrier. Functions for a @ref CompFunctionVector, e.g. `rotate`, also use one.
 *
 * @warning The functions communicate with a bank: they must not be called in a parallel region of OpenMP. Do not copy
 * the object, since each copy closes the account.
 */
class TaskManager {
public:
    /**
     * @brief Construct the manager for a given number of tasks
     * @param ntasks Number of tasks
     * @param iclient Rank of this process in @p comm
     * @param comm Communicator of the workers that share the tasks, by default all workers
     *
     * @warning Collective: all ranks of the communicator must call it.
     */
    TaskManager(int ntasks, int iclient = wrk_rank, MPI_Comm comm = comm_wrk);
    /// @brief Close the manager for this worker
    ~TaskManager();
    /// @return Number of the next task, or -1 if all tasks have been assigned
    int next_task();

    /**
     * @brief Add an entry to a list of ready tasks
     * @param i Number of the list
     * @param j Entry
     *
     * @details The entry can be visible before data that were stored in a @ref BankAccount earlier.
     */
    void put_readytask(int i, int j);

    /**
     * @brief Remove an entry from a list of ready tasks
     * @param i Number of the list
     * @param j Entry, only the first one with this value is removed
     */
    void del_readytask(int i, int j);

    /**
     * @brief Get a list of ready tasks
     * @param i Number of the list
     * @param del 1: empty the list afterwards, otherwise: keep it
     *
     * @return All entries of the list, can be empty
     */
    std::vector<int> get_readytask(int i, int del);
    int account_id = -1; ///< Identifier of the account (-1 without banks)
    int task = 0;        ///< Next task, only used without banks
    int n_tasks = 0;     ///< Number of tasks, only used without banks
};

int const message_size = 7; ///< Largest number of integers in a message to a bank

} // namespace mrcpp
