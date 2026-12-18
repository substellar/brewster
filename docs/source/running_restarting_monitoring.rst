Running, continuing, and monitoring
===================================

For initial setup, see :doc:`first_retrieval`.

Run a retrieval
---------------

Run from the repository root, in the environment where the Fortran modules
were built, so local imports and data paths resolve. Check a representative
model before submitting a long job.

.. code-block:: bash

   export OMP_NUM_THREADS=1
   mpiexec -n 4 python my_retrieval.py

MCMC uses one master plus workers, so it needs at least two processes. On a
cluster, use your scheduler's allocation and MPI launcher. Start with a
single-node job: the runner's node-local file writes have not been reviewed
for multi-node runs.

For a new MCMC run, set ``model.fresh = 0``. The runner draws ``16 * ndim``
initial walkers and runs ``model.niter`` sampling iterations. With
``io.runtest = 0`` it first runs ``model.nburn`` burn-in iterations and resets
the sampler; ``io.runtest = 1`` skips this. A burn-in length is not a
convergence test.

Continue a previous MCMC run
----------------------------

Keep the same retrieval setup and set ``model.fresh = 1``. The runner reloads
walker positions from ``<runname>_last_nc.pic`` via ``io.chaindump``.

To preserve the old run's files, use a new run name (e.g. ``my_run_cont1``)
and copy ``my_run_last_nc.pic`` to ``my_run_cont1_last_nc.pic`` first. The
runner reads this copy and overwrites it at later checkpoints.

.. code-block:: python

   model.fresh = 1
   model.niter = 1000  # Additional sampling iterations; choose for your run.
   io.runname = "my_run_cont1"
   io.update_dictionary()
   io.chaindump = "/path/to/results/my_run_cont1_last_nc.pic"

``model`` and ``io`` are your ``ModelConfig`` and ``IOConfig`` objects. Set
``chaindump`` *after* ``IOConfig.update_dictionary()``, which regenerates
filenames. Launch with MPI as before.

* Keep parameter order, priors, observations, instrument settings, opacities,
  and compiled code identical to the previous run.
* The saved array must have shape ``(16 * ndim, ndim)`` with finite values;
  the loader does not repeat the prior-validity checks.
* Continuation starts a new sampler segment: chain history, random state, and
  acceptance counters are not restored, and iteration numbering restarts at
  one. ``model.niter`` counts additional iterations only.
* Reusing the old run name overwrites its snapshots, configuration products,
  progress files, and final sampler. ``io.chaindump`` is used for both reading
  and writing, so a new run name alone does not protect a checkpoint it still
  points to.
* Record which checkpoint started the continuation, and keep both segments
  for analysis without overlapping branches.

The demonstration driver in :doc:`first_retrieval` always starts a new run
and has no continuation option.

Saved progress and output paths
--------------------------------

* ``<runname>_last_nc.pic`` — walker positions for continuation.
* ``<runname>_snapshot.pic`` — chain and log probabilities at a checkpoint.
* ``<runname>.pk1`` — the completed sampler, saved after normal completion.
* ``<runname>_configs.pic`` and ``<runname>_runargs.pic`` — saved setup.
* ``<runname>_opacities.pic`` and, for cloudy models,
  ``<runname>_cloudata.pic`` — saved optical data.

Checkpoints are written at a fixed list of iterations in ``retrieval_run.py``
(first at 10, then 1000, last at 65000), not every iteration and not
necessarily at the end. The completed sampler may therefore hold later states
than the last position file, and a job killed by wall time or cancellation
has no guaranteed checkpoint.

* Final sampler and snapshot names are appended to ``io.outdir``, which needs
  a trailing path separator.
* ``io.chaindump``, ``io.statfile``, and ``io.rfile`` are used as given;
  relative paths resolve from the working directory.
* Checkpoints are overwritten non-atomically: copy them only after writing
  finishes, and investigate an unreadable pickle rather than continuing from it.
* The MCMC timing array supports at most 80,000 iterations per invocation.

Monitor a run
--------------

.. code-block:: bash

   tail -n 40 my_run.log
   cat /path/to/results/status_ball_my_run.txt
   tail -n 10 /path/to/results/runtimes_my_run.dat

The status file is updated every sampling iteration with the iteration,
walker positions, and acceptance fractions; opacity loading, initialization,
and burn-in come first. If progress stops, check the earliest error in the
job log and the scheduler state.

The status field ``Reduced Chi2`` is computed from the log posterior, not a
conventional reduced chi-squared. Acceptance fractions describe proposals, not
convergence: check traces, effective sample sizes, and posterior predictive
residuals (Tutorial 4 in :doc:`tutorials`; :doc:`priors_likelihood`).

Continue MultiNest sampling
---------------------------

MultiNest resumes from its native files under the prefix
``io.outdir + io.runname``. ``model.resume`` (default ``True``) is passed to
MultiNest, so relaunching the same driver continues if those files exist; set
it to ``False`` to start again under the same prefix. Resuming requires the
original files and an unchanged setup. ``model.fresh`` and ``io.chaindump``
apply only to MCMC. Use a new prefix for a new analysis, and see
:doc:`priors_likelihood` before comparing sampler results or evidence.

.. note::

   Before November 2026 the runner always passed ``resume=True`` and ignored
   ``model.resume``. Drivers that set ``model.resume = False`` now really do
   start again and overwrite the native files under that prefix.

After sampling, only MPI rank 0 reads the output and prints the evidence and
parameter summary. With ``io.make_arg_pickle = 1``, all ranks exit without
sampling once rank 0 has written the setup pickles.

Continue nautilus sampling
--------------------------

nautilus checkpoints to ``<outdir><runname>_nautilus.h5`` and also honours
``model.resume``. It does not check that a checkpoint matches the current
problem, so delete the file or change ``runname`` whenever the setup changes.
See :doc:`nautilus`.

For build, input, numerical, or MPI failures, see :doc:`troubleshooting`.
