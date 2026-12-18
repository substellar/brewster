Nested sampling with nautilus
=============================

``samplemode="nautilus"`` runs a retrieval with the
`nautilus <https://nautilus-sampler.readthedocs.io/en/stable/>`_ nested
sampler instead of MultiNest. Its neural-network bounds often need fewer
likelihood calls than MultiNest, but each forward-model call is no faster:
compare MultiNest's call count and per-call time before expecting a speed-up.

Relation to MultiNest
---------------------

nautilus samples the same probability model as MultiNest:

* Same parameter vector (including retrieved mass ``M`` and radius ``R``) and
  unchanged ``Multinest_prior`` specifications.
* Same unit-cube prior transform, ``Priors.Priors``.
* Same prior terms inside ``test_module.lnlike``: the type-1 smoothing density
  and the type-4 and type-7 (non-inversion) temperature checks.

See :doc:`priors_likelihood` for these conventions and the differences from
the MCMC prior. An existing MultiNest driver needs only the sampler settings
below.

Installation
------------

.. code-block:: bash

   pip install nautilus-sampler

Checkpointing also needs ``h5py`` (in ``requirements.txt``). nautilus is
imported only in the nautilus branch of ``retrieval_run.py``, but the runner
imports emcee and PyMultiNest at module level, so those must be importable
too.

Driver settings
---------------

Copy a MultiNest driver and change the sampler block:

.. code-block:: python

   samplemode = "nautilus"

   model_config_instance = utils.ModelConfig(samplemode, do_fudge, cloudpath=cloudpath)
   # ... dist, xlist, xpath, do_bff etc. as before ...
   model_config_instance.n_live = 2000               # live points
   model_config_instance.n_batch = 510               # likelihood calls per batch
   model_config_instance.n_networks = 4              # neural networks per bound
   model_config_instance.f_live = 0.01               # exploration stopping fraction
   model_config_instance.n_eff = 10000               # target effective sample size
   model_config_instance.discard_exploration = True  # unbiased posterior and evidence
   model_config_instance.resume = True               # continue from an existing checkpoint
   model_config_instance.update_dictionary()

   re_params = utils.Retrieval_params(samplemode=samplemode, ...)  # as before

These are the ``ModelConfig`` defaults, except ``n_batch``: its default
``None`` lets nautilus pick the smallest multiple of the MPI worker count that
is at least 100. MultiNest settings (``n_live_points``,
``sampling_efficiency``, ``evidence_tolerance``) are ignored; priors are set
through ``Multinest_prior`` as usual.

.. list-table:: nautilus settings
   :header-rows: 1
   :widths: 22 78

   * - Setting
     - Meaning
   * - ``n_batch``
     - Points evaluated together before the sampler updates. Use a multiple
       of the worker count (MPI ranks minus one), e.g. 255 or 510 on 256
       ranks, so no worker idles. Keep it well below ``n_live``: one batch
       comes from one bound.
   * - ``n_live``
     - Points used to train each bound. More gives better high-dimensional
       bounds but more likelihood calls. Not comparable with MultiNest's
       ``n_live_points``. Start with 2000–3000 for ~30 parameters; increase
       if repeated runs disagree.
   * - ``n_networks``
     - Networks per bound. More is more reliable but slower to train.
   * - ``f_live``
     - Exploration stops when the live set holds less than this fraction of
       the evidence. ``0.01`` is much stricter than MultiNest's
       ``evidence_tolerance = 0.5``.
   * - ``n_eff``
     - Target effective sample size of the weighted posterior, counted after
       discarding exploration points.
   * - ``discard_exploration``
     - Drops points from bounds that were later refined. Keep ``True`` for an
       unbiased posterior and evidence.

With ``model.verbose = True`` the log shows ``f_live`` falling during
exploration and ``N_eff`` rising during sampling.

Running
-------

.. code-block:: bash

   export OMP_NUM_THREADS=1
   mpiexec -n 256 python my_nautilus_driver.py

Do not use ``python -m mpi4py.futures``, despite the nautilus documentation:
every rank must run the driver so that ``settings.runargs`` and the
shared-memory opacity arrays exist on every worker. The runner uses the
schwimmbad ``MPIPool``, as for MCMC. Rank 0 runs the sampler, prior transform,
and network training; the other ranks evaluate ``lnlike``.

Checkpointing and outputs
-------------------------

The sampler state is saved to ``<outdir><runname>_nautilus.h5`` after each
shell during exploration and after each batch during sampling.

* ``model.resume = True``: a new job continues from the file, so a long
  retrieval can span several queue jobs. Restarting a finished run repeats no
  likelihood calls and rewrites the outputs.
* ``model.resume = False``: the checkpoint is overwritten and the run starts
  from scratch.

nautilus does not check that a checkpoint belongs to the same problem. Delete
the ``.h5`` file, or change ``runname``, whenever gases, priors, P–T type,
clouds, data, or wavelength range change.

At the end, rank 0 writes ``<outdir><runname>_nautilus_posterior.pic``, a
dictionary with these keys:

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Key
     - Contents
   * - ``param_names``
     - Parameter names in parameter-vector order.
   * - ``points``
     - Weighted posterior samples in physical units, shape
       ``(n_samples, n_params)``.
   * - ``log_w``
     - Unnormalized log weights of ``points``.
   * - ``log_l``
     - Log likelihood of ``points``, including the type-1 smoothing term.
   * - ``points_equal_weight``, ``log_l_equal_weight``
     - An equal-weight resample and its log likelihood, for quick looks.
   * - ``log_z``
     - Log evidence.
   * - ``n_eff``, ``n_like``
     - Effective sample size and total number of likelihood calls.

Use the weighted samples for reported values:

.. code-block:: python

   import pickle
   import numpy as np

   with open(outdir + runname + "_nautilus_posterior.pic", "rb") as handle:
       res = pickle.load(handle)
   names = res["param_names"]
   w = np.exp(res["log_w"] - np.max(res["log_w"]))
   w = w / np.sum(w)

   i = names.index("M")  # mass in Jupiter masses
   mean = np.sum(w * res["points"][:, i])
   std = np.sqrt(np.sum(w * (res["points"][:, i] - mean) ** 2))

For corner plots, pass ``weights=w`` to ``corner``, or use
``points_equal_weight`` (a degraded version of the weighted posterior). The
templates in :doc:`postprocessing` do not yet read nautilus output.

Caveats and validation status
-----------------------------

* ``log_z`` has no reported uncertainty; use repeated runs before comparing
  evidences.
* For type-1 P–T profiles the smoothing term is inside the likelihood for both
  nested samplers, so ``log_z`` is not comparable with other P–T types.
* An exception in ``lnlike`` on a worker leaves the MPI pool waiting instead
  of stopping the job (schwimmbad behaviour). If a job stalls, look for a
  Python traceback in the log.
* Network training on rank 0 grows with the number of parameters; check its
  cost in the first run's log.

Tested: identical parameter vectors and prior transforms between MultiNest and
nautilus, and an MPI toy problem with known evidence, including resuming from
a checkpoint. **Not yet done:** a side-by-side full Brewster retrieval against
MultiNest on the same target (posteriors, ``log_z``, likelihood calls, wall
time). Do that comparison before using nautilus for production retrievals.
