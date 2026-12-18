Setting up the retrieval driver
===============================

A retrieval is launched from a short Python driver script. Once the
observation and R file are ready (:doc:`observations_instruments`), the driver
is the only file you write: it describes the instrument, chooses the
atmospheric model, sets paths and sampler options, and starts the run.

The template below is ``examples/G570D_emcee/mcmc_G570D.py``, a clear MCMC
retrieval of Gliese 570D. Copy it, edit it as described in the sections below,
and run it from the repository root.

.. literalinclude:: ../../examples/G570D_emcee/mcmc_G570D.py
   :language: python
   :lines: 1-7, 19-

A driver builds five objects in this order:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Object
     - Role
   * - ``utils.Instrument``
     - Observation, wavelength range, and R file.
   * - ``utils.Retrieval_params``
     - What is retrieved: sampler, chemistry, gases, P–T profile, clouds, and
       nuisance parameters. Its ``dictionary`` holds every parameter with its
       initialization and prior.
   * - ``utils.ModelConfig``
     - Model inputs and numerical settings: distance, opacity paths,
       bound-free/free-free opacity, and sampler settings.
   * - ``utils.IOConfig``
     - Output directory, run name, and which products to save.
   * - ``utils.ArgsGen``
     - Builds the pressure and wavenumber grids and loads the opacities, from
       the four objects above.

1. Instrument and observation
-----------------------------

``obspec`` is the observed spectrum as three rows (wavelength in µm, flux
density, uncertainty), loaded with ``unpack=True`` and passed as a Fortran-ordered
float64 array. ``Rfile`` is the matching R file, and ``wavelength_range`` (µm)
sets the model's opacity coverage; it does not mask the data. Mask and sort the
observation and R file together beforehand, as described in
:doc:`observations_instruments`.

2. Model choices
----------------

These variables are passed to ``Retrieval_params``:

* ``samplemode``: ``"mcmc"``, ``"multinest"``, or ``"nautilus"``. The nested
  samplers use a different parameterization and priors; see
  :doc:`priors_likelihood` and :doc:`nautilus`.
* ``chemeq``: 0 for free chemistry, 1 for chemical equilibrium.
* ``gaslist`` and ``gastype_list``: gas names and, in the same order, their
  profile types (``U`` uniform, ``N`` non-uniform, ``I`` inverted non-uniform).
  A list ending in ``k``, ``na`` is retrieved as one combined ``K_Na``
  parameter. See :doc:`model_components/gases`.
* ``ptype``: P–T profile type (1, 2, 3, 4, 7, or 9); see
  :doc:`model_components/temperature_pressure`.
* ``do_clouds``, ``npatches``, ``cloud_name``, ``cloud_type``,
  ``cloudpatch_index``, ``particle_dis``: one entry per cloud; for a clear
  atmosphere use the values in the template. See :doc:`model_components/clouds`.
* ``do_fudge``: 1 retrieves tolerance (error-inflation) parameters, one for
  each tolerance-flag value up to the largest flag in the R file; 0 uses the
  quoted uncertainties only.
* ``vrad``, ``vsini``: retrieve a radial velocity or rotational broadening.

Print ``re_params.dictionary`` or ``utils.get_all_parametres(re_params.dictionary)``
before going further: the order of that dictionary is the order of the
parameter vector.

3. Model configuration
----------------------

``ModelConfig(samplemode, do_fudge, cloudpath=...)`` takes the same
``samplemode`` and ``do_fudge`` as ``Retrieval_params``. Then set:

* ``dist``: distance in parsecs, fixed during the retrieval.
* ``xpath`` and ``xlist``: the opacity directory (with a trailing slash) and the
  gas manifest that lists the opacity file for each gas; see
  :doc:`model_components/opacities`.
* ``cloudpath``: the Mie-cloud directory, for cloudy runs.
* ``do_bff``: 1 adds H-minus bound-free/free-free opacity; see
  :doc:`model_components/gases`.
* Sampler settings: for MCMC ``niter`` (sampling iterations), ``nburn``, and
  ``fresh`` (0 for a new run, 1 to continue one; see
  :doc:`running_restarting_monitoring`); for the nested samplers, see
  :doc:`nautilus` and ``ModelConfig`` in :doc:`api`.

``ArgsGen`` and the runner read these attributes directly.
``update_dictionary()`` refreshes the stored dictionaries that are saved with
the run, so call it after the last change, as in the template.

4. Outputs
----------

``IOConfig`` sets where results go:

* ``outdir``: output directory, created if missing. Keep the trailing slash:
  file names are formed as ``outdir + runname + suffix``.
* ``runname``: prefix of every output file. Call ``update_dictionary()`` after
  changing it, because it regenerates the file names.
* ``runtest``: 1 (default) skips the MCMC burn-in stage; 0 runs ``nburn``
  burn-in iterations first.
* ``make_arg_pickle``: 2 (default) saves the run products and then samples; 1
  saves them and exits; 0 saves none.

For MCMC, the checkpoint (``<runname>_last_nc.pic``), status, and runtime files
are written to the directory the job is launched from, not ``outdir``; set
``io.chaindump``, ``io.statfile``, and ``io.rfile`` to full paths after
``update_dictionary()`` to keep them with the other products. The full list of
products is in :doc:`first_retrieval`.

5. Initialization and priors
----------------------------

Each parameter in ``re_params.dictionary`` has an ``initialization``, an
``MC_init_dis`` (MCMC starting distribution), an ``MC_prior_range`` (MCMC
bounds), and a ``Multinest_prior`` (nested samplers). Edit them in place after
constructing ``Retrieval_params``, for example:

.. code-block:: python

   re_params.dictionary['gas']['h2o']['params']['log_abund']['MC_init_dis'] = ['normal', -3.5, 0.5]
   re_params.dictionary['refinement_params']['params']['logg']['MC_init_dis'] = ['normal', 4.9, 0.1]

A normal ``MC_init_dis`` only sets where walkers start; the MCMC prior is set
by ``MC_prior_range`` and the joint checks. ``ArgsGen`` also takes
``Mass_priorange`` and ``R_priorange`` (default 1–80 Jupiter masses and
0.5–2 Jupiter radii). Read :doc:`priors_likelihood` before changing them.

6. Start the run
----------------

The last three lines build ``ArgsGen``, store it in ``settings``, and start the
sampler:

.. code-block:: python

   args_instance = utils.ArgsGen(re_params, model_config_instance, instrument_instance, obspec)
   settings.init(args_instance)
   retrieval_run.brewster_reterieval_run(re_params, model_config_instance, io_config_instance)

Before a long job, check the set-up with a forward model at a representative
parameter vector (:doc:`quickstart`), or with ``make_arg_pickle = 1`` to load
everything and save the run products without sampling. Then launch with MPI
from the repository root, as described in :doc:`running_restarting_monitoring`:

.. code-block:: bash

   export OMP_NUM_THREADS=1
   mpiexec -n 4 python my_retrieval.py

For a complete run with checks and a short test chain, see
:doc:`first_retrieval`. A MultiNest version of the same retrieval is in
``examples/G570D_nested/multinest_G570D.py``.
