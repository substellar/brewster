Retrieval workflow
==================

In practice a retrieval needs two things from you: the observation and its R
file (:doc:`observations_instruments`), and a driver script that sets up and
starts the run (:doc:`driver_setup`). This page outlines the steps behind
them; the pages below cover them in detail. For a complete worked example on
Gliese 570D, see :doc:`first_retrieval`.

.. toctree::
   :maxdepth: 1
   :titlesonly:

   observations_instruments
   driver_setup
   priors_likelihood
   nautilus
   running_restarting_monitoring
   first_retrieval

1. Choose the model
-------------------

Select P–T, gas, chemistry, cloud, patch, and sampler options. Construct
``Retrieval_params`` and inspect ``re_params.dictionary``: its ordering is the
posterior-vector ordering.

2. Configure data and opacities
-------------------------------

Prepare matching observation and response tables
(:doc:`observations_instruments`). Construct ``ModelConfig`` with the
observation, distance, line-list path, cloud-opacity path, and instrument
settings; this builds the pressure and wavenumber grids and loads the opacity
tables.

3. Check the forward model
--------------------------

Before sampling, run the spectrum-generation tutorial and confirm that the
model covers the data wavelengths, flux units match, the convolution is
appropriate, and every parameter vector gives finite output.

4. Choose a sampler
-------------------

* ``samplemode="mcmc"``: ensemble MCMC; retrieves ``logg`` and ``r2d2``
  directly.
* ``samplemode="multinest"``: nested sampling with a mass/radius/distance
  parameterization.
* ``samplemode="nautilus"``: nested sampling sharing MultiNest's parameters,
  priors, and likelihood; see :doc:`nautilus`.

MCMC and nested-sampling default priors and joint checks differ and are
stored in different dictionary fields. Inspect them, and read
:doc:`priors_likelihood`, before choosing or comparing modes.

5. Save reproducibility products
--------------------------------

See :doc:`running_restarting_monitoring` for launching, checkpoints,
continuing MCMC, and progress files. Keep the chain or posterior samples (for
nautilus, ``*_nautilus_posterior.pic``) with:

* ``*_runargs.pic`` — numerical model inputs;
* ``*_configs.pic`` — retrieval and model configuration;
* ``*_opacities.pic`` — gas and CIA opacity subsets;
* ``*_cloudata.pic`` — cloud optical properties for cloudy runs.

Tutorial 4 and the cloud post-processing guide read these files.

6. Analyse the posterior
------------------------

Report posterior intervals, check sampler diagnostics, draw posterior
predictive spectra, examine P–T and abundance structures, and plot
contribution functions. For cloudy retrievals, compare the total cloud
photosphere with each component; the total is not a single condensate.
