Quickstart: generate a spectrum
===============================

The worked example is :doc:`Tutorial 2: Generate a spectrum
<tutorials/Brewster_v2_Tutorial_2_Make_a_Spectrum>`: configuration,
parameter initialization, forward model, instrumental processing, and plots.

Before you start
----------------

* Complete :doc:`installation`, including the Fortran build.
* Tutorial 2 uses a cloudy atmosphere with water and methane. Download the
  gas tables and Mie-cloud optical data it selects, and update their paths.
  It also uses the supplied observation and response files.
* Open the notebook from inside the Brewster repository, run the repository
  path cell first, then the rest in order in a fresh kernel. Stored outputs
  are from earlier runs, not proof your setup works.

What to inspect
---------------

* The ordered parameter list and the temperature profile.
* Native and instrument-processed spectra: finite flux, consistent units,
  and wavelength coverage for all observations and convolution kernels.

The randomly initialized atmosphere is illustrative; it is not expected to
match the observations. See :doc:`observations_instruments` for data and
response files and :doc:`model_components/index` for parameterizations.

Next step
---------

:doc:`first_retrieval`. Read :doc:`priors_likelihood` before choosing
initialization and prior settings.
