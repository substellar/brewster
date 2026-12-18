First retrieval: Gliese 570D
============================

A short ensemble-MCMC run on the supplied Gliese 570D spectrum, covering
setup, sampling, and chain inspection. Ten iterations are a software check,
not a converged retrieval or a published measurement. The driver is
syntax-checked; a full sampling run with external opacity data is not yet
validated.

Prerequisites and data
----------------------

Complete :doc:`installation` and :doc:`quickstart` first, and use Python and
compiled modules from the same environment. The MCMC runner needs emcee,
schwimmbad, mpi4py, and an MPI launcher. It also imports PyMultiNest
unconditionally, so PyMultiNest and its native library must be installed
(they are not in ``requirements.txt``).

Run from the repository root. Inputs (formats explained in
:doc:`observations_instruments`):

* ``examples/example_data/G570D_2MHcalib.dat``: wavelength (µm), flux density
  (W m\ :sup:`-2` micrometre\ :sup:`-1`), uncertainty.
* ``examples/example_data/G570D_R_file.txt``: resolving power, wavelength,
  tolerance flag, scale flag.
* ``data/gaslistR10K.dat`` and its matching downloaded opacity files.
* ``data/CIA_DS_aug_2015.dat`` and ``data/chem_eq_tables_P3K.pic`` (the
  chemistry table is loaded even with free chemistry and BFF disabled).

Distance is fixed at 5.84 pc (no uncertainty propagated). The model interval
is 1.0–2.5 µm; check that both input files cover it. ``wavelength_range``
selects opacity coverage, not an observation mask, so prepare matching data
and R files for any other interval.

Model and statistical choices
-----------------------------

See :doc:`priors_likelihood` for the probability model and sampler constraints.

* One clear column, uniform free-chemistry abundances, type-2
  Madhusudhan–Seager P–T profile.
* Gases: H2O, CO, CO2, CH4, NH3, H2S, K, Na; K and Na are combined into
  ``K_Na`` (see :doc:`model_components/gases`). CIA on; BFF off.
* Type 2 (rather than the supplied driver's type-1 spline) keeps the
  parameter list short and avoids the spline smoothing hyperparameter. This
  is a teaching setup, not a reproduction of a published retrieval.
* ``do_fudge=0`` (quoted variances only); no segment scales or rotational
  broadening; a wavelength offset is retrieved.
* The likelihood is diagonal Gaussian over each instrument region's points,
  including normalization, with no spectral covariance.

MCMC bounds set by the driver:

.. list-table:: Independent MCMC bounds
   :header-rows: 1
   :widths: 25 25 50

   * - Parameter
     - Open interval
     - Convention
   * - Each gas parameter
     - (-12, 0)
     - Base-10 log volume mixing ratio; includes the combined alkali parameter.
   * - ``alpha1``, ``alpha2``
     - (0, 1)
     - Type-2 profile coefficients; see the P–T guide.
   * - ``logP1``, ``logP3``
     - (-4, 2.4)
     - Base-10 log pressure in bar.
   * - ``T3``
     - (500, 3500)
     - Temperature in K.
   * - ``logg``
     - (0, 6)
     - Base-10 gravity in cm s\ :sup:`-2`.
   * - ``r2d2``
     - (0, 1)
     - Dimensionless :math:`(R/d)^2`; constrained further by mass and radius.
   * - ``dlambda``
     - (-0.01, 0.01)
     - Additive wavelength shift in micrometres.

Normal ``MC_init_dis`` settings only set starting positions; the prior is
uniform inside these bounds. Joint constraints also require ordered
transition pressures, an accepted P–T profile, summed gas VMR below 1, and
derived mass in (1, 80) M\ :sub:`Jup` and radius in (0.5, 2) R\ :sub:`Jup`.
These cuts correlate gravity and flux scaling and change the marginal priors;
inspect :mod:`Priors` before interpreting them.

Existing code conventions (recorded, not changed here):

* The MCMC radius check uses 69,911 km per R\ :sub:`Jup`; initialization
  uses 71,492 km.
* ``TPmod`` floors type-2 profiles at 100 K and caps them at 4000 K. A finite
  prior does not guarantee every layer lies inside the opacity tables.

Download and check the driver
-----------------------------

Download :download:`g570d_first_retrieval.py
<examples/g570d_first_retrieval.py>` into the repository root. It defines all
initialization distributions and bounds above and uses NumPy seed 570 (exact
reproducibility also depends on code, dependencies, opacity files, and
environment).

Evaluate three prior-valid initial states without sampling:

.. code-block:: bash

   python g570d_first_retrieval.py --opacities /path/to/Linelists --check

This loads the gas tables and prints the parameter order, walker count, three
finite log-posterior values, and a completion message. It does not guarantee
later proposals are valid or that results are accurate. Diagnose
initialization failures from the reported rejection reason rather than
raising retry limits.

Run a short sampling demonstration
----------------------------------

Use one node with at least two MPI processes (one master, the rest workers);
four is a reasonable start, memory and cores permitting. Opacity arrays are
shared within a node, so this example is single-node.

.. code-block:: bash

   export OMP_NUM_THREADS=1
   mpiexec -n 4 python g570d_first_retrieval.py \
       --opacities /path/to/Linelists \
       --output results/g570d_demo --runname g570d_demo --iterations 10

* The output directory must not already exist; use a new one per run.
* On a cluster, run inside an allocated job with the matching environment and
  MPI modules.
* The runner sets ``nwalkers = 16 * ndim``: 15 parameters → 240 walkers, so
  10 iterations ≈ 2,400 proposals plus initial evaluations. This can still
  take a while; measure memory and runtime locally.
* ``runtest=1`` skips the separate burn-in stage, so every saved iteration
  (including transients) belongs to the demonstration chain.

Outputs and progress
--------------------

Products in ``results/g570d_demo``:

.. list-table:: Saved products
   :header-rows: 1

   * - Filename
     - Contents
   * - ``g570d_demo.pk1``
     - Completed emcee sampler, saved after the requested iterations.
   * - ``g570d_demo_snapshot.pic``
     - ``[chain, log_probability]`` at scheduled checkpoints, including iteration 10.
   * - ``g570d_demo_last_nc.pic``
     - Walker positions from the most recent scheduled checkpoint.
   * - ``g570d_demo_runargs.pic``
     - Forward-model arguments, with shared opacity arrays saved separately.
   * - ``g570d_demo_configs.pic``
     - Retrieval, model, and IO configuration objects.
   * - ``g570d_demo_opacities.pic``
     - Gas and CIA arrays; this file can be large.
   * - ``status_ball_g570d_demo.txt``
     - Latest iteration, acceptance fractions, and walker positions.
   * - ``runtimes_g570d_demo.dat``
     - Recorded cycle timing information.

* Clear runs write no cloud-data pickle.
* Snapshots are saved at hard-coded iterations, not necessarily the final
  one; use the final sampler for a completed run.
* The status ``Reduced Chi2`` is computed from the log posterior (including
  likelihood normalization and prior terms), so it is not a conventional
  reduced χ²; compute residual diagnostics separately.
* Status and timing files are overwritten or updated during the run.

Inspect the chain
-----------------

Use :doc:`Tutorial 4: Analyse a clear-atmosphere retrieval
<tutorials/Brewster_v2_Tutorial_4_Clear_Retrieval_Analysis>` to load the
results, plot parameter distributions, and compare model spectra with the
data. Set its result path and run name to yours, and use the saved
configuration for parameter labels.

The expected chain shape is ``(240, 10, 15)`` (walkers, iterations,
parameters). Trace plots and acceptance fractions are operational checks, not
convergence evidence; do not report posterior intervals from this run. Only
load trusted pickle files in a compatible Brewster environment.

Move toward scientific analysis
-------------------------------

* Use a fresh output directory and more iterations; keep the driver settings
  and exact opacity manifest with each run.
* The runner's timing array has 80,000 entries, so do not request more than
  80,000 iterations per invocation without fixing that limit.
* Changing ``model.nwalkers`` in the driver does not override the automatic
  walker count.
* Set burn-in from the traces, estimate autocorrelation only for long enough
  chains, assess effective sample sizes, and compare independently
  initialized runs.
* Before reporting physical results, check prior-boundary pile-up, residuals,
  posterior predictive spectra, P–T structures, and sensitivity to opacity
  resolution and model choices. Good acceptance or a good-looking fit is not
  enough.

This driver always starts a new chain; to continue an MCMC run with
``model.fresh = 1``, see :doc:`running_restarting_monitoring`. For derived
luminosity, temperature, radius, and mass, see the limitations in
:doc:`postprocessing`.
