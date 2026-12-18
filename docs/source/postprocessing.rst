Post-processing
===============

Post-processing evaluates spectra for posterior samples over a wider
wavelength range and derives bolometric luminosity, effective temperature,
radius, and mass. Run the forward models in parallel on a cluster, then
analyse the output array locally.

Driver and helper
-----------------

The root-level driver ``mcnuggets_TEMPLATE.py`` restores the v2 retrieval
configuration, distributes samples over MPI ranks, and writes
``<runname>_postprod.pic``. Its helper ``nugbits_TEMPLATE.py`` evaluates each
sample and appends ``l_bol``, ``t_ff``, ``R``, and ``M``. (The older
``mcnuggets_general.py`` uses a different helper and output layout; do not use
it here.)

Prepare the retrieval and cluster environment
---------------------------------------------

Keep these files together in ``outdir``:

* ``<runname>_runargs.pic``: the saved v2 model arguments, including distance,
  gas list, pressure grid, and opacity paths.
* ``<runname>_configs.pic``: the configuration dictionary containing
  ``re_params``, which defines the retrieval parameter order.
* ``<runname>.pk1`` for ``fin = 1``: a completed sampler with ``chain`` and
  ``lnprobability`` attributes; or ``<runname>_snapshot.pic`` for ``fin = 0``:
  the saved ``(chain, probs)`` pair.
* ``<runname>_cloudata.pic`` when ``re_params.dictionary['cloud']`` is nonempty.

The cluster needs a Brewster environment and compiled modules compatible with
the saved retrieval, ``mpi4py`` with a compatible MPI, the molecular opacity
files referenced by the saved arguments, and ``data/CIA_DS_aug_2015.dat``. Run
from the repository root so local imports and relative data paths resolve.

The driver rebuilds molecular and CIA opacities for the expanded wavelength
interval rather than reusing the retrieval's narrow-band array. Check
``args_instance.xpath`` and ``args_instance.xlist`` on the cluster, and make
sure every opacity source covers the chosen interval.

Configure a run
---------------

Copy ``mcnuggets_TEMPLATE.py`` to e.g. ``mcnuggets_my_run.py`` and edit these
assignments (they are not command-line arguments):

.. code-block:: python

   runname = "my_retrieval"
   outdir = "/path/to/retrieval/results/"  # Keep the trailing slash.
   fin = 0                              # 0: snapshot; 1: completed sampler.
   sigDist = 0.02                        # Distance uncertainty in pc; example only.
   sigPhot = 0.02                        # Flux-calibration uncertainty in magnitudes.
   w1 = 0.7                             # Wavelength limits in micrometres.
   w2 = 20.0
   testrun = 1
   testlen = 10
   xpath = None                         # Override the saved opacity directory.
   xlist = None                         # Override the saved gas manifest.

* Set ``xpath`` and ``xlist`` when cluster paths differ from those saved with
  the retrieval; relative paths resolve against the Brewster directory, not
  the launch directory.
* Use uncertainties appropriate to your observations. ``sigDist`` is on
  distance, not parallax; ``sigPhot`` is in magnitudes, not a fractional flux
  uncertainty.
* ``nugbits_TEMPLATE.get_endchain`` takes the last 2,000 iterations of each
  walker (for snapshots, estimating the populated length from nonzero chain
  entries). This is not a convergence test: check burn-in and convergence
  first, especially for short or unusually populated chains.
* All selected rows are processed, or only the final ``testlen`` rows when
  ``testrun = 1``.

.. important::

   The driver loads emcee chains only and raises ``ValueError`` for any other
   ``samplemode``. ``teffRM`` has a MultiNest branch (using the retrieved
   ``M`` and ``R``, with no extra distance or calibration uncertainty), but
   no MultiNest or nautilus loader exists yet. Adapting it means reading their
   weighted samples and checking the radius convention below.

Run on the cluster
------------------

Test first with a small run in the retrieval's environment and data, e.g.
inside an allocated MPI job:

.. code-block:: bash

   cd /path/to/brewster_v2
   mpiexec -n 4 python mcnuggets_my_run.py

An illustrative Slurm script:

.. code-block:: bash

   #!/bin/bash
   #SBATCH --job-name=brewster-post
   #SBATCH --nodes=1
   #SBATCH --ntasks=4
   #SBATCH --cpus-per-task=1
   #SBATCH --time=00:30:00
   #SBATCH --output=brewster-post-%j.log

   set -euo pipefail
   cd /path/to/brewster_v2
   # Activate your Brewster environment and load the matching MPI modules here.
   export OMP_NUM_THREADS=1
   srun python mcnuggets_my_run.py

Add your site's account, partition, and memory settings, size the time and
resources for your opacity grid and sample count, save as
``postprocess.slurm``, and submit with ``sbatch postprocess.slurm``.

What is calculated?
-------------------

For each sample, ``teffRM(theta, re_params, sigDist, sigPhot)`` calls
``test_module.modelspec`` and integrates the native model spectrum, with no
instrumental convolution, wavelength shift, rotational broadening, or segment
scaling. Flux density in W m\ :sup:`−2` µm\ :sup:`−1`, integrated over µm,
gives observed flux in W m\ :sup:`−2`.

With :math:`q = (R/d)^2` the retrieved ``r2d2``, and :math:`d'` and :math:`c`
one random draw of distance and flux-calibration factor:

.. math::

   \begin{aligned}
   F_{\rm bol} &= \int_{w_1}^{w_2} F_\lambda\,d\lambda, \\
   T_{\rm eff} &= \left(\frac{F_{\rm bol}}{q\,\sigma_{\rm SB}}\right)^{1/4}, \\
   R &= d'\sqrt{c\,q}, \\
   L_{\rm bol} &= 4\pi R^2\,\sigma_{\rm SB}T_{\rm eff}^4, \\
   M &= \frac{gR^2}{G},
   \end{aligned}

with :math:`d'\sim\mathcal{N}(d,\,\texttt{sigDist})` in pc and
:math:`c=10^{-0.4\,\delta m}`, :math:`\delta m\sim\mathcal{N}(0,\,\texttt{sigPhot})`.

* The integral is a trapezoidal sum over the sorted model wavelengths,
  including endpoints. The default 0.7–20 µm band approximates bolometric
  flux: check that the omitted flux is negligible, and extend the band only
  if the opacity data support it.
* For MCMC, :math:`T_{\rm eff}` depends only on ``r2d2`` and so ignores the
  distance and calibration uncertainties. Luminosity, radius, and mass share
  one draw of :math:`d'` and :math:`c`, so these propagate consistently.
* Mass uses the retrieved ``logg`` converted from cgs to SI. Output radius
  uses 71,492 km per Jupiter radius; mass uses :math:`1.898\times10^{27}` kg
  per Jupiter mass. (The MultiNest branch reads ``R`` in units of 69,911 km,
  as the forward model does, then converts to the 71,492 km convention.)
* ``teffRM`` raises ``ValueError`` if the spectrum, integrated flux, perturbed
  distance, or any output is not finite and positive where required. The
  driver then aborts all MPI ranks rather than writing zero or NaN. Diagnose
  the failing sample; do not drop it silently.

Load the output locally
-----------------------

Copy the result and its matching configuration file from the cluster:

.. code-block:: python

   from pathlib import Path
   import pickle
   import numpy as np
   import utils

   path = Path("/path/to/local/retrieval/results")
   runname = "my_retrieval"

   with (path / f"{runname}_postprod.pic").open("rb") as handle:
       postproddata = np.asarray(pickle.load(handle))

   with (path / f"{runname}_configs.pic").open("rb") as handle:
       configs = pickle.load(handle)
   re_params = configs["re_params"]
   retrieval_names, _ = utils.get_all_parametres(re_params.dictionary)
   all_params = list(retrieval_names) + ["l_bol", "t_ff", "R", "M"]

Each row contains the original retrieval parameters followed by:

.. list-table:: Appended columns in the v2 output
   :header-rows: 1

   * - Column
     - Name
     - Quantity
   * - ``-4``
     - ``l_bol``
     - :math:`\log_{10}(L_{\rm bol}/L_\odot)`
   * - ``-3``
     - ``t_ff``
     - Effective temperature in K
   * - ``-2``
     - ``R``
     - Radius in Jupiter radii (71,492 km convention)
   * - ``-1``
     - ``M``
     - Mass in Jupiter masses

Validate before plotting
------------------------

Take parameter names from the matching configuration, not hard-coded indices,
and check the whole array, not only for ``-inf`` luminosity:

.. code-block:: python

   if postproddata.ndim != 2 or postproddata.shape[1] != len(all_params):
       raise ValueError("Output columns do not match the v2 retrieval configuration.")
   if postproddata.shape[0] == 0:
       raise ValueError("The post-processing array is empty.")

   finite = np.isfinite(postproddata).all(axis=1)
   positive = (postproddata[:, -3:] > 0).all(axis=1)
   valid = finite & positive
   print(f"Valid rows: {valid.sum()} / {len(valid)}")
   if not valid.all():
       bad_rows = np.flatnonzero(~valid)
       raise ValueError(f"Investigate invalid post-processing rows: {bad_rows[:10]}")

A negative ``l_bol`` is just a sub-solar luminosity (it is a logarithm).
Diagnose invalid rows (spectrum, integration, parameter mapping, or
uncertainty perturbations) before plotting; silently dropping them can bias
the posterior.

Plot and summarise the posterior
--------------------------------

Corner plot of the derived quantities only:

.. code-block:: python

   import corner
   import matplotlib.pyplot as plt

   derived = postproddata[:, -4:]
   derived_labels = [
       r"$\log_{10}(L_{\rm bol}/L_\odot)$",
       r"$T_{\rm eff}$ [K]",
       r"$R/R_{\rm Jup}$",
       r"$M/M_{\rm Jup}$",
   ]
   fig = corner.corner(
       derived,
       labels=derived_labels,
       quantiles=[0.16, 0.5, 0.84],
       show_titles=True,
       plot_datapoints=False,
       scale_hist=False,
       smooth=0.2,
       smooth1d=0.1,
   )
   fig.savefig(path / f"{runname}_derived_corner.png", dpi=200, bbox_inches="tight")
   plt.show()

For all parameters, pass ``postproddata`` and ``labels=all_params`` instead.
Median and 16th/84th percentiles:

.. code-block:: python

   q16, q50, q84 = np.percentile(derived, [16, 50, 84], axis=0)
   for name, median, lower, upper in zip(
       ["l_bol", "t_ff", "R", "M"], q50, q50 - q16, q84 - q50
   ):
       print(f"{name}: {median:.4g} (-{lower:.4g}, +{upper:.4g})")

These marginal intervals are conditional on the retrieval model, wavelength
coverage, and uncertainty treatment above; a successful job or corner plot
does not by itself validate them.

Related analysis
----------------

* Cloud and contribution-function plots:
  :doc:`tutorials/Brewster_v2_Tutorial_6_Cloud_Postprocessing`
* C/O and metallicity from abundances:
  :doc:`tutorials/Brewster_v2_Tutorial_7_Gas_Abundances_vs_Chemical_Equilibrium`
* Other retrieval-analysis notebooks: :doc:`tutorials`
