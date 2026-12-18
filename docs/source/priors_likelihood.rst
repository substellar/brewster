Priors and likelihood
=====================

Posterior evaluation
--------------------

For ensemble MCMC, ``test_module.lnprob(theta, re_params)`` evaluates

.. math::

   \log p(\theta\mid D) = \log p(\theta) + \log\mathcal{L}(D\mid\theta)
                          + \mathrm{constant}.

It builds ``Priors.Priors`` from ``settings.runargs``; a non-finite prior
returns ``-inf`` before any spectrum is computed. Otherwise ``lnlike`` computes
the processed spectrum and data likelihood. NaN results become ``-inf``, which
hides numerical problems: investigate unexpected invalid spectra.

MultiNest uses two callbacks, a unit-cube transform (``Priors.Priors``) and
``test_module.lnlike``, so not all MCMC joint checks apply. Nautilus uses the
same callbacks; everything below about MultiNest also applies to it.

Parameter order and configuration
---------------------------------

The ordered retrieval dictionary defines the parameter vector; take names
from it rather than hard-coding indices:

.. code-block:: python

   import utils

   names, _ = utils.get_all_parametres(re_params.dictionary)
   initialization, bounds, transforms = utils.get_dis_range_priors(
       re_params.dictionary
   )
   for name in names:
       print(name, initialization[name], bounds[name], transforms[name])

.. list-table:: Prior configuration fields
   :header-rows: 1
   :widths: 25 75

   * - Field
     - Role
   * - ``MC_init_dis``
     - Starting proposal distribution; its type also selects how the MCMC
       independent prior is evaluated.
   * - ``MC_prior_range``
     - Bounds for ordinary proposals, or left/right sigma counts for a
       truncated Gaussian. ``None`` skips this independent range check.
   * - ``Multinest_prior``
     - Named unit-cube transform and arguments, or a parameter-specific
       default when ``None``.

Editing one field does not update the others: set and inspect them for
each sampler you use. A missing bound or transform does not imply an uninformative prior.

MCMC initialization and independent priors
------------------------------------------

For ``MC_init_dis=['normal', mu, sigma]`` or ``['uniform', low, high]``,
``MC_prior_range=[a, b]`` gives a constant log-prior on the strict interval
:math:`a<x<b`. A normal starting distribution only shapes the initial ensemble;
it is not a Gaussian prior.

For ``['truncated_gaussian', mu, sigma]`` with ``MC_prior_range=[nleft, nright]``,
the prior is a normalized Gaussian on

.. math::

   \mu-n_{\rm left}\sigma \le x \le \mu+n_{\rm right}\sigma.

Range entries are sigma counts, not physical endpoints.

* ``MC_P0_gen`` keeps draws with a finite prior; it ignores the likelihood and
  does not weight by prior density. It is not posterior sampling.
* ``_check_param_ranges`` handles only normal, uniform, and truncated-Gaussian
  specifications. A custom starting callable does **not** define a custom
  prior; its support must come from the joint checks or reviewed code.
* Priors are coordinate-dependent: flat in ``log_abund`` is flat in log VMR,
  not VMR; flat in ``r2d2`` is not flat in radius. Quote prior limits with
  their units and coordinates.

Joint MCMC constraints
----------------------

``Priors.post_processing_prior`` runs during sampling, despite its name:

* **Temperature profile** (depends on ``ptype``): type 2 checks transition
  ordering; type 4 checks its bottom temperature and smoothed profile; other
  types have their own (see :doc:`model_components/temperature_pressure`).
  Profile floors, caps, and smoothing do not guarantee the atmosphere lies
  inside the opacity grid.
* **Free chemistry**: linear abundances must sum to below unity; non-uniform
  profiles get extra pressure and abundance checks (see
  :doc:`model_components/gases`).
* **Mass and radius**: ``logg`` and ``r2d2`` imply
  :math:`R=d\sqrt{\mathrm{r2d2}}` and :math:`M=gR^2/G` at the adopted distance.
  Default ``ArgsGen`` limits are strict intervals of (1, 80) Jupiter masses and
  (0.5, 2) Jupiter radii (69,911 km each). Changing the distance or these limits
  changes the joint prior.
* **Other**: data-dependent tolerance limits (below); cloud optical depth,
  placement, extent, and particle/analytic-opacity checks; H-minus
  perturbation profile and metallicity checks.

Type-1 spline profiles also add a smoothing density. With :math:`\Delta^2T`
the interior second differences and :math:`N_T` the number of temperature
parameters, it includes

.. math::

   -\frac{1}{2\gamma}\sum(\Delta^2T)^2
   -\frac{N_T}{2}\log\gamma + \log p_{\rm IG}(\gamma),

with inverse-Gamma :math:`\alpha=1`, :math:`\beta=10^{-5}`, plus the
configured ``gamma`` bounds; the knots do not have independent uniform priors.

Joint rejections reshape marginals even when all independent factors are flat.
Check prior draws before reading posterior bounds as data constraints.

Gaussian data likelihood
-------------------------

For observations :math:`y_i`, instrument-processed model fluxes
:math:`m_i(\theta)`, and variances :math:`s_i`:

.. math::

   \log\mathcal{L} = -\frac{1}{2}\sum_{i\in I}
   \left[\frac{(y_i-m_i)^2}{s_i} + \log(2\pi s_i)\right].

With ``do_fudge=0``, :math:`s_i=\sigma_i^2`. With ``do_fudge=1``, a positive
R-file tolerance flag :math:`j` selects

.. math::

   s_i=\sigma_i^2+10^{t_j}.

``tolerance_parameter_j`` is log10 of an additive variance in squared data
flux units, not a fractional or multiplicative error. Flag 0 keeps the quoted
variance. The sum :math:`I` covers:

* R-file path: the rows grouped by their tolerance and scale flags.
* Legacy non-``None`` ``fwhm`` path: every observed row, with one tolerance
  parameter when enabled. (Before December 2026 it used every third row,
  ``[::3]``.)

No covariance matrix or censored (upper-limit) likelihood is supported. See
:doc:`observations_instruments` for instrumental processing.

MultiNest and nautilus transforms and differences
-------------------------------------------------

``Priors.query_priors()`` lists the registered transforms:

.. list-table:: Unit-cube transforms
   :header-rows: 1

   * - Specification
     - Meaning
   * - ``['uniform', a, b]``
     - Returns a parameter uniform in the specified coordinate.
   * - ``['gaussian', mu, sigma]``
     - Gaussian inverse CDF; this transform has no finite truncation.
   * - ``['truncated_gaussian', mu, sigma, nleft, nright]``
     - Truncated Gaussian inverse CDF with sigma-count limits.
   * - ``['log_uniform', a, b]``
     - Returns a positive linear parameter uniform in its logarithm.
   * - ``['centered_log_abund', factor]``
     - Returns log abundance relative to remaining composition budget.

``log_uniform`` endpoints are positive linear values: do not use it for a
parameter that is already a logarithm (e.g. names starting ``log``). It has a
sentinel at cube values :math:`\le 0`; check boundaries when testing.

The default free-gas transform is sequential:
:math:`\log_{10}X_k=\log_{10}r_k+u_k f`, then
:math:`r_{k+1}=r_k-X_k`, from :math:`r_1=1` (default :math:`f=-12`). It depends on gas order and differs from MCMC's
independent log-abundance bounds plus sum-to-unity rejection.

Differences from MCMC that matter for sampler or evidence comparisons:

* ``None`` gives pressure, cloud-extent, or tolerance defaults for some
  parameters and the raw unit-cube value for others. Inspect the resolved
  transform.
* The type-2 ``logP3`` default is resolved before ``logP1`` is transformed,
  so it can read ``logP1=0``; it does not enforce pressure ordering, and
  explicit independent bounds cannot either.
* Type 7 requires explicit ``Multinest_prior`` entries for ``Tint``, ``T1``,
  ``T2``, and ``T3``; a missing one raises ``ValueError``. With the default
  ``inversion=False``, ``T1`` uses its own prior, and ``T2``, ``T3``, and
  ``Tint`` are drawn uniformly from the previous node (for ``Tint``, the
  value putting the connection temperature above ``T3``) to their own upper
  bound. All four must be ``uniform`` with
  upper(``T1``) ≤ upper(``T2``) ≤ upper(``T3``) ≤ 0.8708 × upper(``Tint``),
  else ``ValueError``. This is not uniform over the ordered region. With
  ``inversion=True`` the four are independent. Before November 2026 the
  ordering was not enforced.
* The MCMC joint mass/radius, cloud, and chemistry checks are not run, and
  mass and radius are parameterized differently. Shared names do not mean
  shared priors.
* The nested-sampling likelihood explicitly checks type-4 P–T validity and,
  for type 7 without inversion, monotonic :math:`T(P)`. For type 1 it adds
  the spline smoothing density, so it is not a pure observational likelihood
  and type-1 ``log_z`` is not comparable with other P–T types. Evidence
  calculations need a review of the intended normalized prior measure.

Match coordinate measures and joint constraints before comparing samplers.

Tolerance bounds need particular care
-------------------------------------

Allowed additive variance:

* MCMC joint check: :math:`0.01\min(\sigma_i^2)` to :math:`100\max(\sigma_i^2)`.
* MultiNest default transform: :math:`[0.01\min(\sigma_i)]^2` to
  :math:`[100\max(\sigma_i)]^2`.

These differ for identical errors. Also, MultiNest selects R-file errors by
flag equality, while the MCMC check maps the parameter index to a contiguous
wavelength block; flag-zero blocks, repeated flags, or gaps break the
correspondence. Check it for multi-instrument runs.

Inspect before sampling
-----------------------

Evaluate one MCMC prior:

.. code-block:: python

   import numpy as np
   import Priors

   prior = Priors.Priors(theta, re_params, args_instance)
   print("Log prior:", prior.priors)
   print("Joint checks:", prior.post_check_info)
   if not np.isfinite(prior.priors):
       raise ValueError("Diagnose the rejected state before evaluating a spectrum")

Example with the clear G570D driver of :doc:`first_retrieval`: its starting
centres, then the same state with ``logP3`` above ``logP1``:

.. code-block:: python

   names, _ = utils.get_all_parametres(re_params.dictionary)
   q = (71492e3 / (5.84 * 3.086e16)) ** 2
   values = dict(h2o=-3.5, co=-5.0, co2=-7.0, ch4=-3.5, nh3=-5.5, h2s=-6.0,
                 K_Na=-6.5, logg=4.9, r2d2=q, dlambda=0.0, alpha1=0.35,
                 alpha2=0.15, logP1=-1.0, logP3=1.5, T3=1800.0)
   theta = np.array([values[name] for name in names])

   for state in (theta, np.where(np.array(names) == "logP3", -2.0, theta)):
       prior = Priors.Priors(state, re_params, args_instance)
       print("Log prior:", prior.priors)
       print("Joint checks:", prior.post_check_info)

Output:

.. code-block:: text

   Log prior: 0.0
   Joint checks: prior_T: True, prior_gas: True, prior_MR: (True, mass=32.1, Radius=1.0), prior_tolerance_params: True, prior_cloud: None
   Log prior: -inf
   Joint checks: prior_T: False, prior_gas: True, prior_MR: (True, mass=32.1, Radius=1.0), prior_tolerance_params: True, prior_cloud: None

The first state passes (log prior 0: all independent factors are flat). The
second fails ``prior_T`` (unordered type-2 pressures) and is rejected before
any spectrum is computed. ``Radius`` is in units of 69,911 km;
``prior_cloud: None`` means not applicable (clear atmosphere).

Passing ``prior_T`` does not mean a physical profile: here the profile is
negative at the top and ``TPmod`` floors it at 100 K
(:doc:`model_components/temperature_pressure`). Plot it.

For MultiNest, ``Priors.Priors`` takes cube coordinates and returns
transformed parameters in ``priors``; ``resolved_prior_dict`` records the
specifications. Inspect transformed draws before a production run.

Save the configuration, parameter order, distance, instrument flags, units,
and code/opacity versions with each retrieval, and check prior sensitivity and
posterior pile-up at boundaries.
The runner's ``Reduced Chi2`` field includes normalization and prior terms;
do not report it as a reduced chi-squared.
