Pressure–temperature parameterizations
======================================

Set ``ptype`` in :class:`utils.Retrieval_params`. :func:`TPmod.set_prof`
evaluates the profile on ``ArgsGen.press``. Most analytic profiles are smoothed
with a five-layer Gaussian kernel, and temperatures are limited to the
opacity-table range.

Available profiles
------------------

.. list-table::
   :header-rows: 1
   :widths: 8 24 30 38

   * - ``ptype``
     - Model
     - Retrieved parameters
     - When to use it
   * - ``1``
     - Free spline (Line-style)
     - ``gamma``, ``T_1`` … ``T_13``
     - Flexible profile on 13 coarse pressure knots; ``gamma`` sets the
       smoothing prior.
   * - ``2``
     - Madhusudhan & Seager, no inversion
     - ``alpha1``, ``alpha2``, ``logP1``, ``logP3``, ``T3``
     - Three-zone monotonic profile, isothermal at depth.
   * - ``3``
     - Madhusudhan & Seager, inversion
     - type 2 plus ``logP2``
     - Allows a thermal inversion in the middle zone.
   * - ``4``
     - Zhang-style gradient profile
     - ``Tbottom``, ``dTdP1`` … ``dTdP6``
     - Log temperature gradients at six knots, evenly spaced in log pressure
       from model bottom to top, integrated upward.
   * - ``7``
     - Mollière hybrid radiative–convective
     - ``Tint``, ``alpha``, ``lndelta``, ``T1``, ``T2``, ``T3``
     - Upper spline temperatures joined to an Eddington radiative profile and
       a deep dry adiabat.
   * - ``9``
     - Fixed input profile
     - none
     - Interpolates ``ModelConfig.prof``; nothing retrieved.

Type 4 conventions and priors
-----------------------------

``dTdP1`` (deepest) to the last ``dTdP`` (highest) are dimensionless
:math:`d\ln T/d\ln P` values at knots log-spaced from ``press[-1]`` to
``press[0]``, the bounds of ``ArgsGen``'s ``10**logfinePress``; both
endpoints lie in the model grid. Quadratic interpolation gives gradients on
the fine grid. Only the length of ``coarsePress`` matters. Default: six knots,
100 fine layers (also when only ``num_finePress`` is given). Custom knot
counts need at least three knots and user-defined gradient priors.

``Tbottom`` anchors the unsmoothed profile at ``press[-1]``: about 251 bar on
the default :math:`10^{-4}`–:math:`10^{2.4}` bar grid, the deepest knot.
Default knots, bottom to top, are at log10 P/bar = 2.4, 1.12, -0.16, -1.44,
-2.72, -4. Integration uses the gradient at the deeper end of each interval
over the full grid (no 0.001-bar isothermal cutoff). The five-layer Gaussian
smoothing includes the endpoints, so the returned bottom temperature can
differ from ``Tbottom`` and results depend on fine-grid resolution.

Priors (both samplers unless stated):

* Default MCMC gradient priors are Gaussians truncated at ±3 sigma. In
  ``MC_init_dis=['truncated_gaussian', mu, sigma]``, ``MC_prior_range=[3, 3]``
  counts sigmas, not physical bounds. ``MC_P0_gen`` draws normal proposals and
  keeps walkers inside these bounds and the joint prior.
* MultiNest equivalent: ``['truncated_gaussian', mu, sigma, 3, 3]``.
* ``Tbottom``: uniform, 2000–10000 K.
* Custom knot counts: no defaults; set the MCMC specifications and
  ``Multinest_prior``.
* Smoothed profile must stay below 6000 K. Type 4 has no 4000 K cap, so this
  can reject profiles (MultiNest checks it in the likelihood, before the
  spectrum). The 1 K lower check is redundant given the 100 K floor.
  Inversions are allowed; no monotonicity is imposed.

.. note::

   Earlier versions used knots from 1000 to 0.001 bar, isothermal above
   0.001 bar. Old parameter vectors and pressure-dependent priors do not
   carry over, even with the gradient order reversed: reproduce old
   retrievals with the old code, and refit reference-gradient priors on the
   new knots. Tutorial 8 derives knots from the model grid; check
   reference-profile coverage separately.

Type 7 inversion option
-----------------------

Type 7 has an ``inversion`` entry in ``re_params.dictionary['pt']``
(default ``False``). Set it after constructing ``Retrieval_params``:

.. code-block:: python

   re_params.dictionary["pt"]["inversion"] = True  # allow thermal inversions

With ``inversion=False``, both samplers require ``T1 < T2 < T3 < Tconnect``,
where
:math:`T_\mathrm{connect} = [\tfrac{3}{4}T_\mathrm{int}^4(\tfrac{2}{3}+0.1)]^{1/4}`,
and temperature must not decrease with pressure (MCMC: joint prior;
MultiNest/nautilus: ordered unit-cube transform plus a likelihood check).
With ``inversion=True`` node priors are independent; MCMC still applies its
other type-7 checks and the 1–6000 K range.

For MultiNest and nautilus, ``Tint``, ``T1``, ``T2``, and ``T3`` have no default
``Multinest_prior``; set them (see :doc:`../priors_likelihood` for the
ordered construction). Before November 2026 MultiNest did not enforce the
ordering; drivers relying on independent priors should set
``inversion=True``.

Example comparison
------------------

.. code-block:: python

   import numpy as np
   import matplotlib.pyplot as plt
   import TPmod

   press = np.logspace(-4, 2.4, 64)

   # Type 2: alpha1, alpha2, logP1, logP3, T3
   pars = np.array([0.5, 0.2, -1.0, 1.5, 1800.0])
   temperature = TPmod.set_prof(2, None, press, pars)

   plt.plot(temperature, press)
   plt.yscale("log")
   plt.gca().invert_yaxis()
   plt.xlabel("Temperature / K")
   plt.ylabel("Pressure / bar")

.. figure:: /_static/pt_type2_example.png
   :alt: Type 2 temperature profile rising from about 780 K at 1e-4 bar to an isothermal 1800 K below logP3.
   :width: 55%

   Output of :func:`TPmod.set_prof`; dotted lines mark ``logP1`` and
   ``logP3``. Below ``logP3`` it is isothermal at ``T3``; smoothing rounds
   the transitions.

Small ``alpha1`` or ``alpha2`` give a very steep upper atmosphere: with the
same pressures, ``alpha1=0.35, alpha2=0.15`` implies a negative temperature
at the top of the grid, and ``TPmod`` floors 19 of the 64 layers at 100 K.
Check that a profile does not rely on this floor before interpreting it.

Figure script: :download:`plot_pt_example.py </_scripts/plot_pt_example.py>`
(run from the repository root with ``PYTHONPATH=.``).

Important constraints
---------------------

Defaults are defined in ``utils.Retrieval_params.pt_dic_gen``; :mod:`Priors`
adds coupled constraints: ordered transition pressures, type-7 upper
temperatures that connect to the radiative profile, and temperatures within
the opacity-table range.
