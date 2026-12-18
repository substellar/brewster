Cloud parameterizations
=======================

Each cloud has three independent choices:

* vertical geometry: ``deck`` or ``slab``;
* wavelength behaviour: ``grey``, ``powerlaw``, or a named Mie opacity;
* for Mie clouds, particle distribution: ``hansen`` or ``log_normal``.

Set them with ``cloud_name``, ``cloud_type``, ``particle_dis``, and
``cloudpatch_index`` in :class:`utils.Retrieval_params`.

Vertical geometry
-----------------

Slab
   Finite cloud with :math:`d\tau/dP \propto P`. Parameters include total
   optical depth at 1 µm, log base pressure, and thickness ``dp`` (pressure
   decades).

Deck
   Optically thick cloud with a retrieved top, where cumulative optical
   depth is one by definition; it grows exponentially below. ``dp`` sets the
   log-space decay scale. Optical depth should not fall off more slowly than
   the scale height, so a prior with ``dp < 0.4`` dex is recommended.

Visual comparison
~~~~~~~~~~~~~~~~~

.. figure:: /_static/cloud_vertical_profiles.png
   :alt: Slab and deck layer optical depths versus pressure for dp of 0.3 and 1. Slabs have finite boundaries, while decks extend into the deep atmosphere.
   :width: 100%

   Illustrative grey cloud profiles from :func:`cloud_dic_new.atlas` on 64
   layers; pressure increases downward. The horizontal axis is logarithmic
   above 0.001 and linear near zero so cloud-free slab layers stay visible.

**Slab:** base at 1 bar (dashed), total optical depth 3, tops dotted. The top
pressure is

.. math::

   P_\mathrm{top} = P_\mathrm{base}\,10^{-dp}.

Larger ``dp`` extends the slab upward from a fixed base, spreading the same
total optical depth. :math:`d\tau/dP\propto P` is integrated over layer
boundaries, including partial top and base layers. The plot shows optical
depth **per layer**, which sums to the total.

**Deck:** :math:`P_0=1` bar (dashed) for both examples, with

.. math::

   S = P_0(1-10^{-dp}), \qquad
   \frac{d\tau}{dP} =
   \frac{\exp[(P-P_0)/S]}{S[1-\exp(-P_0/S)]}.

``dp`` sets the scale :math:`S`, not a thickness: smaller ``dp`` sharpens the
rise at :math:`P_0`. The deck has no retrieved total optical depth.

The deep plateau is numerical: when either layer-boundary exponent exceeds 10,
``atlas`` sets :math:`\Delta\tau=100`. On a finite grid the cumulative sum
also omits material above the grid, so it need not be exactly one at a
sampled layer centre.


Opacity models
--------------

.. list-table::
   :header-rows: 1
   :widths: 20 35 45

   * - Model
     - Optical parameters
     - Description
   * - Grey
     - optical depth, single-scattering albedo
     - Wavelength-independent extinction.
   * - Power law
     - optical depth, albedo, ``alpha``
     - Reference optical depth scaled with a wavelength power law.
   * - Mie
     - condensate opacity plus particle-distribution parameters
     - Uses the saved efficiency grid ``<cloud_name>.pic`` in
       ``ModelConfig.cloudpath``, for example ``Fe.mieff.pic`` for
       ``cloud_name="Fe.mieff"``.

Wavelength comparison
~~~~~~~~~~~~~~~~~~~~~

.. figure:: /_static/cloud_wavelength_scaling.png
   :alt: Grey extinction is constant with wavelength. Power-law extinction decreases for alpha minus two and increases for alpha plus two; all curves equal one at one micron.
   :width: 85%

   Extinction relative to 1 micron, for either slab or deck geometry.

For generic opacity models, ``forward_model/clouds_mod.f90`` applies

.. math::

   \Delta\tau_\lambda = \Delta\tau_{1\,\mu\mathrm{m}}
   \left(\frac{\lambda}{1\,\mu\mathrm{m}}\right)^\alpha.

Grey is ``alpha=0``; negative ``alpha`` favours short wavelengths (unrelated
to the gas-profile ``alpha``). Albedo ``omega`` sets the scattering fraction,
not these curves. Mie extinction depends on the efficiency grid and size
distribution, so is not shown.

Reproduce the figures
~~~~~~~~~~~~~~~~~~~~~

From the repository root, run
``PYTHONPATH=. python docs/source/_scripts/plot_cloud_profiles.py`` (needs
NumPy, SciPy, Astropy, Matplotlib). It uses the real ``atlas`` profiles and
the Fortran wavelength scaling; no radiative transfer or Mie tables.
:download:`Download the script </_scripts/plot_cloud_profiles.py>`.

Particle distributions
----------------------

``hansen``
   Hansen effective radius ``a`` (stored in log space) and width ``b``.

``log_normal``
   Geometric mean radius ``mu`` (stored in log space) and normalized width
   ``sigma``, which the Fortran cloud model maps onto its internal range.

Configuration examples
----------------------

Mie clouds are named by their optical-data file minus ``.pic`` (so include
``.mieff``). One silicate slab in patch 1:

.. code-block:: python

   do_clouds = 1
   npatches = 1
   cloud_name = ["Mg2SiO4.mieff"]
   cloud_type = ["slab"]
   cloudpatch_index = [[1]]
   particle_dis = ["log_normal"]

Iron deck in both patches, silicate slab only in the cloudy patch:

.. code-block:: python

   npatches = 2
   cloud_name = ["Fe.mieff", "Mg2SiO4.mieff"]
   cloud_type = ["deck", "slab"]
   cloudpatch_index = [[1, 2], [1]]
   particle_dis = ["hansen", "log_normal"]

Generic models: ``cloud_name`` ``"grey"`` or ``"powerlaw"``. Clear
atmosphere: ``do_clouds=0``, ``cloud_name=["clear"]``.

* ``cloud_type`` must be ``"deck"`` or ``"slab"`` for every non-``"clear"``
  cloud; otherwise ``Retrieval_params`` raises ``ValueError``.
* All Mie files in a run must share the wavelength and radius grid of the
  first Mie cloud; otherwise ``ArgsGen`` raises ``ValueError``.
* Only the configured clouds' Mie files are read; ``H2O.mieff.pic`` is needed
  only when a cloudy run has no Mie cloud.

Repeated clouds
~~~~~~~~~~~~~~~

A cloud can appear more than once (e.g. two grey slabs). Each repeat gets
suffixed parameters; the first keeps the plain names:

.. code-block:: python

   cloud_name = ["grey", "grey"]
   cloud_type = ["slab", "slab"]
   # parameters: tau_gcs, logp_gcs, dp_gcs, omega_gcs,
   #             tau_gcs_2, logp_gcs_2, dp_gcs_2, omega_gcs_2

Repeated Mie clouds put the suffix on the species part (``logp_mcd_Fe``,
``logp_mcd_Fe_1``) and still read ``Fe.mieff.pic``. Numbering differs between
generic and Mie clouds, so read names from ``re_params.dictionary`` instead
of constructing them.

Repeats with identical priors are exchangeable, so the posterior can be
multimodal under relabelling. If the clouds are meant to be physically
distinct, order them through their priors (e.g. disjoint pressure ranges).
Before November 2026, repeated grey and power-law clouds shared parameter
names and collided in the parameter vector.

Patch coverage
--------------

With two patches, v2 adds ``fcld`` with coverage ``[fcld, 1-fcld]``.
``cloudpatch_index`` uses one-based patch numbers; ``ModelConfig.cloudmap``
is a zero/one array of shape ``(npatch, ncloud)``.

Diagnostics
-----------

Cloud :math:`\tau=1` pressures (total and per species) and layer
:math:`\Delta\tau_{1\,\mu m}`: see :doc:`../postprocessing`.
