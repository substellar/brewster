Gas abundance profiles and chemistry
====================================

``chemeq`` selects free abundances or the chemical-equilibrium table. For free
chemistry, each ``gastype_list`` entry sets the vertical profile of the gas at
the same position in ``gaslist``.

Chemistry modes
---------------

.. list-table::
   :header-rows: 1
   :widths: 15 30 55

   * - Setting
     - Parameters
     - Behaviour
   * - ``chemeq=0``
     - One or three parameters per gas
     - Free chemistry; abundances are :math:`\log_{10}` volume mixing ratios.
   * - ``chemeq=1``
     - ``mh``, ``co``
     - Interpolates the equilibrium grid in metallicity, C/O, pressure, and
       temperature; individual abundances are not free.

Free-chemistry profiles
-----------------------

``U`` — uniform
   Retrieves ``log_abund``, applied at every pressure. Use when vertical
   structure is unconstrained.

``N`` — non-uniform
   Retrieves ``log_abund``, ``p_ref``, and ``alpha``
   (:func:`gas_nonuniform.non_uniform_gas`). Abundance follows a log-pressure
   gradient above the reference pressure and is constant below it.

.. math::

   \log_{10} f(P) =
   \begin{cases}
   \log_{10} f_\mathrm{ref} +
   \dfrac{\log_{10}(P/P_\mathrm{ref})}{\alpha},
   & P < P_\mathrm{ref} \\
   \log_{10} f_\mathrm{ref}, & P \ge P_\mathrm{ref}.
   \end{cases}

``I`` — inverted non-uniform
   Same three parameters (:func:`gas_nonuniform.non_uniform_gas_inverted`).
   Abundance is constant above the reference pressure and follows the
   gradient below it.

.. math::

   \log_{10} f(P) =
   \begin{cases}
   \log_{10} f_\mathrm{ref}, & P < P_\mathrm{ref} \\
   \log_{10} f_\mathrm{ref} +
   \dfrac{\log_{10}(P/P_\mathrm{ref})}{\alpha},
   & P \ge P_\mathrm{ref}.
   \end{cases}

``log_abund`` is :math:`\log_{10} f_\mathrm{ref}`; ``p_ref`` is
:math:`\log_{10}(P_\mathrm{ref}/\mathrm{bar})`, despite its name. "Above"
means lower pressure. The slope is :math:`1/\alpha` (``alpha=0`` undefined),
so ``I`` selects which side varies, not the sign of the gradient.

Visual comparison
-----------------

Illustrative profiles with :math:`f_\mathrm{ref}=10^{-4}`; for ``N`` and
``I``, :math:`P_\mathrm{ref}=0.1` bar (``p_ref=-1``) and ``alpha=±2``.

.. figure:: /_static/gas_profiles.png
   :alt: Three gas profiles with pressure increasing downward. U is constant; N varies above 0.1 bar; I varies below 0.1 bar. Positive and negative alpha give opposite gradients.
   :width: 100%

   Uniform (``U``), non-uniform (``N``), and inverted non-uniform (``I``)
   profiles evaluated on an increasing pressure grid. Dotted lines mark the
   reference pressure for the two non-uniform profiles.

Positive ``alpha`` means abundance rises with pressure on the varying branch:
``N`` is depleted towards the top, ``I`` enriched towards the bottom; negative
``alpha`` reverses both. ``log_abund`` shifts a curve horizontally, ``p_ref``
vertically. Larger :math:`|\alpha|` is a weaker gradient, not a transition
width: with ``alpha=2``, one pressure decade changes :math:`\log_{10} f` by
0.5 dex.

Configuration example
---------------------

.. code-block:: python

   gaslist = ["h2o", "co", "ch4"]
   gastype_list = ["U", "N", "I"]

Water gets one parameter; CO and CH4 get three each, with gradients on
opposite sides of the reference pressure. The lists must have equal length.
To check the result (run from the repository root; uses the supplied G570D
files and a clear atmosphere):

.. code-block:: python

   from pprint import pprint
   import numpy as np
   import utils

   obspec = np.asfortranarray(
       np.loadtxt("examples/example_data/G570D_2MHcalib.dat", unpack=True))
   instrument = utils.Instrument(
       wavelength_range=[1.0, 2.5],
       R_file="examples/example_data/G570D_R_file.txt", obspec=obspec)
   re_params = utils.Retrieval_params(
       samplemode="mcmc", chemeq=0,
       gaslist=["h2o", "co", "ch4"], gastype_list=["U", "N", "I"],
       do_fudge=0, ptype=2, do_clouds=0, npatches=1,
       cloud_name=["clear"], cloud_type=["None"],
       cloudpatch_index=[[1]], particle_dis=["None"],
       instrument=instrument)

   pprint(re_params.dictionary["gas"], sort_dicts=False, width=88)

Output:

.. code-block:: text

   {'h2o': {'gastype': 'U',
            'params': {'log_abund': {'initialization': None,
                                     'MC_init_dis': ['normal', -4.0, 0.5],
                                     'MC_prior_range': [-12, 0],
                                     'Multinest_prior': ['centered_log_abund', -12]}}},
    'co': {'gastype': 'N',
           'params': {'log_abund': {'initialization': None,
                                    'MC_init_dis': ['normal', -4.0, 0.5],
                                    'MC_prior_range': [-12, 0],
                                    'Multinest_prior': ['centered_log_abund', -12]},
                      'p_ref': {'initialization': None,
                                'MC_init_dis': ['normal', -1, 0.2],
                                'MC_prior_range': [-4, 2.4],
                                'Multinest_prior': None},
                      'alpha': {'initialization': None,
                                'MC_init_dis': ['uniform', -5, 5],
                                'MC_prior_range': [-5, 5],
                                'Multinest_prior': ['uniform', -5, 5]}}},
    'ch4': {'gastype': 'I',
            'params': {'log_abund': {'initialization': None,
                                     'MC_init_dis': ['normal', -4.0, 0.5],
                                     'MC_prior_range': [-12, 0],
                                     'Multinest_prior': ['centered_log_abund', -12]},
                       'p_ref': {'initialization': None,
                                 'MC_init_dis': ['normal', -1, 0.2],
                                 'MC_prior_range': [-4, 2.4],
                                 'Multinest_prior': None},
                       'alpha': {'initialization': None,
                                 'MC_init_dis': ['uniform', -5, 5],
                                 'MC_prior_range': [-5, 5],
                                 'Multinest_prior': ['uniform', -5, 5]}}}}

Parameter-vector names: ``h2o``, ``co``, ``p_ref_co``, ``alpha_co``, ``ch4``,
``p_ref_ch4``, ``alpha_ch4``; check the order with
``utils.get_all_parametres(re_params.dictionary)``. The default ``alpha``
range (-5, 5) includes values near zero, where :math:`1/\alpha` is very
steep; narrow it if that is not intended.

Alkalis and H-minus
-------------------

If ``k`` and ``na`` are the last two entries, v2 retrieves one combined alkali
abundance and splits it by the built-in ratio; a ``k``, ``na``, ``cs`` ending
uses a combined three-alkali parameter. H-minus bound-free and free-free
opacity is controlled separately by ``do_bff`` and the chemical-equilibrium
support table loaded by :class:`utils.ModelConfig`.

With ``do_bff=1``, the electron, H, H-minus, H2, and He fractions are all read
from the chemical-equilibrium table: at its solar-metallicity grid point for
free chemistry (``chemeq=0``), or at the retrieved metallicity and C/O with
``chemeq=1``. In each layer the forward model scales these five together so
that they fill what the retrieved trace gases leave, ``1 - sum(trace VMRs)``.
The fractions therefore sum to one and the mean molecular weight stays
positive, also in very hot layers where H2 is largely dissociated, and the
H2/He ratio follows the table rather than a fixed split. If the trace gases
alone reach one in a layer, nothing is left: the forward model sets the five
fractions to zero and ``modelspec`` returns a NaN spectrum, so the likelihood
rejects the sample.

Runargs pickled before this change carry only the electron, H, and H-minus
fractions. They, and ``do_bff=0``, keep the older treatment: H2 and He split
the remainder 0.84:0.16, and if the fractions sum to more than one the forward
model prints the layer and fractions and stops with ``Brewster forward model:
gas fractions sum to more than 1``. Regenerate the runargs to use the
table-based fractions.

.. warning::

   The older ``H`` profile survives in comments and some prior logic but is
   not generated by ``gas_dic_gen``. Use ``U``, ``N``, or ``I``.
