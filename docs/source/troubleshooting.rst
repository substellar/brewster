Troubleshooting
===============

Common messages
---------------

These checks stop the run instead of producing silently wrong spectra. Fix
the cause; do not remove the check.

``Invalid cloud geometry ... Use 'deck' or 'slab'``
   A non-clear cloud has a ``cloud_type`` other than ``deck`` or ``slab``.
   See :doc:`model_components/clouds`.

``Invalid cloud label ...`` or ``Unrecognised cloud type name ...``
   Check that ``cloud_name``, ``cloud_type``, ``cloudpatch_index``, and
   ``particle_dis`` have one entry per cloud, and that Mie cloud names match
   their optical-data files (e.g. ``"Fe.mieff"`` for ``Fe.mieff.pic``).

``Mie file ... has a different wavelength/radius grid ...``
   All Mie clouds in one run must use optical-data files on the same
   wavelength and radius grid.

``... no log(sigma) unit information found`` / ``unrecognised log(sigma) units``
   An HDF5 opacity table does not declare its unit. Check the real unit, then
   add a ``log_sigma_units`` or ``Units`` attribute; see
   :doc:`model_components/opacities`.

``CH4 not identified in gas list ...`` (warning)
   No gas is recognised as main-isotopologue CH4, so CH4 Rayleigh scattering
   and H2–CH4 CIA are omitted. If it is methane, name it ``ch4``, ``12ch4``,
   or ``12C1H4``.

``R-file ...: logf_flag value(s) [...] cover no observed data points`` (warning)
   A tolerance or scale region in the R file contains no observed wavelength
   after nearest-row mapping. Check region boundaries and flag numbering; see
   :doc:`observations_instruments`.

``PT7 parameter ... requires an explicit Multinest_prior`` and related PT7 errors
   For MultiNest and nautilus, type-7 temperatures need explicit uniform
   priors with upper bounds that allow the ordered profile; see
   :doc:`priors_likelihood`.

``Brewster forward model: gas fractions sum to more than 1``
   Raised only by the older H2/He treatment: runargs pickled before H2 and He
   were read from the chemical-equilibrium table, or ``do_bff=0`` with trace
   gases summing past one. Regenerate the runargs; see
   :doc:`model_components/gases`.

A retrieval stops making progress without an error
   A likelihood exception on an MPI worker can leave the schwimmbad pool
   waiting instead of ending the job. Look for a Python traceback in the job
   log and check the progress output (:doc:`running_restarting_monitoring`).

Reporting a problem
-------------------

Open an issue on `GitHub <https://github.com/fwang23nh/brewster_v2/issues>`_
with the error message, relevant configuration, steps to reproduce, and, for
build problems, the diagnostics block printed by ``./build``.
