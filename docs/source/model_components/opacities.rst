Gas opacity tables
==================

Opacity tables give each gas's absorption cross section versus pressure,
temperature, and wavelength. Brewster multiplies them by abundance and layer
column density to get optical depth. A cross-section plot locates bands; it
is not a spectrum and does not show which gas dominates.

Selecting the gas tables
------------------------

``gaslist``
   Species in the model, e.g. ``["h2o", "co", "ch4"]``.

``ModelConfig.xlist``
   Text manifest mapping gas names to opacity filenames, e.g.
   ``data/gaslistR10K.dat`` or ``data/gaslistR30K.dat``.

``ModelConfig.xpath``
   Directory holding the opacity tables, which are downloaded separately
   from the manifest.

Manifest rows have four whitespace-separated fields (identifier, name, mass,
filename):

.. code-block:: text

   1   h2o   18.01528   h2o_ucl2017_xsecs_R10K.pic

* Do not renumber rows; keep identifiers and metadata as supplied.
* Gas names are case-insensitive; filenames must match the disk, including
  case on case-sensitive systems.
* ``nn`` is a placeholder, not a table: supply a real file before selecting
  that species.

Set the paths before constructing ``ArgsGen`` or starting the retrieval:

.. code-block:: python

   model_config_instance.xlist = "./data/gaslistR10K.dat"
   model_config_instance.xpath = "../Linelists/"
   model_config_instance.update_dictionary()

Paths are relative to the repository root. Keep the trailing slash on
``xpath``: the loader concatenates it with the filename. For R30K, set
``xlist`` to ``./data/gaslistR30K.dat`` and provide its tables.

R10K and R30K
-------------

The names give the nominal sampling of the tables,
:math:`R = \lambda/\Delta\lambda` (equivalently
:math:`\tilde\nu/\Delta\tilde\nu`), not the resolving power of the
observations.

.. list-table::
   :header-rows: 1
   :widths: 25 15 60

   * - Manifest
     - Nominal sampling
     - Notes on the current file
   * - ``gaslistR10K.dat``
     - 10,000
     - Selects ``h2o_ucl2017_xsecs_R10K.pic`` for water and
       ``12C1H4_xsecs_R10K.pic`` for methane. Some species have ``nn`` entries.
   * - ``gaslistR30K.dat``
     - 30,000
     - Selects ``h2o_UCL2017_xsecs_R30K.pic`` for water and
       ``ch4_hitemp_xsecs_R30K.pic`` for methane; it also lists additional
       species and per-molecule isotopologue tables (for example
       ``iso_13co_li``, ``iso_c18o``, ``iso_h2_18o``, ``iso_13ch4``).

R30K has about three times as many samples per interval, so a larger
opacity array and more work per wavelength. Finer sampling does not guarantee
a better fit; test sensitivity on the instrument-processed model with the
atmosphere and processing fixed.

Switching manifests is not a pure resolution test: the line data can differ
too (see the methane files). Check provenance and broadening before blaming
sampling. Renaming a table does not change its sampling; its wavelength grid
does.

The instrument ``R_file`` or ``fwhm`` controls how ``specops.proc_spec``
processes the emergent spectrum. It does not change table sampling, and
``gaslistR30K.dat`` does not make the observations R=30,000.

.. note::

   ``gaslistR10K_old.dat`` (used by ``check_brewster.py``) is a separate
   manifest, not an alias for ``gaslistR10K.dat``; ``gaslistRox.dat`` has
   been removed. ``malk`` substitutes K and Na filenames: 0 none, 1
   ``K_Mike_``/``Na_Mike_``, 2 ``K_2021_``/``Na_2021_``. The plotting notebook
   reads the manifest directly, i.e. ``malk=0``. Record the manifest,
   filenames, and ``malk`` of each run.

Table layout and units
----------------------

Pickle tables contain:

.. code-block:: python

   wavenumber, table_pressure, table_temperature, cross_section = pickle.load(handle)

* ``wavenumber``: cm\ :sup:`-1`.
* ``table_pressure``: bar.
* ``table_temperature``: K.
* ``cross_section``: linear, cm\ :sup:`2` per absorbing particle (molecule,
  or atom for Na and K), axes ``(pressure, temperature, wavenumber)``.

Wavelength in µm is ``1e4 / wavenumber``; it decreases as wavenumber
increases, so reverse coordinates and cross sections to plot against
increasing wavelength.

The pickle branch of ``utils.get_opacities`` interpolates log cross sections
in log pressure and returns ``(gas, model_pressure, table_temperature,
wavelength)``. The Fortran line-opacity routine then interpolates in log
temperature. In each layer the cross section is multiplied by VMR and total
column density, converting cm\ :sup:`2` to m\ :sup:`2` for the SI column
density.

Entries whose log cross section is NaN, or :math:`-\infty` from an exact zero
(e.g. truncated line wings), are set to :math:`\log_{10}\sigma=-50`
(effectively no absorption). This keeps the model finite but supplies no
physical opacity, so check the coverage of your tables.

Respect each table's pressure, temperature, and wavelength limits. The
plotting example rejects out-of-range requests and checks for invalid cross
sections without flooring them. It covers pickle tables only.

HDF5 tables
-----------

Manifest entries ending in ``.hdf5`` use the HDF5 branch of
``utils.get_opacities``. Tables store ``log(sigma)`` (base-10) with axes
``(pressure, temperature, wavenumber)``. The unit must be declared in the
group attribute ``log_sigma_units`` and/or the ``Units`` attribute of the
``log(sigma)`` dataset, as one of:

* ``log10(sigma/cm^2)``: used unchanged;
* ``log10(sigma/m^2)``: converted to cm\ :sup:`2` by adding 4 (e.g. Cthulhu
  tables).

A missing, unrecognised, or conflicting unit raises ``ValueError``. Earlier
versions assumed m\ :sup:`2` for all HDF5 tables, so unattributed files that
used to load now fail: check the table's real unit, then add the attribute.
:doc:`Tutorial 10 <../tutorials/Brewster_v2_Tutorial_10_Isotopologue_Opacity>`
writes an HDF5 table with these attributes and resamples it onto the R30K grid.

Plot the gas cross sections
---------------------------

Illustrative plots at **T = 1000 K, P = 1 bar**, without abundance weighting,
convolution, or rebinning.

.. figure:: ../_static/gas_opacity_r10k.png
   :alt: Native R10K cross sections for water, CO, CO2, methane, ammonia, FeH, sodium and potassium at 1000 K and 1 bar.
   :width: 100%

   R10K cross sections from ``gaslistR10K.dat``. Each panel has its own
   vertical scale, so band strengths are not relative spectral
   contributions. Tiny cross sections and flat tails come from the tables
   and are not established physical continua.

.. figure:: ../_static/gas_opacity_resolution.png
   :alt: CO cross sections from the R10K and R30K tables between 2.30 and 2.32 micrometres at 1000 K and 1 bar.
   :width: 100%

   Native sampling of the two CO tables over a narrow interval, at the same
   P and T. This compares the files only, not line-data provenance or
   convolved spectra.

To reproduce: :doc:`worked notebook <../tutorials/Brewster_v2_Tutorial_9_Gas_Opacity>`
(:download:`download <../tutorials/Brewster_v2_Tutorial_9_Gas_Opacity.ipynb>`).
Set ``project_root`` to your checkout and ``opacity_directory`` to your
Linelists folder; the default relative path assumes the kernel starts in
``docs/source/tutorials/``. Needs NumPy, SciPy, Matplotlib, and Jupyter; it
reads the tables without running the forward model.

The notebook interpolates log cross section at the requested log P and log T.
After regridding, index only on the new grid: reusing an old index silently
plots a different pressure. Only load pickle files from trusted sources.

Other opacity sources
---------------------

Line cross sections are not the only opacity. CIA uses separate tables;
H-minus bound-free/free-free and H2-minus free-free come from the BFF
calculation (``do_bff``); Rayleigh scattering and :doc:`clouds` are computed
separately.

CH4 Rayleigh scattering and H2–CH4 CIA are added only for a gas recognised as
the main methane isotopologue: ``ch4``, ``12ch4``, or ``12C1H4``
(case-insensitive, optional ``iso_`` prefix). Minor isotopologues such as
``iso_13ch4`` or ``iso_12ch3D`` do not count. For abundance profiles see
:doc:`gases`.
