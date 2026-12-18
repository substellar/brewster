Cross-section downsampling
==========================

Resample high-resolution molecular cross sections onto a smaller, nearly
constant-resolving-power wavenumber grid before loading them into Brewster.
The pressure and temperature grid is unchanged.

Two reference notebooks go from text files to an HDF5 table, with checks and
plots. The first uses nearest-neighbour sampling; the second interpolates at
new grid points:

.. toctree::
   :maxdepth: 1

   Nearest-neighbour sampling <tutorials/Example_constant_R_downsampling_binning.ipynb>
   Linear interpolation <tutorials/Example_constant_R_linear_interp.ipynb>

They handle molecular line cross sections only: no line-list generation, CIA
or cloud tables, or instrument convolution. For opacity selection in a model,
see :doc:`model_components/opacities`.

Choose the resampling method
----------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 39 39

   * - Property
     - Nearest-neighbour sampling
     - Linear interpolation
   * - Output value
     - Cross section copied from the nearest source wavenumber.
     - Linear cross section evaluated at one wavenumber.
   * - Algorithm
     - Locate the two bracketing source points and select the closer one.
     - Use ``np.interp`` on the source wavenumber and cross-section arrays.
   * - Integrated cross section
     - Not generally preserved; a coarse grid can miss narrow peaks.
     - Not generally preserved; a coarse grid can miss narrow peaks.
   * - Coverage
     - Requires the source to cover every requested target point.
     - Restricts the output to the overlap of source and requested ranges.

Nearest-neighbour sampling keeps an existing source value at each target;
linear interpolation estimates values between source points. Neither averages
over a bin or conserves integrated cross section, flux, or transmission.
Before choosing a production resolution, compare the instrument-processed
spectrum against a finer-opacity calculation.

Despite its filename, ``Example_constant_R_downsampling_binning.ipynb``
performs nearest-neighbour sampling, not binning.

Inputs and configuration
------------------------

Requires NumPy, Matplotlib, h5py, and Jupyter, and existing cross-section text
files. The example settings (change them to match your files) are CO from
ExoMol, line list Li2015, isotopologue ``12C-16O``, H2–He broadening.

Each text file has at least two columns:

.. code-block:: text

   wavenumber_cm^-1    linear_cross_section

Confirm the source units: both notebooks label values as cm² per molecule and
do no unit conversion.

Expected directory and filename pattern:

.. code-block:: text

   output_0.01_delta_nu/
     CO  ~  (12C-16O)/ExoMol/Li2015/
       CO_T500.0K_log_P0.0_H2-He_sigma.txt

This is 500 K and 1 bar: the filename contains ``np.log10(pressure)``, not
pressure in bar. For ``isotope = "default"`` the species directory is just
``CO``. Use the notebook's ``cross_section_path`` function to check paths
rather than guessing the formatting of non-integer log pressures.

Edit the configuration cell before processing:

.. code-block:: python

   species = "CO"
   database = "ExoMol"
   linelist = "Li2015"
   isotope = "12C-16O"
   broadening = "H2-He"

   target_R = 10_000.0
   nu_min, nu_max = 500.0, 20_000.0  # cm^-1: approximately 20 to 0.5 micrometres.

   # Use explicit paths if the kernel starts outside the input directory.
   input_root = Path("/path/to/output_0.01_delta_nu")

Keep the notebook imports, including ``from pathlib import Path``. Set
``pressures`` (bar) and ``temperatures`` (K) to the grid on disk; the example
has 14 pressures from :math:`10^{-4}` to 300 bar and 27 temperatures from 75 to
4000 K (378 files per species). The notebooks do not resample pressure or
temperature.

Output directories:

* The nearest-neighbour notebook derives ``output_nearest_neighbor_R10000``
  from ``target_R``.
* The interpolation notebook hard-codes ``output_uniform_R10000``; update it
  when changing resolution.
* Set ``hdf5_file`` after changing ``output_root``.
* Use separate directories per method and configuration: reruns overwrite text
  and HDF5 outputs.

Constant-resolution grids
-------------------------

Wavenumber :math:`\tilde\nu` is in cm\ :sup:`-1`; wavelength in micrometres is
:math:`\lambda = 10^4/\tilde\nu`. Here
:math:`R \simeq \tilde\nu/\Delta\tilde\nu \simeq \lambda/\Delta\lambda`
describes opacity sampling, not an instrumental line-spread function.

The nearest-neighbour notebook uses

.. math::

   \tilde\nu_k = \tilde\nu_{\min}\exp[(k+1/2)/R], \qquad
   N = \left\lfloor R\ln(\tilde\nu_{\max}/\tilde\nu_{\min})\right\rfloor,
   \qquad k=0,\ldots,N-1.

So :math:`\Delta\ln\tilde\nu=1/R`: the former bin-centre locations, without bin
edges or averages. The first and last points lie inside the requested limits.
The forward-spacing ratio is :math:`[\exp(1/R)-1]^{-1}`, approximately
:math:`R`.

For each target point, ``nearest_neighbor_sample`` selects

.. math::

   i_k = \operatorname*{arg\,min}_i
       |\tilde\nu_i^{\rm source}-\tilde\nu_k|,
   \qquad \sigma_k^{\rm out}=\sigma_{i_k}^{\rm source}.

* ``np.searchsorted`` finds the bracketing source indices; the closer one in
  wavenumber is copied. An exact tie selects the lower wavenumber; an exact
  match returns that point.
* Targets outside the source range raise an error.
* The output stores the **target wavenumbers**, not the selected source
  coordinates.
* Distance is in wavenumber, not wavelength; because
  :math:`\lambda=10^4/\tilde\nu` is nonlinear, the two can disagree.

The interpolation notebook uses a different grid:

.. math::

   \tilde\nu_k = \tilde\nu_{\min}(1+1/R)^k.

Its forward-spacing ratio :math:`\tilde\nu_k/(\tilde\nu_{k+1}-\tilde\nu_k)` is
exactly :math:`R`. ``np.interp`` interpolates linear cross sections in linear
wavenumber; the logarithmic grid does not imply logarithmic interpolation.

At the default limits and :math:`R=10{,}000`, nearest-neighbour sampling gives
36,888 points and interpolation 36,891 (if the source covers the full range),
with different coordinates. Do not mix the two grids across species in a
Brewster opacity set.

Process the full grid
---------------------

In the nearest-neighbour notebook, run the function-definition cells, then:

.. code-block:: python

   counts = sample_cross_section_grid()
   print(counts)
   if counts["missing"] or counts["failed"]:
       raise RuntimeError("Stop: the sampled pressure-temperature grid is incomplete.")
   write_hdf5()

The interpolation notebook calls ``write_hdf5`` in a later cell without this
guard; add it yourself:

.. code-block:: python

   counts = interpolate_grid()
   print(counts)
   if counts["missing"] or counts["failed"]:
       raise RuntimeError("Stop: the interpolated pressure-temperature grid is incomplete.")
   write_hdf5()

Its HDF5 reader rejects missing files and inconsistent grids, but leftover
files from an earlier run could be included. Resolve every missing or failed
input before packaging.

Before processing, check that inputs are finite, wavenumbers are positive and
unique, and cross sections are nonnegative. Both notebooks sort wavenumbers;
only the nearest-neighbour reader rejects duplicates. With interpolation,
differing source coverage can give different output grids at different
pressures or temperatures: use a common supported interval and check the
actual output bounds.

HDF5 layout and units
---------------------

Both notebooks write one group (``12C-16O`` here) containing:

.. list-table::
   :header-rows: 1

   * - Dataset
     - Shape
     - Stored quantity
   * - ``nu``
     - ``(nnu,)``
     - Increasing wavenumber in cm\ :sup:`-1`, float64.
   * - ``log(P)``
     - ``(npressure,)``
     - :math:`\log_{10}(P/\mathrm{bar})`, float64.
   * - ``T``
     - ``(ntemperature,)``
     - Temperature in K, float64.
   * - ``log(sigma)``
     - ``(npressure, ntemperature, nnu)``
     - Base-10 logarithm of cross section, float32, gzip compressed.

Group attributes record database, line list, broadening, version, and
modification date. The nearest-neighbour notebook also records
``Downsampling = "nearest-neighbour sampling"`` and ``Resolving power``; add
equivalent provenance for interpolation outputs.

Both writers apply ``np.log10(np.clip(sigma_file, 1e-250, None))``. The floor
lets zeros be stored in log form but also masks negative values. Validate the
linear inputs first and record the floor; it is a storage convention, not an
opacity continuum.

.. important::

   ``utils.get_opacities`` reads the units of HDF5 tables from the group
   attribute ``log_sigma_units`` and/or the ``Units`` attribute of
   ``log(sigma)``. It accepts only ``log10(sigma/cm^2)`` (used as is) or
   ``log10(sigma/m^2)`` (+4 added), ignoring spaces and case, and raises an
   error if the units are missing, unrecognised, or conflicting. Both
   notebooks write ``Units = "log10(sigma/cm^2)"`` (cross section per
   molecule). If your source files are not in cm², convert them or change
   the attribute to match.

Inspect and plot the result
---------------------------

After setting ``hdf5_file`` and ``group_name`` as in the notebook, inspect the
axes and one pressure-temperature slice:

.. code-block:: python

   import h5py
   import numpy as np
   import matplotlib.pyplot as plt

   pressure_target = 1.0       # bar
   temperature_target = 500.0  # K

   with h5py.File(hdf5_file, "r") as handle:
       group = handle[group_name]
       print(dict(group.attrs))
       print("Cross-section units:", group["log(sigma)"].attrs["Units"])
       nu = group["nu"][:]
       log_pressures = group["log(P)"][:]
       stored_temperatures = group["T"][:]
       expected = (len(log_pressures), len(stored_temperatures), len(nu))
       if group["log(sigma)"].shape != expected:
           raise ValueError("Unexpected cross-section axis order or shape.")
       for axis in (nu, log_pressures, stored_temperatures):
           if not np.isfinite(axis).all() or not (np.diff(axis) > 0).all():
               raise ValueError("Axes must be finite and strictly increasing.")
       if len(nu) < 2 or nu[0] <= 0 or stored_temperatures[0] <= 0:
           raise ValueError("Invalid wavenumber or temperature grid.")
       ip = np.abs(log_pressures - np.log10(pressure_target)).argmin()
       it = np.abs(stored_temperatures - temperature_target).argmin()
       # Cast before exponentiation so the float32 storage floor does not underflow.
       log_sigma_slice = np.asarray(group["log(sigma)"][ip, it, :], dtype=np.float64)

   if not np.isfinite(log_sigma_slice).all():
       raise ValueError("Non-finite cross sections in the selected slice.")
   sigma = 10.0 ** log_sigma_slice
   resolution = nu / np.gradient(nu)
   print("Sampling R (min, max):", resolution.min(), resolution.max())
   print("Selected P, T:", 10.0 ** log_pressures[ip], stored_temperatures[it])

   wavelength = 10_000.0 / nu
   order = np.argsort(wavelength)
   fig, ax = plt.subplots(figsize=(9, 5))
   ax.loglog(wavelength[order], sigma[order])
   ax.set_xlabel("Wavelength (micrometres)")
   ax.set_ylabel(r"Cross section (cm$^2$ molecule$^{-1}$)")
   fig.tight_layout()
   plt.show()

The plot assumes cm² per molecule. The slice is the nearest stored pressure
(in log P) and temperature, without interpolation; the printed values show
which state was used. ``np.gradient`` uses one-sided differences at the
endpoints, so small deviations from ``target_R`` are expected.

Before use in a retrieval
-------------------------

* Check every pressure-temperature slice for finite values and compare
  representative resampled cross sections with their sources. For
  nearest-neighbour sampling, verify endpoints and ties. Inspect narrow peaks
  for features the coarser grid missed.
* Use the same method, spectral limits, and resolving power for all species.
  The HDF5 loader requires exactly matching wavenumber and temperature grids
  across species; the same ``target_R`` alone is not enough.
* Point the gas manifest at the actual HDF5 filenames, keeping gas identifiers
  and metadata. The example writes ``12C-16O.hdf5``, which does not match an
  existing ``CO.hdf5`` entry until the mapping is updated. Set
  ``ModelConfig.xpath`` and ``ModelConfig.xlist`` as in
  :doc:`model_components/opacities`.
* The loader finds the group by species name (case-insensitive) or, failing
  that, a single top-level group. A lone ``12C-16O`` group can therefore serve
  the ``co`` entry; several unmatched groups raise an error.
* Keep the atmosphere within the tabulated pressure and temperature range and
  check spectral coverage. HDF5 pressure interpolation extrapolates silently,
  so a successful load does not prove the atmosphere is inside the grid.
* Compare forward-model spectra at fixed parameters against a finer opacity set
  with the same line data and broadening, after the same instrumental
  processing as the observations.

Keep the original high-resolution inputs, and record the method, grids, units,
floor, and provenance with each generated opacity set.
