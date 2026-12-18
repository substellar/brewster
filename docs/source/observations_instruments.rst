Preparing observations and instruments
======================================

Brewster compares an instrument-processed model spectrum with measured flux
densities, so you need a data table and an instrument-response (R) file.
Worked examples (unit conversion, R-file construction, multiple instruments)
are in :doc:`Tutorial 3: Prepare instrument response files
<tutorials/Brewster_v2_Tutorial_3_R_file_template>`; this page lists the
conventions and checks.

Observation table and units
---------------------------

Whitespace-separated text, one measurement per row, three columns in this order:

.. code-block:: text

   # wavelength_um    flux_W_m-2_um-1    uncertainty_W_m-2_um-1
   1.10               1.20e-15          8.00e-17
   1.12               1.25e-15          8.50e-17
   1.14               1.30e-15          9.00e-17

(Illustrative values only.)

* Uncertainty is the 1σ error on flux density, not variance, inverse
  variance, S/N, or an upper limit.
* Internally ``obspec`` has shape ``(3, ndata)``, Fortran-contiguous float64.
* The standard likelihood assumes diagonal Gaussian errors; there is no input
  for upper limits or covariance matrices.
* Supply observed flux at the object's distance, not surface flux or a
  peak-normalized spectrum (unless you have adapted the model and likelihood).
  Absolute calibration sets the retrieved radius-to-distance scaling.
* Keep negative fluxes from noisy data; do not clip them to zero.
* Wavelengths, fluxes, and errors must be finite; wavelengths and errors
  strictly positive.

Convert flux units before passing arrays to Brewster. Jy is per frequency, so
the per-wavelength conversion depends on wavelength; apply it to both flux and
uncertainty, using the actual input unit (Jy vs µJy). Surface brightness is not
source flux. Record the original units and any calibration or extinction
corrections.

The spectroscopic R file
------------------------

The recommended spectroscopy path uses four columns:

.. list-table:: R-file columns
   :header-rows: 1
   :widths: 10 25 65

   * - Column
     - Quantity
     - Meaning
   * - 1
     - ``R``
     - Positive resolving power :math:`\lambda/\mathrm{FWHM}`.
   * - 2
     - Wavelength
     - Micrometres, matching the observation row.
   * - 3
     - Tolerance flag
     - 0: no extra variance; positive integer: shared variance-parameter index.
   * - 4
     - Scale flag
     - 0: no segment scale; positive integer: shared multiplicative-scale index.

Example for one segment with no nuisance parameters, matching the table above:

.. code-block:: text

   # R     wavelength_um    tolerance_flag    scale_flag
   100     1.10             0                 0
   100     1.12             0                 0
   100     1.14             0                 0

Use the observation's resolution curve, not the opacity-table sampling
resolution. Pixel spacing alone does not set resolving power; the
line-spread function and sampling per resolution element matter too.

Convolution uses a Gaussian kernel with :math:`\mathrm{FWHM}=\lambda/R` and
:math:`\sigma=\mathrm{FWHM}/2.355`, with discrete weights normalized over the
available model samples. Each kernel is evaluated within :math:`\pm10\sigma`
of the observed wavelength, falling back to the full model grid when the
omitted tails cannot be shown negligible (e.g. sparse grids or very large
distant flux). It is not a general measured-LSF interface and does not
integrate over detector-bin edges. Check sensitivity to model sampling and
edge coverage for your data.

``Instrument.load_R_file`` sorts the R file by wavelength and linearly
interpolates R onto the observed wavelengths. The tolerance flag, scale flag,
and optional convolution mode take the value of the *nearest* R-file row
(flags are never interpolated). A flag value covering no observed point
raises a warning.

* Clearest choice: one R-file row per observation, at matching wavelengths
  (the mapping then changes nothing).
* With a sparser R file, region boundaries fall midway between neighbouring
  rows. Place rows densely near boundaries and check the loaded ``logf_flag``
  and ``scales`` arrays against the observed wavelengths.
* Earlier versions applied flags row by row and required exactly one row per
  observation.

Mask and sort both tables together
----------------------------------

Apply bad-pixel masks, rejected channels, and wavelength cuts explicitly before
constructing ``Instrument`` and ``ArgsGen``. ``wavelength_range`` sets model
opacity coverage; it does not mask observations.

* Check for finite inputs and positive wavelengths, uncertainties, and
  resolving powers.
* Prefer equal row counts and matching wavelengths in both tables; otherwise
  check the nearest-row flag mapping.
* Apply masks, selections, and sorting to both tables together; record why
  points were excluded.
* Use nonnegative integer flags. After removing whole regions, renumber
  positive IDs consistently from 1.

For multiple instruments, concatenate observation and response rows as
matched pairs, assign flags, then apply one sorting permutation to both. For
duplicate wavelength centres, do not perturb wavelengths or average
automatically; decide how to handle overlaps and validate the result.

Construct the instrument
------------------------

Construct ``Instrument`` (from the R file prepared in Tutorial 3) before
``Retrieval_params``, and pass the same instrument and observation arrays to
``ArgsGen``. See Tutorial 1 in :doc:`tutorials` for these objects and
:doc:`first_retrieval` for a full run. Check that the loaded resolution and
flag arrays match the observation grid, and keep the final observation/R-file
pair together.

Model wavelength coverage must span every measurement plus the convolution
kernels and allowed wavelength shifts. A kernel truncated at the model
boundary is renormalized, giving finite but biased edge values. Check the
loaded opacity coverage and, where tables permit, compare with wider coverage.

Nuisance parameters and processing switches
-------------------------------------------

* **Tolerance:** flag ``j > 0`` maps to ``tolerance_parameter_j`` when
  ``do_fudge=1``. Its value is the base-10 log of **additive flux variance**:
  :math:`s_i=\sigma_i^2+10^{t_j}`. It is neither a fractional error nor a
  multiplier on the quoted uncertainty. Flag 0, or ``do_fudge=0``, leaves the
  quoted variance unchanged.
* **Scale:** flag ``j > 0`` creates ``scalej``. With ``do_scales=True`` on the
  R-file path it multiplies the model flux in those rows; flag 0 is unscaled.
  Keep a reference segment at flag 0, since free scales are degenerate with
  ``r2d2``.
* **Flag numbering:** use consecutive positive IDs from 1. Parameters are
  generated up to the maximum flag, so gaps create unused parameters; repeated
  IDs share one parameter. The MCMC tolerance-prior check identifies
  wavelength blocks, so use distinct tolerance IDs for separate contiguous
  instrument regions and inspect the prior mapping for overlapping or
  disjoint segments.
* **Wavelength shift:** ``vrad=False`` gives ``dlambda``, an additive shift in
  micrometres. ``vrad=True`` gives ``vrad`` in km s\ :sup:`-1`, with
  :math:`\Delta\lambda=\lambda v/(3\times10^5)`. Positive values shift the
  model redward. ``vsini=True`` adds rotational broadening in
  km s\ :sup:`-1`. These do not correct the data's reference frame; document
  any corrections already applied.
* **Switches:** ``ModelConfig.do_shift=False`` disables both shifting and
  rotational broadening in ``proc_spec``. ``do_conv=False`` returns the native
  model grid and skips R-file scaling; use it for inspection, not for
  comparison with the observed-grid likelihood. Where possible, disable
  unneeded parameters too, and inspect the parameter list.

Special paths and current limitations
-------------------------------------

**Bandwidth mode.** An optional fifth R-file column selects convolution mode:
``0`` = resolving power; ``1`` = first column is a full bandwidth in
micrometres. No other values are implemented. Mode 1 takes an arithmetic mean
of model samples in the interval, with no filter throughput, photon weighting,
or photometric calibration convention. It is not validated synthetic
photometry; test it against the real response before scientific use.
Tutorial 3 shows the format but does not establish its accuracy.

**Legacy** ``fwhm`` **path.** A non-``None`` ``fwhm`` makes ``proc_spec`` call
the Fortran ``prism`` routine, where the width is a multiple of the local
observation spacing, not a constant FWHM in micrometres. It uses centred
spacings (copying neighbours at the endpoints) and a :math:`\pm10\sigma`
window. Its likelihood now uses every observed point; earlier versions used
every third point (``[::3]``), so likelihoods and evidences from older
``fwhm`` runs are not directly comparable. Use the same ``fwhm`` in
``Instrument`` and ``Retrieval_params``. Prefer a calibrated R file for new
spectroscopic inputs.

Before launching a sampler
--------------------------

Any NaN in the model spectrum (e.g. from layers far outside the opacity-table
temperatures) makes both convolution paths return NaN at every observed point,
and the likelihood rejects the proposal. Frequent rejections indicate a
forward-model or prior problem, not an instrument setting.

Then:

* Plot the data, uncertainties, R curve, and region boundaries.
* Evaluate an instrument-processed model on the prepared grid; inspect
  residuals at joins and coverage edges, flux units, and wavelength shifts.
* Compare model sampling with instrument resolution. Finite output alone does
  not prove the response model is correct.
* Keep the original data, mask, preparation choices, units, response
  provenance, and final observation/R-file pair with the run configuration.
