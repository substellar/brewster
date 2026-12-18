.. Brewster_v2 documentation master file, created by
   sphinx-quickstart on Tue Jan 27 13:08:34 2026.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

Tutorials
=========

Each notebook is self-contained, with its own example inputs. Start with
Tutorials 1–3 (configuration, spectrum generation, instrument response files).

Before running a notebook
-------------------------

Use a fresh kernel, run cells in order, and edit local paths first. The
documentation build does not execute notebooks, so displayed outputs may come
from earlier runs and do not validate the current code. Tutorial 4 shows code
only; its outputs will be added once its example retrieval is rerun with the
current version.

For a first end-to-end run, start with :doc:`quickstart` and
:doc:`first_retrieval`.

Worked notebooks
-----------------

.. toctree::
   :maxdepth: 1

   Tutorial 1: Configure a retrieval <tutorials/Brewster_v2_Tutorial_1_ClassIntro.ipynb>
   Tutorial 2: Generate a spectrum <tutorials/Brewster_v2_Tutorial_2_Make_a_Spectrum.ipynb>
   Tutorial 3: Prepare instrument response files <tutorials/Brewster_v2_Tutorial_3_R_file_template.ipynb>
   Tutorial 4: Analyse a clear-atmosphere retrieval <tutorials/Brewster_v2_Tutorial_4_Clear_Retrieval_Analysis.ipynb>
   Tutorial 4.5: Analyse a cloudy retrieval <tutorials/Brewster_v2_Tutorial_4.5_Cloudy_Retrieval_Analysis.ipynb>
   Tutorial 5: Inspect MultiNest priors <tutorials/Brewster_v2_Tutorial_5_multinest_prior_intro.ipynb>
   Tutorial 6: Inspect cloud diagnostics <tutorials/Brewster_v2_Tutorial_6_Cloud_Postprocessing.ipynb>
   Tutorial 7: Compare retrieved and equilibrium chemistry <tutorials/Brewster_v2_Tutorial_7_Gas_Abundances_vs_Chemical_Equilibrium.ipynb>
   Tutorial 8: Configure a gradient P–T profile <tutorials/Brewster_v2_Tutorial_8_TP_Profile_Type_4.ipynb>
   Tutorial 9: Inspect gas opacity tables <tutorials/Brewster_v2_Tutorial_9_Gas_Opacity.ipynb>
   Tutorial 10: Compute and downsample an isotopologue opacity table <tutorials/Brewster_v2_Tutorial_10_Isotopologue_Opacity.ipynb>

For the nearest-neighbour and linear-interpolation cross-section resampling
notebooks, see :doc:`Cross-section_downsampling`. For posteriors of bolometric
luminosity, effective temperature, radius, and mass, see :doc:`postprocessing`.
