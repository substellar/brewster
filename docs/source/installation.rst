.. Brewster_v2 documentation master file, created by
   sphinx-quickstart on Tue Jan 27 13:08:34 2026.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

Installation
============


Python and Fortran dependencies
-------------------------------

- Python 3.8–3.11 (3.11 is used below). Python 3.12 and newer are not
  tested.
- Fortran compiler (gfortran)
- Python packages in ``requirements.txt``
- Gas opacity and cloud optical data, downloaded separately (below)

Example
~~~~~~~

.. code-block:: bash

   git clone https://github.com/fwang23nh/brewster_v2.git
   cd brewster_v2
   conda create -n brewster python=3.11
   conda activate brewster
   conda install --file requirements.txt -c conda-forge
   # build Fortran modules
   make clean
   ./build

Run the build and all later Python commands in the same Conda environment.
``requirements.txt`` also pulls in native runtime and MPI packages; install a
compatible Fortran compiler before building.

- **PyMultiNest** and its native MultiNest library are not in
  ``requirements.txt`` but are required for every sampler mode, because the
  retrieval runner always imports PyMultiNest.
- **nautilus** (optional): ``pip install nautilus-sampler``; see :doc:`nautilus`.

Build details:

- Fortran sources are in ``forward_model/``. The build writes the four Python
  extensions, objects, modules, static library, and f2py signatures to
  ``forward_model/build/``.
- ``./build PYTHON=/path/to/python`` selects the Python interpreter.
- When upgrading an existing checkout, move old root-level extension binaries
  out of the repository first.
- Every ``./build`` prints platform, Python, NumPy, f2py, Fortran compiler,
  and build-tool versions, even when up to date. Include this block and the
  error output when reporting a build failure.

Default CIA and chemical-equilibrium tables are read from the repository's
``data/`` directory; custom paths in a driver are used as given.


Download Brewster v2 reference data
-----------------------------------

Download the gas opacity and cloud optical data into folders reachable from
your working folder. Examples call them ``Linelists`` and ``Clouds`` and
place them next to ``brewster_v2``, but any name and location works; set the
paths in your driver.


`Download R = 10K opacity files`_

`Download R = 30K opacity files`_

`Download R = 100K opacity files`_

.. _Download R = 10K opacity files: https://star.herts.ac.uk/~bb/public_files/R10K_Feb2026.tar.gz
.. _Download R = 30K opacity files: https://star.herts.ac.uk/~bb/public_files/R30K_Jan2026.tar.gz
.. _Download R = 100K opacity files: https://star.herts.ac.uk/~bb/public_files/R100K_Mar2026.tar.gz


`Download Cloud Mie Coefficient Files`_

.. _Download Cloud Mie Coefficient Files: https://star.herts.ac.uk/~bb/public_files/clouds.tar.gz


Test the installation with ``check_brewster.py`` after updating the gas
opacity and cloud folder paths at the top of the file:

.. code-block:: bash

   python check_brewster.py

It runs clear and cloudy benchmark cases and reports outputs differing by
more than 1% from stored benchmarks. It uses ``data/gaslistR10K_old.dat``, so
the downloaded files must match that manifest. Passing shows agreement with
the benchmarks, not independent physical validation. The December 2026 CH4
Rayleigh/CIA identification fix changes the T-dwarf case by less than 0.02%,
within the 1% mean tolerance. Investigate any reported difference before
changing reference outputs.

Next: :doc:`quickstart`. For build or data problems, see
:doc:`troubleshooting`.
