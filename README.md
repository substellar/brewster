# Brewster
A spectral inversion code for retrieval analysis of emission spectra from brown dwarfs and giant planets.

### Installation and documentation

For installation instructions, tutorials, example retrievals and
API references, please see the [Brewster documentation](https://brewster.readthedocs.io/en/latest/).

## What's needed to run the code:
- Everything in this repository
- Atmospheric Models
- Line lists 
- Clouds (.mieff files) 
- gFortran compiler (https://gcc.gnu.org/wiki/GFortranBinaries or https://hpc.sourceforge.net)
 
 The Atmospheric Models can live anywhere on your machine.

## Current Installation Process for Brewster
1. If you do not have a fortran compiler on your machine, get the proper version of the gfortran compiler from https://gcc.gnu.org/wiki/GFortranBinaries or https://hpc.sourceforge.net.
2. Git clone or fork the directory and place wherever your code lives. (If you plan to make any changes to the code you might like to incorporate into the master branch via a pull request, you should probably fork it.)
3. To keep various package versions clean and organized, you should create a Python 3 environment, ideally Python <=3.11, as that is the version that will be needed to run the code on a cluster. (See list of packages needed in requirements.txt)
4. You will need to get access to the Linelist and Clouds folders that are shared via Dropbox. Place the Clouds and Linelists folders at the same level as this repository: 
```bash
|-- Clouds/
|-- Linelists/
|--brewster_v2/
   |-- README.md
   |-- data/
      
 ```
5. Run `./build` from the Brewster directory with the Python environment you use for retrievals active. The Fortran sources are in `forward_model/` and all generated files go into `forward_model/build/`. Run `make clean` before rebuilding after a compiler or Python environment change. If upgrading from a checkout built with the old layout, move any old extension binaries out of the repository root so they cannot shadow the compatibility imports.
6. To test that everything is properly installed, run the check_brewster.py file, by typing ```python check_brewster.py``` in the terminal making sure you are in the brewster working directory.

Please post any problems to the issue tracker.
