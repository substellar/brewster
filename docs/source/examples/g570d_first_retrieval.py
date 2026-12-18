"""Copy to the Brewster repository root; see the First retrieval guide."""

import argparse
import os
from pathlib import Path

import numpy as np
from mpi4py import MPI

import settings
import test_module
import utils


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--opacities", required=True, type=Path)
    parser.add_argument("--output", type=Path, default=Path("results"))
    parser.add_argument("--runname", default="g570d_first")
    parser.add_argument("--iterations", type=int, default=10)
    parser.add_argument("--check", action="store_true",
                        help="Check initial states and likelihoods without sampling")
    options = parser.parse_args()
    if options.iterations < 1:
        parser.error("--iterations must be positive")
    if Path(options.runname).name != options.runname:
        parser.error("--runname must be a filename without directories")
    if not Path("utils.py").is_file():
        parser.error("Run from the Brewster repository root")
    if options.check and MPI.COMM_WORLD.Get_size() != 1:
        parser.error("Run --check with one process")

    if not options.check and MPI.COMM_WORLD.Get_size() < 2:
        parser.error("Sampling requires at least two MPI processes")
    if not options.check and options.output.exists():
        parser.error("Choose a new --output directory to preserve existing runs")

    np.random.seed(570)
    obspec = np.asfortranarray(np.loadtxt(
        "examples/example_data/G570D_2MHcalib.dat", unpack=True
    ), dtype="d")
    if obspec.shape[0] != 3 or not np.isfinite(obspec).all():
        raise ValueError("Expected three finite observation columns")
    if not (obspec[2] > 0).all() or not (np.diff(obspec[0]) > 0).all():
        raise ValueError("Require positive errors and increasing wavelengths")
    instrument = utils.Instrument(
        wavelength_range=[1.0, 2.5], obspec=obspec,
        R_file="examples/example_data/G570D_R_file.txt",
    )
    gases = ["h2o", "co", "co2", "ch4", "nh3", "h2s", "k", "na"]
    retrieval = utils.Retrieval_params(
        samplemode="mcmc", chemeq=0, gaslist=gases,
        gastype_list=["U"] * len(gases), do_fudge=0,
        ptype=2, do_clouds=0, npatches=1,
        cloud_name=["clear"], cloud_type=["None"],
        cloudpatch_index=[[1]], particle_dis=["None"], instrument=instrument,
    )
    model = utils.ModelConfig(
        samplemode="mcmc", do_fudge=0, do_bff=0, dist=5.84,
        xpath=str(options.opacities.resolve()) + os.sep,
        xlist="data/gaslistR10K.dat",
    )
    model.niter = options.iterations
    model.fresh = 0
    model.update_dictionary()

    gas_centres = dict(h2o=-3.5, co=-5.0, co2=-7.0, ch4=-3.5,
                       nh3=-5.5, h2s=-6.0, K_Na=-6.5)
    for name, entry in retrieval.dictionary["gas"].items():
        parameter = entry["params"]["log_abund"]
        parameter["MC_init_dis"] = ["normal", gas_centres[name], 0.2]
        parameter["MC_prior_range"] = [-12.0, 0.0]

    pt_settings = dict(
        alpha1=(0.35, 0.02, [0.0, 1.0]),
        alpha2=(0.15, 0.01, [0.0, 1.0]),
        logP1=(-1.0, 0.1, [-4.0, 2.4]),
        logP3=(1.5, 0.1, [-4.0, 2.4]),
        T3=(1800.0, 50.0, [500.0, 3500.0]),
    )
    for name, (centre, width, bounds) in pt_settings.items():
        parameter = retrieval.dictionary["pt"]["params"][name]
        parameter["MC_init_dis"] = ["normal", centre, width]
        parameter["MC_prior_range"] = bounds

    refinement = retrieval.dictionary["refinement_params"]["params"]
    q = (71492e3 / (model.dist * 3.086e16)) ** 2
    for name, centre, width, bounds in (
        ("logg", 4.9, 0.05, [0.0, 6.0]),
        ("r2d2", q, 0.1 * q, [0.0, 1.0]),
        ("dlambda", 0.0, 0.0001, [-0.01, 0.01]),
    ):
        refinement[name]["MC_init_dis"] = ["normal", centre, width]
        refinement[name]["MC_prior_range"] = bounds

    args = utils.ArgsGen(retrieval, model, instrument, obspec,
                         Mass_priorange=[1.0, 80.0], R_priorange=[0.5, 2.0])
    settings.init(args)
    names, _ = utils.get_all_parametres(retrieval.dictionary)
    model.ndim = len(names)
    model.nwalkers = 16 * model.ndim
    if MPI.COMM_WORLD.Get_rank() == 0:
        print("Parameters:", names)
        print("Walkers:", model.nwalkers, "Iterations:", model.niter)

    if options.check:
        settings.cia = args.cia
        settings.cloudata = args.cloudata
        settings.linelist = utils.get_opacities(
            args.gaslist, args.w1, args.w2, args.press,
            args.xpath, args.xlist, args.malk,
        )
        initial = utils.MC_P0_gen(retrieval.dictionary, model, args)
        for theta in initial[:3]:
            value = test_module.lnprob(theta, retrieval)
            if not np.isfinite(value):
                raise ValueError("Initial state has a non-finite log posterior")
            print("Initial log posterior:", value)
        print("Check passed for three initial states; no chain was generated")
        return

    # The current runner imports PyMultiNest even when using emcee.
    import retrieval_run

    output = options.output.resolve()
    io = utils.IOConfig(runname=options.runname,
                        outdir=str(output) + os.sep,
                        runtest=1, make_arg_pickle=2)
    # These three runner paths are used directly, without prepending outdir.
    io.chaindump = str(output / io.chaindump)
    io.statfile = str(output / io.statfile)
    io.rfile = str(output / io.rfile)
    # Keep the saved IO dictionary consistent without regenerating filenames.
    io.dictionary["params"].update(
        chaindump=io.chaindump, statfile=io.statfile, rfile=io.rfile)
    retrieval_run.brewster_reterieval_run(retrieval, model, io)


if __name__ == "__main__":
    main()
