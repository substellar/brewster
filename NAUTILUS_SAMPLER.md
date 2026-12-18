# Running retrievals with nautilus

`samplemode = "nautilus"` runs a retrieval with the [nautilus](https://nautilus-sampler.readthedocs.io/en/stable/) nested sampler. It is an alternative to MultiNest. Nautilus uses neural-network bounds and usually needs fewer likelihood calls than MultiNest, but it does not make one forward-model call any faster. Check how many calls MultiNest needed, and how long one call takes, before expecting a speed-up.

Nautilus samples the same posterior as MultiNest:

- The parameter vector, mass and radius (`M`, `R`), and every `Multinest_prior` specification are the same.
- The prior transform is the existing unit-cube transform (`Priors.transform`).
- The prior terms MultiNest evaluates inside `test_module.lnlike` are applied in the same way: the ptype-1 gamma smoothing and the ptype-4 and ptype-7 non-inversion checks.

An existing MultiNest driver therefore needs only the sampler settings below.

## Installation

Install it once in the cluster Python environment:

```bash
pip install nautilus-sampler
```

Checkpointing also needs `h5py`, which Brewster already uses. MultiNest and MCMC runs do not need nautilus: it is imported only inside the nautilus branch of `retrieval_run.py`.

## Driver settings

Copy an existing MultiNest driver and change the sampler block:

```python
samplemode = "nautilus"

model_config_instance = utils.ModelConfig(samplemode, do_fudge, cloudpath=cloudpath)
# ... dist, xlist, xpath, do_bff etc. as before ...
model_config_instance.n_live = 2000               # live points
model_config_instance.n_batch = 510               # likelihood calls per batch; use a multiple of the worker count
model_config_instance.n_networks = 4              # neural networks per bound
model_config_instance.f_live = 0.01               # stop exploring when the live set holds < 1% of the evidence
model_config_instance.n_eff = 10000               # target effective posterior sample size
model_config_instance.discard_exploration = True  # needed for an unbiased posterior and evidence
model_config_instance.resume = True               # continue from the checkpoint if it exists
model_config_instance.update_dictionary()

re_params = utils.Retrieval_params(samplemode=samplemode, ...)   # same arguments as before
```

These are the defaults, except `n_batch` (default `None`) and `resume`. When `n_batch` is `None`, nautilus uses the smallest multiple of the number of MPI workers that is at least 100. With 256 ranks there are 255 workers, so `255` or `510` keeps every worker busy.

Set priors through `Multinest_prior`, exactly as for MultiNest; for example the `set_uniform_prior(...)` helper in the t_dwarf scripts. The MultiNest settings (`n_live_points`, `sampling_efficiency`, `evidence_tolerance`, ...) are ignored in nautilus mode.

### What the settings mean

Nautilus runs in two phases:

1. **Exploration** builds a sequence of nested regions ("bounds" or "shells"), each one closer to the high-likelihood region.
2. **Sampling** keeps drawing points inside those shells until the posterior reaches `n_eff` effective samples.

The progress table in the log shows both phases: the `f_live` column counts down during exploration, and `N_eff` counts up during sampling.

**`n_batch`: points evaluated per step.** Nautilus proposes `n_batch` parameter vectors, sends them all to the MPI pool, waits for every likelihood, and only then decides what to do next.

- **Use a multiple of the worker count.** A 256-rank job has 1 master and 255 workers. With `n_batch = 510`, each worker computes about 2 forward models per batch. With a number like 300, the first 255 points finish, then only 45 workers have a second point while 210 sit idle until the batch ends.
- **Two or more points per worker** also evens out calls that take different times, because the schwimmbad pool hands out tasks as workers free up (a point rejected with −inf returns almost at once).
- **Trade-off:** every point in a batch comes from the same bound, and bounds are only updated between batches. Larger batches keep the workers busier, but the sampler adapts a little less often. Keep `n_batch` well below `n_live`.
- **Checkpoint:** the file is written after each batch, so at most one batch of work is lost if a job is killed.
- **For other job sizes,** use a multiple of the number of ranks minus 1; for example 127 or 254 on a 128-rank job.

**`n_networks`: neural networks per bound.** Each bound is defined by small neural networks trained on the points so far to predict where the likelihood is high. One network's boundary can be noisy, so nautilus trains `n_networks` of them and combines them. More networks give a more reliable region but take longer to train. Training happens between batches; with the MPI pool, the networks are trained in parallel on separate workers. 4 is the nautilus default; change it only if the log shows training taking a large fraction of the run time.

**`f_live`: when exploration stops.** During exploration, nautilus estimates what fraction of the total evidence Z is still in the live set, meaning the high-likelihood region not yet refined by a tighter shell. It adds shells until that fraction drops below `f_live` (1% for 0.01), then switches to sampling.

- A smaller `f_live` explores the peak more thoroughly, costs more likelihood calls and gives a slightly more accurate Z. A larger value stops sooner.
- The closest MultiNest setting is `evidence_tolerance = 0.5`. MultiNest stops once the estimated remaining evidence would change ln Z by less than 0.5, which still allows the remainder to be a large fraction of Z. `f_live = 0.01` is therefore a much stricter stopping rule.

**`n_eff`: posterior size.** The sampling phase continues until the weighted posterior has at least this many effective samples.

**`discard_exploration`: drop exploration points.** The points drawn while the shells were still being built are dropped from the final posterior and evidence. They came from bounds that were later refined, so keeping them would bias the results (nautilus documentation). `n_eff` is counted after they are dropped.

**`n_live`: live points.** The number of live points used to train each new bound. More live points give better bounds in many dimensions but cost more likelihood calls. It is not comparable with MultiNest's `n_live_points`, because the two samplers use live points differently.

Use a new `runname` (or `outdir`) for a nautilus run. The run name also names the checkpoint file, and nautilus does **not** check that a checkpoint belongs to the same problem.

## Running

Launch it the same way as MultiNest or emcee:

```bash
export OMP_NUM_THREADS=1
mpirun -n 256 python my_nautilus_driver.py
```

Do **not** use `python -m mpi4py.futures`, even though the nautilus documentation recommends it. Brewster needs every rank to run the driver script, so that `settings.runargs` and the shared-memory opacity arrays exist on every worker. Brewster therefore uses the schwimmbad `MPIPool`, as the emcee branch does. Rank 0 runs the sampler, applies the prior transform and trains the neural networks; the other ranks evaluate `lnlike`.

`verbose = True` prints a progress table to the job log, with the number of likelihood calls, `f_live`, the effective sample size and the running `log Z`.

## Checkpointing and restarting

The sampler state is saved to:

```
<outdir><runname>_nautilus.h5
```

It is updated after each shell during exploration and after each batch during sampling.

- `resume = True`: a new job with the same driver continues from the file. This lets a long retrieval be split across several shorter queue jobs. A finished run that is started again does not repeat any likelihood calls; it just rewrites the outputs.
- `resume = False`: the checkpoint is overwritten and the run starts from scratch.

Delete the `.h5` file, or change `runname`, whenever the retrieval setup changes: gases, priors, PT type, clouds, data or wavelength range.

## Outputs

At the end, rank 0 writes:

```
<outdir><runname>_nautilus_posterior.pic
```

It is a dictionary:

| key | content |
|---|---|
| `param_names` | parameter names, in parameter-vector order |
| `points` | weighted posterior samples in physical units, shape (n_samples, n_params) |
| `log_w` | log weights of `points` (not normalised) |
| `log_l` | log likelihood of `points` (includes the ptype-1 smoothing term) |
| `points_equal_weight` | equal-weight resample, for quick corner plots |
| `log_l_equal_weight` | log likelihood of the equal-weight samples |
| `log_z` | log evidence |
| `n_eff` | effective sample size |
| `n_like` | total number of likelihood calls |

It also prints `log Z`, the effective sample size, the number of likelihood calls and the weighted mean ± std of every parameter.

Reading it:

```python
import pickle
import numpy as np

res = pickle.load(open(outdir + runname + "_nautilus_posterior.pic", "rb"))
names = res["param_names"]
w = np.exp(res["log_w"] - np.max(res["log_w"]))
w = w / np.sum(w)

i = names.index("p_ref_h2o")
mean = np.sum(w * res["points"][:, i])
```

Use the weighted samples (`points`, with weights from `log_w`) for final numbers. The equal-weight resample is a degraded version of the posterior (nautilus documentation). For corner plots, pass `weights=w` to `corner`, or use `points_equal_weight`.

The `.h5` checkpoint holds the full sampler state. You can also rebuild the sampler from it in Python with the same prior and likelihood setup, then call `sampler.posterior()`.

The post-processing template (`nugbits_TEMPLATE.py`) reads only MCMC and MultiNest output so far. Feed it the nautilus samples by hand until it has a nautilus branch.

## Caveats

- **Evidence error:** nautilus reports `log_z` but no error on it. To compare evidences, use repeated runs.
- **ptype 1:** the gamma hyperprior and the smoothing term sit inside the likelihood for both nested samplers, so `log_z` from a ptype-1 run is not comparable with other PT types. Compare posteriors and spectra instead.
- **Worker errors hang the job:** if `lnlike` raises an exception on a worker, the MPI pool waits forever instead of stopping (schwimmbad behaviour; the emcee path is the same). If a job stops progressing, look for a Python traceback in the log.
- **Neural-network cost:** network training on rank 0 grows with the number of parameters. For about 30 parameters it should be small next to the forward model; check the first run's log.
- **Tuning:** nautilus documents no recommended `n_live` for about 30 parameters. 2000–3000 is a reasonable start; raise `n_live` if repeated runs disagree.

## Validation status

- **Implemented and tested:**
  - nautilus and MultiNest give identical parameter vectors and prior transforms for the J1237 ptype-1 setup (200 random cube points).
  - An MPI toy run (4 ranks, a 3-D Gaussian with a known answer) built the same way as the Brewster branch recovered `log Z` −6.911 against an exact −6.908, with the correct means and widths. A rerun from the `.h5` checkpoint resumed with no new likelihood calls.
- **Not yet done:** a full Brewster retrieval with the real forward model, and a side-by-side comparison with MultiNest on the same target (posteriors, `log Z`, `n_like`, wall time). Do this, for example for J1237, before switching production runs to nautilus.
