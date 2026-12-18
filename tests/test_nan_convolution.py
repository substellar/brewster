"""A model spectrum containing NaN gives NaN at every observed point, at once."""
import time

import numpy as np

import specops


def _model():
    wl = np.exp(np.linspace(np.log(2.85), np.log(5.17), 17866))
    fl = 1 + 0.1 * np.sin(wl * 300)
    fl[5000] = np.nan
    return wl, fl


def test_conv_non_uniform_R_nan():
    wl, fl = _model()
    obs = np.linspace(2.9, 5.1, 3000)
    R = np.full(obs.size, 3000.0)
    # what the whole-grid averages used for non-finite input give
    old = [specops._gaussian_average(fl, wl, obs[i], obs[i] / R[i] / 2.355)[0]
           for i in range(0, obs.size, 300)]
    assert np.all(np.isnan(old))
    t = time.perf_counter()
    out = specops.conv_non_uniform_R(fl, wl, R, obs)
    assert time.perf_counter() - t < 0.2
    assert out.shape == obs.shape and np.all(np.isnan(out))


def test_prism_nan():
    wl, fl = _model()
    obspec = np.vstack((np.linspace(2.9, 5.1, 3200), np.ones(3200), np.ones(3200)))
    modspec = np.vstack((wl, fl))
    fortran = specops.prism(np.asfortranarray(obspec), np.asfortranarray(modspec), 2.2)[0:3200]
    assert np.all(np.isnan(fortran))
    out = specops.prism_non_uniform(obspec, modspec, 2.2)
    assert out.shape == (3200,) and np.all(np.isnan(out))
