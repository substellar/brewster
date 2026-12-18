"""The fixed-FWHM likelihood uses every observed point (not every third)."""
import types

import numpy as np
import pytest

import settings
import test_module
import utils


def test_fwhm_likelihood_uses_all_points(monkeypatch):
    rng = np.random.default_rng(1)
    n = 31
    obspec = np.vstack((np.linspace(1, 2, n), rng.normal(1, 0.1, n),
                        np.full(n, 0.05)))
    model = np.ones(n)
    args = types.SimpleNamespace(press=None, obspec=obspec, proftype=7,
                                 do_fudge=1, do_shift=0, do_scales=0,
                                 do_conv=1, fwhm=2.2)
    monkeypatch.setattr(settings, "runargs", args, raising=False)
    monkeypatch.setattr(utils, "get_all_parametres",
                        lambda d: (["tolerance_parameter_1"], [0.0]))
    monkeypatch.setattr(test_module, "modelspec",
                        lambda *a, **k: (None, None, None, None))
    monkeypatch.setattr(test_module, "proc_spec",
                        lambda **k: (obspec[0], model))
    re_params = types.SimpleNamespace(dictionary={}, samplemode="mcmc")
    logf = -4.0
    s = obspec[2] ** 2 + 10.0 ** logf
    expected = -0.5 * np.sum((obspec[1] - model) ** 2 / s
                             + np.log(2 * np.pi * s))
    assert test_module.lnlike(np.array([logf]), re_params) == \
        pytest.approx(expected, rel=1e-14)
