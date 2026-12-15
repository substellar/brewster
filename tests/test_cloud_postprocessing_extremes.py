"""cloud_postprocessing size-distribution columns: log-space sums."""
import math

import numpy as np
import pytest

import cloud_postprocessing as cp

RADIUS = 1e-7 * 2.2 ** (np.arange(40) / 3.0)           # cm, as cloudcalcs
DR = RADIUS * 0.2
QEXT = 0.5 + np.linspace(0, 2, 40)
SPECIES = next(iter(cp.SPECIES_PROPERTIES))


def _hansen_old(dtau1, a_um, b):
    """The previous implementation (ndz / log_gamma round trip)."""
    a = a_um * 1e-4
    arg1 = (-RADIUS / (a * b)) + np.log(DR)
    arg2 = ((1.0 - 3.0 * b) / b) * np.log(RADIUS)
    bot = np.sum(np.exp(arg1 + arg2 + np.log(QEXT * cp.PI * RADIUS**2)))
    logcon = math.log(dtau1 / bot)
    lg = math.lgamma((1.0 - 2.0 * b) / b)
    ndz = math.exp(logcon + lg - (((2.0 * b) - 1.0) / b) * math.log(a * b))
    logcon = (((2.0 * b) - 1.0) / b) * math.log(a * b) + math.log(ndz) - lg
    return np.exp(logcon + arg1 + arg2)


def _hansen_weights(dtau1, a_um, b, monkeypatch):
    seen = {}
    monkeypatch.setattr(cp, "_material_columns_from_weights",
                        lambda w, r, s: seen.setdefault("w", w) is not None and (1.0, 1.0))
    cp._hansen_material_column(dtau1, a_um, b, RADIUS, DR, QEXT, SPECIES)
    return seen.get("w")


def _lognormal_weights(dtau1, rg_um, sig, monkeypatch):
    seen = {}
    monkeypatch.setattr(cp, "_material_columns_from_weights",
                        lambda w, r, s: seen.setdefault("w", w) is not None and (1.0, 1.0))
    cp._lognormal_material_column(dtau1, rg_um, sig, RADIUS, DR, QEXT, SPECIES)
    return seen.get("w")


def test_hansen_normal_unchanged(monkeypatch):
    w = _hansen_weights(2.0, 1.5, 0.15, monkeypatch)
    np.testing.assert_allclose(w, _hansen_old(2.0, 1.5, 0.15), rtol=1e-12)


@pytest.mark.parametrize("a_um,b", [(1.5, 0.15), (1.0, 0.01), (1e-5, 0.01), (50.0, 1.0)])
def test_hansen_normalised_and_finite(monkeypatch, a_um, b):
    w = _hansen_weights(2.0, a_um, b, monkeypatch)
    assert w is not None and np.all(np.isfinite(w))
    # 1 um optical depth of the distribution = dtau1
    assert np.sum(w * QEXT * cp.PI * RADIUS**2) == pytest.approx(2.0, rel=1e-12)


@pytest.mark.parametrize("rg_um,sig", [(0.8, 0.4), (1e-6, 0.01), (1e4, 0.01)])
def test_lognormal_normalised_and_finite(monkeypatch, rg_um, sig):
    w = _lognormal_weights(2.0, rg_um, sig, monkeypatch)
    assert w is not None and np.all(np.isfinite(w))
    assert np.sum(w * QEXT * cp.PI * RADIUS**2) == pytest.approx(2.0, rel=1e-12)
