"""With do_bff = 1 the chemical equilibrium table supplies e-, H, H-, H2 and
He (utils.BFF_SPECIES): bff_raw (free chemistry) has these five columns, and
gases_myP (chemical equilibrium) has them as its five leading columns before
the requested gases. The forward model scales the five to fill what the
trace gases leave."""
import pickle

import numpy as np

import utils

TABLE = utils._DATA_DIR / "chem_eq_tables_P3K.pic"


def _table():
    with open(TABLE, "rb") as f:
        return pickle.load(f)


def test_species_order():
    names = list(_table()[4])
    idx = utils.bff_species_indices(names)
    assert [names[i] for i in idx] == ["e-", "H", "H-", "H2", "He"]


def test_free_chemistry_bff_raw_has_five_columns():
    met, co, T, P, names, ab = _table()
    press = np.logspace(-4, 2.3, 20)
    bff_raw = utils.sort_bff_and_CE(0, TABLE, press, ["h2o"])[0]
    assert bff_raw.shape == (T.size, press.size, 5)
    # at solar metallicity H2 and He dominate where the gas is molecular
    cold = np.argmin(np.abs(T - 1000))
    assert np.all(10 ** bff_raw[cold, :, 3] > 0.7) and np.all(10 ** bff_raw[cold, :, 4] > 0.1)
    # columns are the table's, interpolated linearly in log P
    names = list(names)
    im, ic = int(np.where(met == 0.0)[0][0]), int(np.where(co == 1.0)[0][0])
    for k, sp in enumerate(utils.BFF_SPECIES):
        expect = np.interp(np.log10(press), P, np.log10(ab[im, ic, cold, :, names.index(sp)]))
        np.testing.assert_allclose(bff_raw[cold, :, k], expect, rtol=1e-12, atol=1e-12)


def test_chemical_equilibrium_leading_columns():
    met, co, T, P, names, ab = _table()
    names = list(names)
    press = np.logspace(-4, 2.3, 8)
    gaslist = ["h2o", "ch4"]
    gases_myP = utils.sort_bff_and_CE(1, TABLE, press, gaslist)[4]
    cols = [names.index(sp) for sp in utils.BFF_SPECIES]
    cols += [[n.lower() for n in names].index(g) for g in gaslist]
    assert gases_myP.shape == (met.size, co.size, T.size, press.size, 5 + len(gaslist))
    logp = np.log10(press)
    for im, ic, it in [(6, 2, 0), (0, 0, 30), (12, 5, 59)]:
        expect = np.array([np.interp(logp, P, np.log10(ab[im, ic, it, :, c])) for c in cols]).T
        np.testing.assert_allclose(gases_myP[im, ic, it], expect, rtol=1e-12, atol=1e-12)
