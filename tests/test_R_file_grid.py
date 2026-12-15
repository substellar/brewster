"""utils.Instrument.load_R_file: R-files on a grid other than the data's."""
import warnings

import numpy as np
import pytest

import utils


def _obs(n=200):
    wl = np.linspace(1.0, 2.0, n)
    return np.vstack((wl, np.ones(n), np.full(n, 0.1)))


def _write(path, rows):
    np.savetxt(path, np.asarray(rows, dtype=float))
    return str(path)


def test_same_grid_unchanged(tmp_path):
    obs = _obs()
    wl = obs[0]
    flags = np.where(wl < 1.5, 1, 2)
    scales = np.where(wl < 1.2, 0, 1)
    R = 1000 + 100 * wl
    f = _write(tmp_path / "R.txt", np.column_stack((R, wl, flags, scales)))
    inst = utils.Instrument(R_file=f, obspec=obs)
    np.testing.assert_array_equal(inst.logf_flag, flags)
    np.testing.assert_array_equal(inst.scales, scales)
    np.testing.assert_allclose(inst.R, R)


def test_coarse_grid_flags_nearest(tmp_path):
    obs = _obs()
    # 11 rows, 0.1 um apart; regions 1 below 1.45, 2 above.
    fwl = np.linspace(1.0, 2.0, 11)
    flags = np.where(fwl < 1.45, 1, 2)
    R = 2000 * fwl
    f = _write(tmp_path / "R.txt",
               np.column_stack((R, fwl, flags, np.zeros(11))))
    inst = utils.Instrument(R_file=f, obspec=obs)
    assert inst.logf_flag.shape == obs[0].shape
    nearest = fwl[np.abs(obs[0][:, None] - fwl).argmin(axis=1)]
    np.testing.assert_array_equal(inst.logf_flag,
                                  np.where(nearest < 1.45, 1, 2))
    np.testing.assert_allclose(inst.R, 2000 * obs[0])
    assert np.all(inst.scales == 0)
    np.testing.assert_array_equal(inst.wl, obs[0])


def test_descending_file_and_wider_range(tmp_path):
    obs = _obs()
    fwl = np.linspace(2.5, 0.5, 41)   # descending, beyond the data
    flags = np.where(fwl < 1.5, 1, 2)
    f = _write(tmp_path / "R.txt",
               np.column_stack((1000 * fwl, fwl, flags, np.zeros(41))))
    inst = utils.Instrument(R_file=f, obspec=obs)
    np.testing.assert_allclose(inst.R, 1000 * obs[0])
    assert inst.logf_flag[0] == 1 and inst.logf_flag[-1] == 2


def test_conv_mode_mapped(tmp_path):
    obs = _obs()
    fwl = np.linspace(1.0, 2.0, 5)
    conv = np.array([0, 0, 1, 1, 1])
    f = _write(tmp_path / "R.txt",
               np.column_stack((1000 * fwl, fwl, np.ones(5), np.zeros(5),
                                conv)))
    inst = utils.Instrument(R_file=f, obspec=obs)
    assert inst.conv_mode.shape == obs[0].shape
    assert inst.conv_mode[0] == 0 and inst.conv_mode[-1] == 1


def test_warns_when_flag_covers_no_data(tmp_path):
    obs = _obs()
    fwl = np.array([0.5, 1.0, 1.5, 2.0, 3.0])
    flags = np.array([3, 1, 1, 2, 4])  # 3 and 4 lie outside the data
    f = _write(tmp_path / "R.txt",
               np.column_stack((1000 * fwl, fwl, flags, np.zeros(5))))
    with pytest.warns(UserWarning, match=r"logf_flag value\(s\) \[3.0, 4.0\]"):
        inst = utils.Instrument(R_file=f, obspec=obs)
    assert set(np.unique(inst.logf_flag)) == {1.0, 2.0}


def test_nearest_indices():
    s = np.array([1.0, 2.0, 4.0])
    np.testing.assert_array_equal(
        utils.nearest_indices(s, np.array([0.0, 1.4, 1.6, 3.0, 3.1, 9.0])),
        [0, 0, 1, 1, 2, 2])
    np.testing.assert_array_equal(
        utils.nearest_indices(np.array([2.0]), np.array([1.0, 3.0])), [0, 0])
