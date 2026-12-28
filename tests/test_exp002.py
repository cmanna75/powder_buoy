"""Checks for the EXP-002 study, including planted-signal recovery."""

import numpy as np
import pandas as pd

from src.exp002 import association as assoc
from src.exp002 import data as d
from src.exp002 import forecast as fc


def test_increment_example_reset_and_gap():
    """The protocol example works; resets and gaps are missing, zeros are kept."""
    idx = pd.to_datetime(
        [
            "2020-01-01",
            "2020-01-02",
            "2020-01-03",
            "2020-01-04",
            "2020-01-06",
            "2020-01-07",
        ]
    )
    inc = d.increments(pd.Series([12.10, 12.24, 12.43, 12.43, 12.9, 0.1], idx))
    assert inc.iloc[1:4].tolist() == [0.14, 0.19, 0.0]
    assert inc.iloc[4:].isna().all()
    assert d.window_total(inc, idx[:1], 1, 2)[0] == 0.33


def test_late_observation_cannot_enter_a_feature():
    """Changing data newer than the cutoff leaves the issue-time value alone."""
    idx = pd.date_range("2020-01-01", periods=24 * 8, freq="h")
    hourly = pd.DataFrame({"wvht": 2.0, "dpd": 10.0, "wspd": 5.0, "bar": 1010.0}, idx)
    changed = hourly.copy()
    changed.loc["2020-01-06 06:00":, "wvht"] = 9.0
    a, b = d.daily_buoy(hourly), d.daily_buoy(changed)
    assert a.H["2020-01-06"] == b.H["2020-01-06"] == 2.0
    assert b.H["2020-01-07"] > 8


def test_pop_episode_merging():
    """Sustained crossings make a single onset."""
    rise = pd.Series([0, 2, 2, 0, 0, 2, 0, 0, 0, 0, 2.0])
    _, onset = d.pops(rise, 1.0)
    assert np.flatnonzero(onset).tolist() == [1, 10]


def _planted(effect, seed, winters=17):
    rng = np.random.default_rng(seed)
    hot = rng.random((winters, 151)) < 0.06
    y = (rng.random((winters, 151, 31)) < 0.35).astype(float)
    y[..., 14] = np.where(hot, rng.random(hot.shape) < 0.35 + effect, y[..., 14])
    return assoc.shuffle_test(hot, hot, y, n_perm=500, seed=seed)


def test_planted_lag_is_found_and_null_is_calibrated():
    """A large planted effect is located; null p-values are not too small."""
    found = _planted(0.4, 1)
    assert found["z"].argmax() == 14 and found["p_scan"][14] < 0.01
    p = np.concatenate([_planted(0, s)["p_point"] for s in range(12)])
    assert 0.02 < (p < 0.05).mean() < 0.09


def test_ridge_uses_signal_and_ignores_missing():
    """Ridge recovers a slope and missing inputs fall back to climatology."""
    rng = np.random.default_rng(0)
    day = np.tile(np.arange(151), 10)
    x = rng.normal(size=(1510, 1))
    z, z_new = fc.standardize(x, day, np.array([[1.0], [np.nan]]), np.array([75, 75]))
    out = fc.ridge(z, 0.2 * x, z_new, 0.0)
    assert abs(out[0, 0] - 0.2) < 0.02 and out[1, 0] == 0


def test_holm():
    """Holm adjustment matches a hand calculation."""
    assert np.allclose(assoc.holm([0.01, 0.04, 0.03]), [0.03, 0.06, 0.06])
