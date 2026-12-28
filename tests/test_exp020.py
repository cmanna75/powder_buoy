"""Tests for the EXP-020 calculations, using small made-up inputs."""

import numpy as np
import pandas as pd
import pytest
from scipy.special import logit

from src.exp020 import data as d
from src.exp020 import model as m

BLOCK = """ SBDU1   NBM V4.1 NBP GUIDANCE    3/01/2024  0700 UTC
        SAT 02| SUN 03| MON 04
 UTC    00  12| 00  12| 00  12
 FHR    17  29| 41  53| 65  77
 Q24P1       0|     83|     12
 Q24P2       0|    103|     25
 Q24P5       4|    128|     46
 Q24P7      23|    169|    -99
 Q24P9      48|    213|    110
"""


def test_window_sum_splits_a_step_at_the_edge():
    """A constant 1 mm/h rate gives length millimetres in any window."""
    hours = np.array([0, 3, 6, 9, 12, 18, 24, 36.0])
    rate = np.full((1, len(hours)), 1 / 3600)
    rate[0, 0] = np.nan
    out = d.window_sum(hours, rate, [8, 11, 30], 10)
    assert out[0, :2] == pytest.approx([10 / 25.4] * 2)
    assert np.isnan(out[0, 2])


def test_window_sum_places_rain_in_the_right_window():
    """Rain between 24 h and 27 h counts only in the window holding it."""
    hours = np.arange(0, 60, 3.0)
    rate = np.where(hours == 27, 25.4 / (3 * 3600), 0.0)[None]
    assert d.window_sum(hours, rate, [0, 24, 27], 24)[0] == pytest.approx([0, 1, 0])


def test_nbp_columns_follow_forecast_hours():
    """Lead 1 is the 24 h ending 12 UTC two days after the 07 UTC run."""
    out = d.parse_nbp(BLOCK, [1, 2, 3], "Q24")
    assert out[0].tolist() == [83, 103, 128, 169, 213]
    assert np.isnan(out[1, 3]) and out[1, 4] == 110
    assert np.isnan(out[2]).all()


def test_fit_recovers_known_coefficients():
    """The censored fit recovers the values that made the data."""
    rng = np.random.default_rng(1)
    x, v = rng.normal(size=(2, 6000))
    loc, scale = 0.4 + 0.3 * x, np.exp(-1.5 + 0.2 * v)
    y = np.maximum(loc + scale * logit(rng.uniform(size=6000)), 0) ** 2
    y = np.round(y, 1)
    zero = np.zeros(6000)
    beta, gamma = m.fit(y, zero, zero, x[:, None], v, 1e-6)
    assert beta == pytest.approx([0.4, 0.3], abs=0.02)
    assert gamma == pytest.approx([-1.5, 0.2], abs=0.05)


def test_penalty_returns_climatology():
    """A very large penalty leaves the climatological offsets unchanged."""
    y = np.array([0, 0.1, 0.5, 1.0])
    zero = np.zeros(4)
    beta, gamma = m.fit(y, zero, zero, y[:, None], y, 1e9)
    assert np.abs([*beta, *gamma]).max() < 1e-6


def test_crps_forms_agree():
    """The quantile CRPS matches the ensemble CRPS for the same distribution."""
    levels = (np.arange(4000) + 0.5) / 4000
    loc, scale = np.array([0.5]), np.array([-1.5])
    members = m.quantiles(loc, scale, levels)
    exact = m.ensemble_crps(members, [0.8])[0]
    assert m.crps(m.quantiles(loc, scale), [0.8])[0] == pytest.approx(exact, rel=0.03)


def test_exceedance_matches_quantiles():
    """P(total >= the 70% quantile) is 30%."""
    loc, scale = np.array([0.5]), np.array([-1.5])
    amount = m.quantiles(loc, scale, np.array([0.7]))[0, 0]
    assert m.exceed(loc, scale, amount)[0] == pytest.approx(0.3)


def test_bootstrap_is_centred_and_ignores_missing():
    """Resampled means centre on the sample mean; missing cases drop out."""
    dates = pd.date_range("2023-11-01", periods=140)
    diff = np.random.default_rng(0).normal(0.5, 1, 140)
    diff[5] = np.nan
    mean, draws = m.block_bootstrap(diff, dates, np.full(140, 2024), draws=4000)
    assert mean[0] == pytest.approx(np.nanmean(diff))
    assert draws.mean() == pytest.approx(mean[0], abs=0.02)
