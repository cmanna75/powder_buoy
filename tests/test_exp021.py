"""Tests for the EXP-021 storm features and nested validation."""

import numpy as np
import pandas as pd
import pytest

from src.exp002 import data as old
from src.exp021 import features as f
from src.exp021 import run as r


def test_bearing_points_the_right_way():
    """Due east on the equator is 90 degrees; Hawaii to Utah is northeast."""
    assert f.bearing((0, 0), (0, 10)) == pytest.approx(90)
    assert 40 < f.bearing(f.SITES["hawaii"], f.SNOWBIRD) < 65


def test_storm_distance_recovers_a_known_storm():
    """Frequencies from a storm 5,000 km away give 5,000 km back."""
    start, distance = 0.0, 5e6
    hours = np.array([96, 120]) * 3600 - start
    freq = 9.81 * hours / (4 * np.pi * distance)
    slope = pd.Series([np.diff(freq)[0] / 86400])
    period = pd.Series([1 / freq[0]])
    assert f.storm_distance(slope, period)[0] == pytest.approx(5000, rel=1e-6)


def test_pressure_pattern_moves_east():
    """A pressure plane sliding east at 10 m/s gives that speed."""
    places = np.array(list(f.SITES.values()))
    centre = places.mean(axis=0)
    east = (places[:, 1] - centre[1]) * 111.2 * np.cos(np.radians(centre[0])) / 1000
    before = 1010 + 8 * east
    after = 1010 + 8 * (east - 10 * 86400 / 1e6)
    days = pd.DatetimeIndex(["2020-01-01"])
    make = [pd.DataFrame([v], days, list(f.SITES)) for v in (after, before)]
    out = f.pressure_motion(*make).iloc[0]
    assert out.grad_east == pytest.approx(8)
    assert out.speed == pytest.approx(10)
    assert out.speed_to_snowbird > 0


def test_nested_validation_finds_signal_and_refuses_noise():
    """A real signal is used; pure noise gives almost no fitted variation."""
    dates = old.issue_dates(range(2010, 2018))
    winters = old.winter_of(dates)
    rng = np.random.default_rng(3)
    x = rng.normal(size=(len(dates), 4))
    y = rng.normal(size=len(dates))
    names = ("climatology", "ridge_100")
    for signal, low, high in ((0.8, 0.25, 0.55), (0.0, -0.05, 0.02)):
        total = np.maximum(5 + signal * x[:, 0] + y, 0) ** 2
        runs = [
            r.one_winter(x, total, dates, winters, w, names) for w in np.unique(winters)
        ]
        skill = r.score(runs, winters)[0].set_index("model").skill_pct["auto"] / 100
        assert low < skill < high


def test_sign_flip_is_one_sided():
    """Uniform gains are significant and uniform losses are not."""
    assert r.sign_flip(np.ones(21)) < 1e-4
    assert r.sign_flip(-np.ones(21)) == pytest.approx(1)
