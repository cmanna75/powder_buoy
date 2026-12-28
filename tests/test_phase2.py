"""Verify GEFS target-window integration and member completeness."""

import numpy as np
import pandas as pd

from src.wasatch_wave_watch.gefs import overlap_seconds, window_features
from src.wasatch_wave_watch.phase2_gauge import gauge_features


def test_gauge_features_use_the_24_hour_availability_lag():
    """An available recent gauge value excludes same-day and future inputs."""
    times = pd.date_range("2024-01-01T08:00Z", periods=5, freq="D")
    snow = pd.DataFrame(
        {
            "interval_end_utc": times,
            "precipitation_increment_inches": [0.1, 0.2, 0.3, 10.0, 20.0],
        }
    )
    issue = pd.DatetimeIndex(times[3:], name="issue_utc")
    aligned = gauge_features(snow, issue)
    assert aligned.iloc[0].gauge_latest_interval_end_utc == times[2]
    assert aligned.iloc[0].gauge_recent_day_inches == 0.3
    assert np.isclose(aligned.iloc[0].gauge_recent_three_days_inches, 0.6)


def test_window_weights_include_partial_intervals():
    """Use one hour of the first interval and two hours of the last at 08 UTC."""
    hours = np.arange(3, 58, 3)
    overlap = overlap_seconds(hours, start_hours=8, hours=48) / 3600
    assert overlap[hours == 6].item() == 0
    assert overlap[hours == 9].item() == 1
    assert overlap[hours == 54].item() == 3
    assert overlap[hours == 57].item() == 2
    assert overlap.sum() == 48


def test_probability_uses_only_complete_members_and_convert_inches():
    """Apply the 6.35 mm threshold to complete member totals over the same window."""
    times = pd.timedelta_range("3h", "57h", freq="3h")
    index = pd.MultiIndex.from_product(
        [[pd.Timestamp("2024-01-01")], [0, 1, 2], times],
        names=["init_time", "ensemble_member", "lead_time"],
    )
    rates = np.repeat([0.20, 0.08, 0.20], len(times)) / 3600
    rates[2 * len(times) + 2] = np.nan
    raw = pd.DataFrame(
        {
            "precip_rate": rates,
            "precipitable_water": 20.0,
            "eastward_wind": 4.0,
            "pacific_height": 5350.0,
        },
        index=index,
    )
    settings = {
        "leads_days": [0],
        "minimum_run_age_hours": 8,
        "window_hours": 48,
        "threshold_inches": 0.25,
    }
    forecast = window_features(raw, settings).iloc[0]
    assert forecast.members == 2
    assert forecast.gefs_raw_probability == 0.5
    assert np.isclose(forecast.gefs_mean_mm, (9.6 + 3.84) / 2)
    assert forecast.issue_utc == pd.Timestamp("2024-01-01T08:00Z")
