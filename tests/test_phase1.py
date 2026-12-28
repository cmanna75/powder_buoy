"""Regression tests for the Phase 1 timing and scientific calculations."""

import json

import numpy as np
import pandas as pd

from src.wasatch_wave_watch.dataset import (
    daily_features,
    load_snowbird,
    precipitation_increments,
    targets,
)
from src.wasatch_wave_watch.forecast import forecast_cases, score_forecasts
from src.wasatch_wave_watch.lag import (
    bootstrap_weights,
    lag_curve,
    pop_dates,
    storm_onsets,
)


def test_awdb_daily_label_closes_at_next_midnight(tmp_path):
    """Map each day to its closing time while retaining the reset on October 1."""
    metadata = [{"stationTriplet": "766:UT:SNTL", "dataTimeZone": -8}]
    observations = [
        {
            "stationTriplet": "766:UT:SNTL",
            "data": [
                {
                    "stationElement": {
                        "elementCode": "PREC",
                        "ordinal": 1,
                        "storedUnitCode": "in",
                        "dataPrecision": 2,
                    },
                    "values": [
                        {"date": day, "value": value, "qcFlag": "V"}
                        for day, value in zip(
                            ("2025-09-29", "2025-09-30", "2025-10-01", "2025-10-02"),
                            (45.5, 46.8, 0.1, 0.3),
                        )
                    ],
                }
            ],
        }
    ]
    (tmp_path / "snowbird_station.json").write_text(json.dumps(metadata))
    (tmp_path / "snowbird.json").write_text(json.dumps(observations))
    daily, _ = load_snowbird(tmp_path)
    september = daily.loc["2025-09-30"]
    assert september.interval_start_utc == pd.Timestamp("2025-09-30T08:00Z")
    assert september.interval_end_utc == pd.Timestamp("2025-10-01T08:00Z")
    assert september.precipitation_increment_inches == 1.3
    october = daily.loc["2025-10-01"]
    assert october.interval_end_utc == pd.Timestamp("2025-10-02T08:00Z")
    assert october.precipitation_interval_status == "water_year_reset"
    assert pd.isna(october.precipitation_increment_inches)


def test_precipitation_resets_gaps_and_corrections():
    """Exclude a reset, a gap and a correction without inventing dry days."""
    dates = pd.date_range("2020-09-29", periods=8)
    values = pd.Series([5.0, 5.14, 0.10, 0.29, np.nan, 0.7, 0.6, 0.6], index=dates)
    result = precipitation_increments(values, values.notna(), 2)
    assert result.precipitation_interval_status.tolist() == [
        "missing_previous",
        "valid",
        "water_year_reset",
        "valid",
        "missing_counter",
        "missing_previous",
        "negative_correction",
        "valid",
    ]
    np.testing.assert_allclose(
        result.precipitation_increment_inches,
        [np.nan, 0.14, np.nan, 0.19, np.nan, np.nan, np.nan, 0.0],
        equal_nan=True,
    )


def test_targets_start_after_issue_and_require_complete_intervals():
    """A same-day target starts after issuance and includes exactly the threshold."""
    dates = pd.date_range("2020-12-01T08:00:00Z", periods=5, freq="D")
    snow = pd.DataFrame(
        {
            "interval_end_utc": dates,
            "precipitation_increment_inches": [100.0, 0.10, 0.15, np.nan, 0.3],
        }
    )
    result = targets(snow, dates[:2], lead_days=0, days=2, inches=0.25)
    assert result.iloc[0]["amount_inches"] == 0.25
    assert result.iloc[0]["event"] == 1
    assert pd.isna(result.iloc[1]["event"])
    assert result.iloc[0].target_end_utc == dates[2]


def test_issue_cutoff_and_wave_pop_gap():
    """Ignore bins that have closed but are not yet available at issue."""
    hours = pd.date_range("2020-12-01T00:00:00Z", periods=80, freq="h")
    height = pd.DataFrame({"wave_height_m": np.arange(80, dtype=float)}, index=hours)
    features = daily_features(height, hours[[72]], delay_hours=2, minimum=24)
    assert features.iloc[0]["wave_median_m"] == 58.5
    assert features.iloc[0]["wave_height_change_m"] == 24.0
    pops = pop_dates(pd.Series([0.0, 0.0, 2.0, 2.5, 0.0, 2.0, 0.0, 0.0, 2.0]), 1, 2)
    assert pops.tolist() == [0, 0, 1, 0, 0, 0, 0, 0, 1]


def test_matched_risk_difference_and_blocks():
    """Use only same-winter controls and retain each winter's size in resampling."""
    dates = pd.date_range("2020-12-01", periods=6, freq="D", tz="UTC")
    events = pd.DataFrame({0: [1, 0, 1, 1, 1, 1]}, index=dates)
    pops = pd.Series([1, 0, 0, 1, 0, 0], index=dates)
    winters = np.array([2020, 2020, 2020, 2021, 2021, 2021])
    months = np.full(6, 12)
    settings = {
        "bootstrap_replicates": 40,
        "bootstrap_block_days": 2,
        "seed": 12,
        "control_buffer_days": 0,
        "minimum_matched_pops": 1,
    }
    result = lag_curve(events, pops, winters, months, settings)
    assert result.loc[0, "risk_difference"] == 0.25
    assert result.loc[0, "matched_controls"] == 4
    weights = bootstrap_weights(winters, 40, 2, 12)
    assert (weights[:, :3].sum(axis=1) == 3).all()
    assert (weights[:, 3:].sum(axis=1) == 3).all()


def test_onset_requires_known_dry_days():
    """A missing increment cannot establish an event separation."""
    result = storm_onsets(pd.Series([0.0, 0.0, 0.1, np.nan, 0.0, 0.5, 0.0, 0.0, 0.2]))
    assert result.eq(1).to_numpy().nonzero()[0].tolist() == [2, 8]
    assert pd.isna(result.iloc[5])


def test_forecast_excludes_labels_that_arrive_after_issue():
    """The training availability boundary gates both seasonal and buoy models."""
    issues = pd.date_range("2017-11-01T08:00:00Z", "2021-11-07T08:00:00Z", freq="D")
    labels = pd.DataFrame(
        {
            "event": np.arange(len(issues)) % 2,
            "target_end_utc": issues + pd.Timedelta(days=2),
        },
        index=issues,
    )
    # A prior-winter issue with a label unavailable at the later winter's first issue.
    labels.loc["2021-03-31T08:00:00Z", "target_end_utc"] = pd.Timestamp(
        "2021-11-01T08:00:00Z"
    )
    features = {
        "51101": pd.DataFrame(
            {"wave_height_change_m": np.sin(np.arange(len(issues)))}, index=issues
        )
    }
    selection = {
        "development_winters": [2018, 2019, 2020, 2021],
        "clock_offset_hours": -8,
    }
    settings = {
        "minimum_training_winters": 4,
        "pop_quantile": 0.9,
        "pop_episode_gap_days": 2,
        "verification_delay_hours": 24,
    }
    cases = forecast_cases(
        features, labels, selection, settings, 0, [2022], expanded=False
    )
    assert cases[["climatology", "51101"]].notna().all().all()
    assert (cases["last_training_target_available_utc"] < cases.index.min()).all()
    assert cases["last_training_issue_utc"].max() == pd.Timestamp(
        "2021-03-30T08:00:00Z"
    )


def test_skill_uses_identical_verified_dates():
    """Unpaired forecasts must not change the reference or candidate score."""
    cases = pd.DataFrame(
        {
            "event": [1, 0, 1],
            "winter": [2022] * 3,
            "climatology": [0.3, 0.3, 0.1],
            "51101": [0.7, 0.3, np.nan],
        }
    )
    result = score_forecasts(
        cases,
        {
            "bootstrap_replicates": 10,
            "bootstrap_block_days": 2,
            "seed": 3,
        },
    ).iloc[0]
    assert result["paired_cases"] == 2
    assert np.isclose(result["improvement"], 0.20)
