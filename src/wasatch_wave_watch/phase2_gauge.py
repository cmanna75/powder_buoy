"""Test MET-012 recent Snowbird gauge features on top of calibrated GEFS."""

import argparse
from pathlib import Path

import pandas as pd
from threadpoolctl import threadpool_limits

from .phase2 import WEST, _inputs, _model, _model_fields, _study_rows, score
from .sources import digest, read_json, write_json

GAUGE = ("gauge_recent_day_inches", "gauge_recent_three_days_inches")


def gauge_features(snow: pd.DataFrame, issues: pd.DatetimeIndex) -> pd.DataFrame:
    """Build the MET-012 inputs using counters closed at least 24 hours earlier."""
    increments = snow.set_index("interval_end_utc")["precipitation_increment_inches"]
    cutoff = issues - pd.Timedelta(days=1)
    return pd.DataFrame(
        {
            "gauge_recent_day_inches": increments.reindex(cutoff).set_axis(issues),
            "gauge_recent_three_days_inches": (
                increments.rolling(3, min_periods=3)
                .sum()
                .reindex(cutoff)
                .set_axis(issues)
            ),
            "gauge_latest_interval_end_utc": cutoff,
        },
        index=issues,
    )


def run(root: Path, processed: Path, settings: dict) -> None:
    """Evaluate two previously specified additions to the calibrated weather model."""
    cases = _study_rows(root, processed, settings)
    snow = pd.read_parquet(processed / "snowbird_daily.parquet")
    issues = pd.DatetimeIndex(cases.issue_utc.unique(), name="issue_utc")
    cases = cases.join(gauge_features(snow, issues), on="issue_utc")
    original = pd.read_parquet(root / "verification" / "forecast_cases.parquet")
    baseline = original[["issue_utc", "lead_days", "gefs_calibrated", "event"]].rename(
        columns={"event": "reference_event"}
    )
    model_fields = {
        "gefs_gauge": (*_inputs()["gefs_calibrated"], *GAUGE),
        "gefs_gauge_west": (
            *_inputs()["gefs_calibrated"],
            *GAUGE,
            *_model_fields(WEST),
        ),
    }
    comparisons = []
    for lead, group in cases.groupby("lead_days"):
        future = group.loc[group.winter.gt(settings["development_end"])].copy()
        available = (
            group.target_end_utc + pd.Timedelta(days=1) <= future.issue_utc.min()
        )
        history = group.loc[
            group.winter.le(settings["development_end"])
            & available
            & group.event.notna()
        ]
        expected_cases = len(future)
        future = future.merge(
            baseline, on=["issue_utc", "lead_days"], how="inner", validate="one_to_one"
        )
        matches = future.event.eq(future.reference_event) | (
            future.event.isna() & future.reference_event.isna()
        )
        if len(future) != expected_cases or not matches.all():
            raise ValueError(
                "Gauge comparison must use the same verifying cases as EXP-003"
            )
        for model, fields in model_fields.items():
            estimator = _model(False, settings["seed"]).fit(
                history[list(fields)], history.event
            )
            future[model] = estimator.predict_proba(future[list(fields)])[:, 1]
        comparisons.append(future)
    final = pd.concat(comparisons, ignore_index=True)
    output = root / "gauge"
    output.mkdir(exist_ok=True)
    final.to_parquet(output / "cases.parquet", index=False)
    refs = {"gefs_gauge": "gefs_calibrated", "gefs_gauge_west": "gefs_gauge"}
    score(final, settings, refs).to_csv(output / "skill.csv", index=False)
    write_json(
        output / "manifest.json",
        {
            "forecast_reference": digest(
                root / "verification" / "forecast_cases.parquet"
            ),
            "snowbird": digest(processed / "snowbird_daily.parquet"),
            "implementation": digest(Path(__file__)),
            "cases": digest(output / "cases.parquet"),
            "skill": digest(output / "skill.csv"),
        },
    )


def main() -> None:
    """Run the exploratory gauge feature study."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("data/phase2"))
    parser.add_argument(
        "--processed", type=Path, default=Path("data/phase1_corrected/processed")
    )
    parser.add_argument("--config", type=Path, default=Path("configs/phase2.json"))
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        run(args.root, args.processed, read_json(args.config))


if __name__ == "__main__":
    main()
