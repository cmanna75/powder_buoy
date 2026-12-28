"""Audit MET-001 Snowbird daily labels against independent hourly counters."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .dataset import load_snowbird
from .sources import digest


def _hourly_counter(path: Path, offset_hours: float) -> pd.Series:
    (payload,) = json.loads(path.read_text())
    entry = next(
        series
        for series in payload["data"]
        if series["stationElement"]["elementCode"] == "PREC"
    )
    frame = pd.DataFrame(entry["values"])
    times = pd.to_datetime(frame["date"], format="mixed") - pd.Timedelta(
        hours=offset_hours
    )
    return pd.Series(
        frame["value"].to_numpy(dtype=float), index=pd.DatetimeIndex(times, tz="UTC")
    )


def audit(raw: Path, hourly: Path) -> pd.DataFrame:
    """Compare hours 0 and 24 and report water-year reset discrepancies separately."""
    daily, station = load_snowbird(raw)
    windows = []
    for path in sorted(hourly.glob("????-??-??.json")):
        counter = _hourly_counter(path, station["dataTimeZone"])
        for hours_early in (24, 0):
            times = daily["interval_end_utc"] - pd.Timedelta(hours=hours_early)
            comparison = pd.DataFrame(
                {
                    "daily": daily["PREC_value"],
                    "hourly": counter.reindex(times).to_numpy(),
                },
                index=daily.index,
            ).dropna()
            difference = comparison["daily"] - comparison["hourly"]
            reset_close = (comparison.index.month == 9) & (comparison.index.day == 30)
            for category in ("ordinary", "reset_boundary"):
                sample = difference[
                    reset_close if category == "reset_boundary" else ~reset_close
                ]
                windows.append(
                    {
                        "sample": path.stem,
                        "mapping": "corrected" if hours_early == 0 else "legacy",
                        "category": category,
                        "compared": len(sample),
                        "exact_matches": int(np.isclose(sample, 0, atol=1e-8).sum()),
                        "mean_absolute_error_in": sample.abs().mean(),
                        "hourly_sha256": digest(path),
                    }
                )
    result = pd.DataFrame(windows)
    correct = result.query("mapping == 'corrected' and category == 'ordinary'")
    if (
        correct["compared"].sum() == 0
        or not correct["compared"].eq(correct["exact_matches"]).all()
    ):
        raise ValueError(
            "Independent ordinary-day counters disagree with the corrected mapping"
        )
    return result


def main() -> None:
    """Audit against separately archived public hourly records."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--daily", type=Path, default=Path("data/phase1/raw/2026-12-27")
    )
    parser.add_argument("--hourly", type=Path, default=Path("data/phase2/clock_audit"))
    args = parser.parse_args()
    result = audit(args.daily, args.hourly)
    result.to_csv(args.hourly / "results.csv", index=False)
    print(result.drop(columns="hourly_sha256").to_string(index=False))


if __name__ == "__main__":
    main()
