"""Check which day an AWDB daily PREC label covers, using hourly readings."""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.exp002 import data as d

RAW = d.OUT / "raw_daylabel"


def series(path: Path) -> pd.Series:
    """Read the PREC series from an AWDB response."""
    data = json.loads(path.read_text())[0]["data"]
    values = next(e for e in data if e["stationElement"]["elementCode"] == "PREC")[
        "values"
    ]
    return pd.Series(
        {pd.Timestamp(v["date"]): v.get("value") for v in values}, dtype=float
    )


def main():
    """Compare each daily value with hourly readings 0 h and 24 h after its label."""
    snapshot, rows = series(d.RAW_NEW / "snowbird.json"), []
    for year in (2012, 2020, 2025):
        hourly = series(RAW / f"h{year}.json")
        for hours in (0, 24):
            at = hourly.reindex(snapshot.index + pd.Timedelta(hours=hours)).to_numpy()
            ok = np.isfinite(at)
            error = np.abs(at[ok] - snapshot.to_numpy()[ok]).mean()
            rows.append((year, hours, ok.sum(), round(error, 3)))
    out = pd.DataFrame(
        rows, columns=["winter", "hours_after_label", "days", "mean_abs_error_in"]
    )
    out.to_csv(d.OUT / "daylabel_check.csv", index=False)
    print(out.to_string())


if __name__ == "__main__":
    main()
