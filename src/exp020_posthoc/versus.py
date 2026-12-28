"""Score EXP-003 and EXP-020 forecasts on identical days (exploratory).

Reads Codex's saved cases without changing them. Both studies use the same
48-hour windows at leads 1 to 3 in winters 2025 and 2026.
"""

import numpy as np
import pandas as pd

from ..exp020 import data as d
from ..exp020.evaluate import compare

THEIRS = "data/phase2/verification/forecast_cases.parquet"
NAMES = {
    "climatology": "codex_climatology",
    "gefs_raw": "codex_raw",
    "gefs_calibrated": "codex_calibrated",
    "weather_tree": "codex_boosted",
    "weather_west": "codex_west_buoys",
}


def main():
    """Print Brier scores and paired gains, averaged over leads 1 to 3."""
    theirs = pd.read_parquet(THEIRS).rename(columns=NAMES)
    theirs["date"] = theirs.issue_utc.dt.tz_localize(None).dt.normalize()
    theirs = theirs.rename(columns={"lead_days": "k"})
    mine = pd.read_parquet(d.OUT / "cases.parquet")
    both = mine.merge(
        theirs[["date", "k", "event", "amount_inches", *NAMES.values()]],
        on=["date", "k"],
    ).dropna(subset=["y", "event", "p_best"])
    if not np.allclose(both.y, both.amount_inches):
        raise ValueError("The two studies disagree on the observed totals")
    columns = {
        "p_clim": "claude_climatology",
        "p_raw_gefs": "claude_raw_gefs",
        "p_gefs": "claude_gefs",
        "p_best": "claude_blend",
        "p_best_network": "claude_blend_buoys",
    }
    both = both.rename(columns=columns)
    models = [*NAMES.values(), *columns.values()]
    for name in models:
        both[name] = (both[name] - both.event) ** 2
    rows = []
    for name in models:
        r = compare(both, "codex_calibrated", name, (1, 2, 3), True).iloc[0]
        rows.append((name, both[name].mean(), r.gain, r.low, r.high, int(r.n)))
    out = pd.DataFrame(
        rows, columns=["model", "brier", "gain_vs_codex", "low", "high", "days"]
    )
    out.to_csv(d.OUT / "versus_codex.csv", index=False)
    print(out.round(4).to_string())


if __name__ == "__main__":
    main()
