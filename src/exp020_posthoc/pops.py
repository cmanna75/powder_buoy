"""Ask whether storms beat the model forecast after a buoy pop (exploratory)."""

import numpy as np
import pandas as pd

from ..exp002 import data as old
from ..exp020 import data as d

THRESHOLD = 1.671  # metres, the MET-005 pop used in EXP-002


def main():
    """Compare observed-minus-forecast storm rates on pop and other days."""
    cases = pd.read_parquet(d.OUT / "cases.parquet")
    cases = cases[cases.winter >= 2024].dropna(subset=["y", "p_best"])
    rise = old.daily_buoy(old.load_hourly("51101")).rise
    days = pd.date_range("2020-10-01", d.issue_dates()[-1])
    _, onset = old.pops(rise.reindex(days), THRESHOLD)
    cases["pop"] = onset.reindex(cases.date).to_numpy()
    cases["miss"] = (cases.y >= 0.25) - cases.p_best
    rows = []
    for k, g in cases.groupby("k"):
        a, b = g[g["pop"]], g[~g["pop"]]
        gap = a.miss.mean() - b.miss.mean()
        se = np.sqrt(a.miss.var() / len(a) + b.miss.var() / len(b))
        rows.append((k, len(a), a.p_best.mean(), (a.y >= 0.25).mean(), gap, se))
    out = pd.DataFrame(
        rows, columns=["k", "pops", "forecast", "observed", "excess", "se"]
    )
    out.to_csv(d.OUT / "pop_residuals.csv", index=False)
    print(out.round(3).to_string())


if __name__ == "__main__":
    main()
