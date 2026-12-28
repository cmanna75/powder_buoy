"""Exploratory: explain differences between EXP-001 and EXP-002.

Written after both results were known. Reads EXP-002 forecast cases and applies
the EXP-001 pop rule and reserved winters to the EXP-002 association test.
"""

import numpy as np
import pandas as pd

from src.exp002 import data as d
from src.exp002 import forecast as fc
from src.exp002 import run

RESERVED = [2023, 2024, 2025, 2026]


def main():
    """Write the reconciliation tables."""
    cases = pd.read_parquet(d.OUT / "confirm_cases.parquet")
    rows = []
    for label, winters in (("2010-2026", run.TEST), ("2023-2026", RESERVED)):
        for lead in (0, 1, 2, 3, 20, 21, 22):
            sub = cases[(cases.lead == lead) & cases.winter.isin(winters)]
            for m in ("wave_light", "netfull", "netfull_light"):
                gain = (sub.p_clim - sub.y) ** 2 - (sub[f"p_{m}"] - sub.y) ** 2
                stats = fc.paired_summary(gain.to_numpy(), sub.winter.to_numpy())
                rows.append({"winters": label, "lead": lead, "model": m, **stats})
    fore = pd.DataFrame(rows)
    fore.to_csv(d.OUT / "reconcile_forecast.csv", index=False)
    print(fore.round(4).to_string())

    buoys, inc = run.load()
    codex = {}
    for s in ("51001", "51101"):
        h = d.load_hourly(s).wvht.resample("h").mean()
        med = h.shift(1).rolling(24, min_periods=18).median()
        med = med[med.index.hour == d.ISSUE_HOUR_UTC]
        codex[s] = pd.DataFrame({"rise": med.diff().to_numpy()}, med.index.normalize())
    rows = []
    for rule, table, thr in (
        ("EXP-002 rule", buoys, run.threshold_for(buoys["51001"])),
        ("EXP-001 rule", codex, 1.0005),
    ):
        for label, winters, station in (
            ("1990-2009", run.DEV, "51001"),
            ("2010-2022", list(range(2010, 2023)), "51101"),
            ("2023-2026", RESERVED, "51101"),
            ("2010-2026", run.TEST, "51101"),
        ):
            r = run.scan(table[station], inc, winters, thr)
            best = int(np.argmax(r["z"]))
            for lag in (12, 13, 14):
                rows.append(
                    {
                        "rule": rule,
                        "winters": label,
                        "lag": lag,
                        "rd": r["rd"][lag],
                        "p_point": r["p_point"][lag],
                        "n_pops": r["n_pops"][lag],
                        "best_lag": best,
                        "p_scan_best": r["p_scan"][best],
                    }
                )
    out = pd.DataFrame(rows)
    out.to_csv(d.OUT / "reconcile_association.csv", index=False)
    print(out.round(3).to_string())


if __name__ == "__main__":
    main()
