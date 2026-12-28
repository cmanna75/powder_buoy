"""Planned test 5: do buoy predictions help GEFS and ECMWF past one week."""

import numpy as np
import pandas as pd

from ..exp002 import data as old
from ..exp020 import data as d20
from ..exp020 import model as m
from ..exp021 import features as f
from ..exp021.run import WINDOWS, anomalies, sign_flip, targets


def main():
    """Score leave-one-winter-out regressions over winters 2021-2026.

    Days 1-3 were added after the main results and are exploratory.
    """
    cases = pd.read_parquet(f.OUT / "real_cases.parquet")
    dates = d20.issue_dates()
    winters = old.winter_of(dates)
    keep = winters <= 2026
    totals = targets(dates)
    rows = []
    for window in ("1-3", "8-13", "14-20"):
        start, days = WINDOWS[window]
        columns = {}
        for name in ("gefs", "ifs"):
            inits, hours, rate = d20.read_ensemble(name, "precipitation_surface")
            amount = d20.window_sum(hours, rate, [24 * start + 8], 24 * days)[..., 0]
            value = np.full(len(dates), np.nan)
            value[dates.get_indexer(inits)] = np.sqrt(amount.mean(axis=1))
            if not np.isnan(value).all():
                columns[name] = value
        # Remove the models' own seasonal cycle as well as the gauge's.
        for source in ("buoys", "climate", "everything"):
            pick = cases[(cases.set == source) & (cases.window == window)]
            extra = pick.set_index("date").auto.reindex(dates).to_numpy()
            gains = {"models": [], "models_plus": []}
            for held in range(2021, 2027):
                train, here = keep & (winters != held), winters == held
                y = anomalies(totals[window], dates, train)
                x = np.column_stack([*columns.values(), m.harmonics(dates)])
                both = np.column_stack([x, extra])
                base = np.nanmean(y[here] ** 2)
                for name, z in (("models", x), ("models_plus", both)):
                    ok = train & ~np.isnan(y) & ~np.isnan(z).any(axis=1)
                    mean, sd = z[ok].mean(0), z[ok].std(0) + 1e-9
                    s = (z - mean) / sd
                    eye = 10 * np.eye(z.shape[1])
                    centre = y[ok].mean()
                    coef = np.linalg.solve(
                        s[ok].T @ s[ok] + eye, s[ok].T @ (y[ok] - centre)
                    )
                    error = np.nanmean((y[here] - centre - s[here] @ coef) ** 2)
                    gains[name].append(1 - error / base)
            a, b = (np.array(gains[n]) for n in ("models", "models_plus"))
            rows.append(
                {
                    "window": window,
                    "added": source,
                    "weather_skill_pct": 100 * a.mean(),
                    "weather_winters_better": int((a > 0).sum()),
                    "weather_p": sign_flip(a),
                    "with_added_pct": 100 * b.mean(),
                    "winters_better": int((b > a).sum()),
                    "p": sign_flip(b - a) if (b - a).any() else 1.0,
                }
            )
    out = pd.DataFrame(rows)
    out.to_csv(f.OUT / "versus_models.csv", index=False)
    print(out.round(3).to_string())


if __name__ == "__main__":
    main()
