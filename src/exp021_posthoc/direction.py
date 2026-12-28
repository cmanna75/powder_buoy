"""Test the storm-heading features one at a time (exploratory)."""

import numpy as np
import pandas as pd

from ..exp002 import data as old
from ..exp021 import features as f
from ..exp021.run import LONG, WINDOWS, anomalies, fit_predict, score, targets

GROUPS = {
    "wave power toward Snowbird": ["swell|along"],
    "swell direction, both parts": ["swell|along", "swell|across"],
    "swell period": ["swell|T|", "swell|Ta", "swell|long"],
    "storm speed toward Snowbird": ["motion|speed_to_snowbird"],
    "pressure map, all": ["motion|grad", "motion|p_change", "motion|speed"],
    "mainland wave heights": ["_H|", "_rise|"],
}


def main():
    """Write single-group skill and the strongest single-feature links."""
    table = pd.read_parquet(f.OUT / "features.parquet")
    dates, winters = table.index, old.winter_of(table.index)
    totals = targets(dates)
    rows = []
    for name, keys in GROUPS.items():
        x = np.nan_to_num(table[[c for c in table if any(k in c for k in keys)]])
        for window in WINDOWS:
            runs = []
            for held in np.unique(winters):
                train = winters != held
                y = anomalies(totals[window], dates, train)
                guess = fit_predict("ridge_1000", x[train], y[train], x[~train])
                runs.append(("ridge_1000", y[~train], {"ridge_1000": guess}))
            r = score(runs, winters)[0].iloc[1]
            rows.append({"features": name, "window": window, **r.drop("model")})
    out = pd.DataFrame(rows)
    out.to_csv(f.OUT / "direction.csv", index=False)
    print(out.pivot(index="features", columns="window", values="skill_pct").to_string())

    # Largest single correlation, against winters paired at random.
    buoy = [c for c in table if not c.startswith("climate")]
    x = np.nan_to_num(table[buoy]).reshape(21, 151, -1)
    x = (x - x.mean((0, 1))) / x.std((0, 1))
    rng = np.random.default_rng(1)
    everyone = np.ones(len(dates), bool)
    rows = []
    for window in LONG:
        y = np.nan_to_num(anomalies(totals[window], dates, everyone)).reshape(21, 151)
        y = (y - y.mean()) / y.std()
        real = np.einsum("wdf,wd->f", x, y) / y.size
        null = [
            np.abs(np.einsum("wdf,wd->f", x, y[rng.permutation(21)]) / y.size).max()
            for _ in range(2000)
        ]
        top = int(np.abs(real).argmax())
        p = (1 + np.sum(np.array(null) >= abs(real[top]))) / 2001
        rows.append((window, buoy[top], real[top], np.median(null), p))
    names = ["window", "feature", "corr", "typical_best_by_luck", "p"]
    scan = pd.DataFrame(rows, columns=names)
    scan.to_csv(f.OUT / "feature_scan.csv", index=False)
    print(scan.round(3).to_string())


if __name__ == "__main__":
    main()
