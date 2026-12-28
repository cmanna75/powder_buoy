"""EXP-020 entry point: ``develop``, then ``confirm``.

Implements MET-020 to MET-022. ``develop`` scores winters 2021-2023 only and
freezes its choices with code, design and input hashes. ``confirm`` refuses to
run if any of them changed.
"""

import argparse
import hashlib
import json
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd

from ..exp002 import data as old
from . import data as d
from . import model as m

DEV, TEST = (2021, 2022, 2023), (2024, 2025, 2026, 2027)
LEADS = np.arange(1, 21)
IFS_MAX, PHYS_MAX = 12, 6
PENALTIES = (1, 10, 100, 1000)
EVENT, BIG = 0.25, 1.0
BANDS = {"1-5": (1, 5), "6-12": (6, 12), "13-20": (13, 20)}
FROZEN = d.OUT / "frozen.json"
DESIGN = Path("research/experiments/EXP-020-design.md")
NET = ("46001", "46005", "46050", "46059")


def signatures():
    """Hash the design, code and raw inputs."""
    files = [DESIGN, *sorted(Path("src/exp020").glob("*.py"))]
    files += sorted(Path("src/exp002").glob("*.py")) + sorted(d.RAW.glob("*"))
    files += [
        folder / f"noaa_{s}{tail}.csv"
        for s in old.STATIONS
        for folder, tail in ((old.RAW_OLD, "_pre2007"), (old.RAW_NEW, ""))
        if (folder / f"noaa_{s}{tail}.csv").exists()
    ]
    return {str(f): hashlib.sha256(f.read_bytes()).hexdigest() for f in files}


class Table:
    """Observations, climatology and predictors for every issue date and lead."""

    def __init__(self, leads, length_days, shift, totals, climate_totals):
        self.dates = d.issue_dates()
        self.winters = old.winter_of(self.dates)
        self.leads = leads
        self.y = totals
        starts, hours = 24 * leads + shift, 24 * length_days
        self.members, self.x, self.v = {}, {}, {}
        for name in ("gefs", "ifs"):
            inits, step, rate = d.read_ensemble(name, "precipitation_surface")
            full = np.full((len(self.dates), rate.shape[1], len(leads)), np.nan)
            row = self.dates.get_indexer(inits)
            full[row] = d.window_sum(step, rate, starts, hours)
            self.add(name, full)
        for var in ("precipitable_water_atmosphere", "wind_u_100m"):
            inits, step, value = d.read_ensemble("gefs", var)
            full = np.full((len(self.dates), len(leads)), np.nan)
            mean = value.mean(axis=1)
            full[self.dates.get_indexer(inits)] = d.window_mean(
                step, mean, starts, hours
            )
            self.x[var] = full
        # Climatology uses target days whose winters end by 2020 (MET-020).
        base = climate_totals.dropna()
        season = base.index.month.isin([11, 12, 1, 2, 3, 4])
        base = base[season & (old.winter_of(base.index) <= 2020)]
        self.climate = m.fit_climatology(base.to_numpy(), base.index)
        self.loc0, self.scale0 = self.offsets(self.dates)

    def add(self, name, members):
        """Store an ensemble with its location and spread predictors."""
        self.members[name] = members
        self.x[name] = np.sqrt(members.mean(axis=1))
        self.v[name] = np.log(np.sqrt(members).std(axis=1) + 0.05)

    def offsets(self, dates):
        """Return climatological location and log scale, (date, lead)."""
        basis = [m.harmonics(dates + pd.Timedelta(days=int(k))) for k in self.leads]
        return tuple(np.column_stack([b @ c for b in basis]) for c in self.climate)

    def predict(self, k, names, spread_names, penalty, train, test):
        """Calibrate one lead on ``train`` and return (loc, log scale) on ``test``.

        Rows with a missing predictor are returned as missing.
        """
        j = int(np.flatnonzero(self.leads == k)[0])
        x = np.column_stack([self.x[n][:, j] for n in names])
        v = np.mean([self.v[n][:, j] for n in spread_names], axis=0)
        z = np.column_stack([x, v])
        good = ~np.isnan(z).any(axis=1)
        use = train & good & ~np.isnan(self.y[:, j])
        mean, sd = z[use].mean(0), z[use].std(0)
        z = (z - mean) / np.where(sd > 0, sd, 1)
        beta, gamma = m.fit(
            self.y[use, j],
            self.loc0[use, j],
            self.scale0[use, j],
            z[use, :-1],
            z[use, -1],
            penalty,
        )
        loc = self.loc0[:, j] + beta[0] + z[:, :-1] @ beta[1:]
        scale = self.scale0[:, j] + gamma[0] + z[:, -1] * gamma[1]
        return np.where(good, loc, np.nan)[test], scale[test]


def two_day_table():
    """Return the primary table: 48-hour totals from 08 UTC."""
    inc = d.increments()
    dates = d.issue_dates()
    y = np.column_stack([old.window_total(inc, dates, int(k), 2) for k in LEADS])
    pair = (inc + inc.shift(-1)).round(2)
    return Table(LEADS, 2, d.SNOWBIRD_SHIFT, y, pair)


CONFIGS = {
    "gefs": (("gefs",), ("gefs",)),
    "ifs": (("ifs",), ("ifs",)),
    "both": (("gefs", "ifs"), ("gefs", "ifs")),
    "both_phys": (
        ("gefs", "ifs", "precipitable_water_atmosphere", "wind_u_100m"),
        ("gefs", "ifs"),
    ),
}


def config_for(k, choice):
    """Return the frozen (names, spread names, penalty) for one lead."""
    if k > IFS_MAX:
        return (*CONFIGS["gefs"], choice["gefs"])
    name = choice["short"] if k <= PHYS_MAX else choice["medium"]
    return (*CONFIGS[name], choice[name])


def develop():
    """Choose the predictors and penalties on 2021-2023, then freeze."""
    t = two_day_table()
    rows = []
    for name, (names, spreads) in CONFIGS.items():
        for lam in PENALTIES:
            for k in range(1, (PHYS_MAX if name == "both_phys" else IFS_MAX) + 1):
                j = k - 1
                for w in DEV:
                    train = np.isin(t.winters, [v for v in DEV if v != w])
                    test = t.winters == w
                    loc, scale = t.predict(k, names, spreads, lam, train, test)
                    y = t.y[test, j]
                    score = m.crps(m.quantiles(loc, scale), y)
                    zero = m.quantiles(t.loc0[test, j], t.scale0[test, j])
                    both = ~np.isnan(score) & ~np.isnan(t.x["ifs"][test, j])
                    both &= ~np.isnan(t.x["gefs"][test, j])
                    rows.append(
                        (
                            name,
                            lam,
                            k,
                            w,
                            score[both].mean(),
                            m.crps(zero, y)[both].mean(),
                        )
                    )
    grid = pd.DataFrame(
        rows, columns=["model", "penalty", "k", "winter", "crps", "clim"]
    )
    grid.to_csv(d.OUT / "dev_grid.csv", index=False)
    table = grid.groupby(["model", "penalty"]).crps.mean().unstack()
    choice = {n: int(table.loc[n].idxmin()) for n in CONFIGS}
    short = grid[grid.k <= PHYS_MAX].groupby(["model", "penalty"]).crps.mean()
    value = {n: short[n, choice[n]] for n in ("both", "both_phys")}
    full = {n: table.loc[n, choice[n]] for n in ("gefs", "ifs", "both")}
    choice["medium"] = min(full, key=full.get)
    choice["short"] = choice["medium"]
    if choice["medium"] == "both" and value["both_phys"] < value["both"]:
        choice["short"] = "both_phys"
    print(table.round(4), value, choice, sep="\n")
    skill = grid[grid.penalty == grid.model.map(choice)].groupby(["model", "k"])
    print((100 * (1 - skill.crps.mean() / skill.clim.mean())).unstack(0).round(1))
    frozen = {
        "choice": choice,
        "frozen_at": datetime.now(UTC).isoformat(),
        "hashes": signatures(),
    }
    FROZEN.write_text(json.dumps(frozen, indent=2))


def buoy_table(names):
    """Return deseasonalized, standardized buoy features for 1990-2027."""
    dates = old.issue_dates(range(1990, 2028))
    tables = {s: old.daily_buoy(old.load_hourly(s)) for s in old.STATIONS}
    recent = tables["51101"].reindex(dates)
    early = tables["51001"].reindex(dates)
    first = old.winter_of(dates) < 2010
    columns = {}
    for lag in range(4 if names == "hawaii" else 1):
        shift = pd.Timedelta(days=lag)
        new = tables["51101"].H.reindex(dates - shift).to_numpy()
        past = tables["51001"].H.reindex(dates - shift).to_numpy()
        columns[f"H{lag}"] = np.where(first, past, new)
    columns["rise"] = np.where(first, early.rise, recent.rise)
    if names == "network":
        for s in NET:
            columns[f"{s}_H"] = tables[s].H.reindex(dates).to_numpy()
            columns[f"{s}_rise"] = tables[s].rise.reindex(dates).to_numpy()
    x = np.column_stack(list(columns.values())).astype(float)
    basis, past = m.harmonics(dates), old.winter_of(dates) <= 2020
    for c in range(x.shape[1]):
        ok = past & ~np.isnan(x[:, c])
        coef = np.linalg.lstsq(basis[ok], x[ok, c], rcond=None)[0]
        x[:, c] = (x[:, c] - basis @ coef) / (x[ok, c] - basis[ok] @ coef).std()
    return dates, np.nan_to_num(x), ~np.isnan(columns["H0"].astype(float))


def add_buoy_index(t):
    """Attach the MET-021 indices, trained on 1990-2020, to a 48-hour table."""
    inc = d.increments()
    chosen = {}
    for name in ("hawaii", "network"):
        dates, x, _ = buoy_table(name)
        winters = old.winter_of(dates)
        row = dates.get_indexer(t.dates)
        out = np.empty((len(t.dates), len(t.leads)))
        for j, k in enumerate(t.leads):
            y = np.sqrt(old.window_total(inc, dates, int(k), 2))
            use = (winters <= 2020) & ~np.isnan(y)
            basis = m.harmonics(dates)
            clim = basis @ np.linalg.lstsq(basis[use], y[use], rcond=None)[0]
            coef, lam = m.ridge_index(x[use], (y - clim)[use], winters[use])
            out[:, j] = x[row] @ coef
            chosen[f"{name}_{k}"] = lam
        t.x[name] = out
    return chosen


def walk(t, k, names, spreads, lam):
    """Predict each confirmation winter from all earlier winters."""
    loc = np.full(len(t.dates), np.nan)
    scale = np.full(len(t.dates), np.nan)
    for w in TEST:
        here = t.winters == w
        loc[here], scale[here] = t.predict(k, names, spreads, lam, t.winters < w, here)
    return loc, scale


def confirm():
    """Run the walk-forward confirmation and save one row per case."""
    frozen = json.loads(FROZEN.read_text())
    if frozen["hashes"] != signatures():
        raise SystemExit("Code, design or inputs changed since the freeze.")
    choice = frozen["choice"]
    t = two_day_table()
    penalties = add_buoy_index(t)
    test = np.isin(t.winters, TEST)
    frames = []
    for j, k in enumerate(LEADS):
        names, spreads, lam = config_for(k, choice)
        runs = {
            "clim": (t.loc0[:, j], t.scale0[:, j]),
            "best": walk(t, k, names, spreads, lam),
            "best_hawaii": walk(t, k, (*names, "hawaii"), spreads, lam),
            "best_network": walk(t, k, (*names, "network"), spreads, lam),
            "gefs": walk(t, k, *CONFIGS["gefs"], choice["gefs"]),
        }
        if k <= IFS_MAX:
            runs["ifs"] = walk(t, k, *CONFIGS["ifs"], choice["ifs"])
        for index in ("hawaii", "network"):
            runs[f"{index}_only"] = (t.loc0[:, j] + t.x[index][:, j], t.scale0[:, j])
        y = t.y[:, j]
        row = pd.DataFrame({"date": t.dates, "winter": t.winters, "k": k, "y": y})
        for name, (loc, scale) in runs.items():
            row[f"p_{name}"] = m.exceed(loc, scale, EVENT)
            row[f"big_{name}"] = m.exceed(loc, scale, BIG)
            row[f"crps_{name}"] = m.crps(m.quantiles(loc, scale), y)
        for name in ("gefs", "ifs"):
            x = t.members[name][:, :, j]
            gone = np.isnan(x).any(axis=1)
            for tag, q in (("p", EVENT), ("big", BIG)):
                row[f"{tag}_raw_{name}"] = np.where(gone, np.nan, (x >= q).mean(axis=1))
            row[f"crps_raw_{name}"] = m.ensemble_crps(x, y)
            row[f"mean_{name}"] = x.mean(axis=1)
        frames.append(row)
    cases = pd.concat(frames, ignore_index=True)
    cases.to_parquet(d.OUT / "cases.parquet")
    blend_table(choice)
    summary = {"buoy_penalties": penalties, "completed": datetime.now(UTC).isoformat()}
    (d.OUT / "confirm_meta.json").write_text(json.dumps(summary, indent=2))
    print(cases[test[0] | cases.winter.isin(TEST)].groupby("k").y.count().to_dict())


def blend_table(choice):
    """Compare with NBM on 24-hour totals ending 12 UTC (HYP-022)."""
    leads = np.arange(1, 9)
    dates = d.issue_dates()
    t = Table(leads, 1, 12, d.noon_utc_totals(dates, leads), d.increments())
    q = d.nbm_quantiles(dates, leads)
    t.x["nbm"] = np.sqrt(q).mean(axis=2)
    t.v["nbm"] = np.log(np.sqrt(q[..., 4]) - np.sqrt(q[..., 0]) + 0.05)
    levels, frames = np.array(d.QUANTILES), []
    for j, k in enumerate(leads):
        names, spreads, lam = config_for(k, choice)
        runs = {
            "clim": (t.loc0[:, j], t.scale0[:, j]),
            "best": walk(t, k, names, spreads, lam),
            "nbm_cal": walk(t, k, ("nbm",), ("nbm",), lam),
            "best_nbm": walk(t, k, (*names, "nbm"), spreads, lam),
        }
        y = t.y[:, j]
        row = pd.DataFrame({"date": dates, "winter": t.winters, "k": k, "y": y})
        row["pin_nbm"] = m.pinball(q[:, j], y, levels)
        row["mae_nbm"] = np.abs(q[:, j, 2] - y)
        row["cover_nbm"] = np.where(
            np.isnan(row.pin_nbm), np.nan, (y >= q[:, j, 0]) & (y <= q[:, j, 4])
        )
        for name, (loc, scale) in runs.items():
            mine = m.quantiles(loc, scale, levels)
            row[f"pin_{name}"] = m.pinball(mine, y, levels)
            row[f"mae_{name}"] = np.abs(mine[:, 2] - y)
            inside = (y >= mine[:, 0]) & (y <= mine[:, 4])
            row[f"cover_{name}"] = np.where(np.isnan(loc), np.nan, inside)
        frames.append(row)
    pd.concat(frames, ignore_index=True).to_parquet(d.OUT / "nbm_cases.parquet")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=("develop", "confirm"))
    {"develop": develop, "confirm": confirm}[parser.parse_args().stage]()
