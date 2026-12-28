"""Secondary temperature and new-snow scores for EXP-020 (no pass claims)."""

import numpy as np
import pandas as pd

from ..exp002 import data as old
from . import data as d
from . import model as m
from .run import TEST


def ols(x, y, train):
    """Fit least squares on complete training rows and predict every row."""
    x = np.column_stack([np.ones(len(x)), x])
    ok = train & ~np.isnan(x).any(axis=1) & ~np.isnan(y)
    return x @ np.linalg.lstsq(x[ok], y[ok], rcond=None)[0]


def temperature():
    """Compare daily mean temperature forecasts in degrees Fahrenheit."""
    dates = d.issue_dates()
    winters = old.winter_of(dates)
    observed = d.daily("TAVG")
    observed = observed.where(observed.between(-40, 90))
    leads = np.arange(1, 13)
    models = {}
    for name in ("gefs", "ifs"):
        inits, hours, value = d.read_ensemble(name, "temperature_2m")
        full = np.full((len(dates), len(leads)), np.nan)
        full[dates.get_indexer(inits)] = d.window_mean(
            hours, value.mean(axis=1), 24 * leads + d.SNOWBIRD_SHIFT, 24
        )
        models[name] = full * 9 / 5 + 32
    past = observed[:"2020-04-30"].dropna()
    basis = np.linalg.lstsq(m.harmonics(past.index), past.to_numpy(), rcond=None)[0]
    rows = []
    for j, k in enumerate(leads):
        target = dates + pd.Timedelta(days=int(k))
        y = observed.reindex(target).to_numpy()
        clim = m.harmonics(target) @ basis
        x = np.column_stack([models["gefs"][:, j], models["ifs"][:, j]])
        names = [c for c in (0, 1) if not np.isnan(x[:, c]).all()]
        fitted = np.full(len(dates), np.nan)
        for w in TEST:
            here = winters == w
            fitted[here] = ols(np.column_stack([x[:, names], clim]), y, winters < w)[
                here
            ]
        out = pd.DataFrame(
            {
                "clim": clim,
                "raw_gefs": x[:, 0],
                "raw_ifs": x[:, 1],
                "calibrated": fitted,
            }
        )
        test = np.isin(winters, TEST)
        error = out.sub(y, axis=0)[test]
        rows.append({"k": k, **error.abs().mean(), "bias_ifs": error.raw_ifs.mean()})
    return pd.DataFrame(rows)


def new_snow():
    """Compare 24-hour new-snow forecasts in inches, using depth gain as truth.

    Depth gain understates fresh snow because the pack settles during a storm.
    Forecast snow is calibrated liquid times a ratio learned on past winters.
    """
    dates = d.issue_dates()
    winters = old.winter_of(dates)
    leads = np.arange(1, 6)
    depth = d.daily("SNWD")
    gain = depth.diff()
    gain = gain.where(gain.abs() <= 40).clip(lower=0)
    inc = d.increments()
    nbm = d.nbm_quantiles(dates, leads, "S24")[..., 2]
    liquid, warm = {}, {}
    for name in ("gefs", "ifs"):
        inits, hours, rate = d.read_ensemble(name, "precipitation_surface")
        starts = 24 * leads + d.SNOWBIRD_SHIFT
        full = np.full((len(dates), len(leads)), np.nan)
        full[dates.get_indexer(inits)] = d.window_sum(hours, rate, starts, 24).mean(1)
        liquid[name] = full
        inits, hours, value = d.read_ensemble(name, "temperature_2m")
        full = np.full((len(dates), len(leads)), np.nan)
        full[dates.get_indexer(inits)] = d.window_mean(
            hours, value.mean(axis=1), starts, 24
        )
        warm[name] = full
    rows = []
    for j, k in enumerate(leads):
        target = dates + pd.Timedelta(days=int(k))
        snow, rain = gain.reindex(target).to_numpy(), inc.reindex(target).to_numpy()
        q = (liquid["gefs"][:, j] + liquid["ifs"][:, j]) / 2
        t = (warm["gefs"][:, j] + warm["ifs"][:, j]) / 2
        out = {n: np.full(len(dates), np.nan) for n in ("fixed", "by_temp")}
        for w in TEST:
            train = (winters < w) & ~np.isnan(snow + rain + q + t)
            here = winters == w
            scale = rain[train].sum() / q[train].sum()
            fixed = snow[train].sum() / rain[train].sum()
            design = np.column_stack(
                [q * scale, q * scale * (t - np.nanmean(t[train]))]
            )
            coef = np.linalg.lstsq(design[train], snow[train], rcond=None)[0]
            out["fixed"][here] = (q * scale * fixed)[here]
            out["by_temp"][here] = np.maximum(design @ coef, 0)[here]
        table = pd.DataFrame({"none": 0.0, **out, "nbm": nbm[:, j]})
        ok = np.isin(winters, TEST) & ~np.isnan(snow) & table.notna().all(axis=1)
        error = table[ok].sub(snow[ok], axis=0).abs()
        heavy = snow[ok] >= 6
        rows.append(
            {"k": k, "n": int(ok.sum()), **error.mean()}
            | {f"{c}_6in": v for c, v in error[heavy].mean().items()}
            | {"n_6in": int(heavy.sum())}
        )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    a, b = temperature(), new_snow()
    a.to_csv(d.OUT / "temperature.csv", index=False)
    b.to_csv(d.OUT / "new_snow.csv", index=False)
    print(a.round(2).to_string(), b.round(2).to_string(), sep="\n\n")
