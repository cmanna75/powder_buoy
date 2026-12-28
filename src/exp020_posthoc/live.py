"""Issue one dated Snowbird forecast with the frozen EXP-020 model.

Trains on every winter from 2021 and writes ``data/exp020/live/<date>.csv``.
An existing file is never replaced, so it can be scored later.
"""

import sys
import warnings

import numpy as np
import pandas as pd

from ..exp002 import data as old
from ..exp020 import acquire
from ..exp020 import data as d
from ..exp020 import model as m
from ..exp020 import run as r


def fetch(name, date):
    """Return 48-hour totals (member, lead) for one 00 UTC run."""
    import icechunk
    import xarray as xr

    warnings.filterwarnings("ignore")
    bucket, prefix, _ = acquire.STORES[name]
    repo = icechunk.Repository.open(
        icechunk.s3_storage(
            bucket=bucket, prefix=prefix, region="us-west-2", anonymous=True
        )
    )
    store = repo.readonly_session("main").store
    ds = xr.open_zarr(store, chunks=None, consolidated=False)
    part = (
        ds.precipitation_surface.sel(init_time=date)
        .sel(latitude=acquire.LATS, longitude=acquire.LONS)
        .sel(lead_time=slice(None, pd.Timedelta(days=24)))
        .transpose("ensemble_member", "lead_time", ...)
        .load()
    )
    hours = part.lead_time.values / np.timedelta64(1, "h")
    rate = part.values.mean(axis=(-1, -2))
    return d.window_sum(hours, rate, 24 * r.LEADS + d.SNOWBIRD_SHIFT, 48)


def main(date):
    """Write calibrated probabilities and amounts for each 48-hour window."""
    date = pd.Timestamp(date)
    path = d.OUT / "live" / f"{date:%Y-%m-%d}.csv"
    if path.exists():
        raise SystemExit(f"{path} already exists")
    t = r.two_day_table()
    choice = r.json.loads(r.FROZEN.read_text())["choice"]
    new = {n: fetch(n, date) for n in ("gefs", "ifs")}
    t.dates = t.dates.append(pd.DatetimeIndex([date]))
    t.winters = old.winter_of(t.dates)
    t.y = np.vstack([t.y, np.full(len(r.LEADS), np.nan)])
    for n, x in new.items():
        t.x[n] = np.vstack([t.x[n], np.sqrt(x.mean(axis=0))])
        t.v[n] = np.vstack([t.v[n], np.log(np.sqrt(x).std(axis=0) + 0.05)])
    t.loc0, t.scale0 = t.offsets(t.dates)
    last = np.arange(len(t.dates)) == len(t.dates) - 1
    rows = []
    for k in range(1, 15):
        names, spreads, lam = r.config_for(k, choice)
        loc, scale = t.predict(k, names, spreads, lam, ~last, last)
        q = m.quantiles(loc, scale, np.array([0.1, 0.5, 0.9]))[0]
        start = date + pd.Timedelta(days=k)
        rows.append(
            {
                "issued": f"{date:%Y-%m-%d}",
                "k": k,
                "first_day": f"{start:%Y-%m-%d}",
                "last_day": f"{start + pd.Timedelta(days=1):%Y-%m-%d}",
                "p_quarter_inch": m.exceed(loc, scale, 0.25)[0],
                "p_one_inch": m.exceed(loc, scale, 1.0)[0],
                "usual_p_quarter_inch": m.exceed(
                    t.loc0[-1:, k - 1], t.scale0[-1:, k - 1], 0.25
                )[0],
                "low10_in": q[0],
                "median_in": q[1],
                "high90_in": q[2],
            }
        )
    out = pd.DataFrame(rows).round(3)
    path.parent.mkdir(exist_ok=True)
    out.to_csv(path, index=False)
    print(out.to_string())


if __name__ == "__main__":
    main(sys.argv[1])
