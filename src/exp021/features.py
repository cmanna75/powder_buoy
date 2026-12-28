"""Build buoy storm features and climate indices for EXP-021 (MET-023)."""

import re
from pathlib import Path

import numpy as np
import pandas as pd

from ..exp002 import data as old
from ..exp020 import model as m

OUT = Path("data/exp021")
WINTERS = list(range(2006, 2027))
SNOWBIRD = (40.57, -111.66)
SITES = {
    "hawaii": (24.4, -162.1),
    "46001": (56.3, -148.0),
    "46005": (46.1, -131.1),
    "46050": (44.7, -124.5),
    "46059": (38.1, -130.0),
}
COLUMNS = {
    "WVHT (m)": ("H", 0, 20),
    "DPD (s)": ("T", 0, 30),
    "APD (s)": ("Ta", 0, 30),
    "MWD (degrees_true)": ("dir", 0, 360),
    "WSPD (m s-1)": ("wind", 0, 60),
    "WD (degrees_true)": ("wdir", 0, 360),
    "BAR (hPa)": ("p", 900, 1080),
}
KM = 111.2  # kilometres per degree of latitude
GRAVITY = 9.81
CUTOFF_HOUR = 5
LAGS = (0, 1, 2, 4)


def bearing(start, end):
    """Return the initial great-circle bearing in degrees clockwise from north."""
    a, b = np.radians(start), np.radians(end)
    d = b[1] - a[1]
    y = np.sin(d) * np.cos(b[0])
    x = np.cos(a[0]) * np.sin(b[0]) - np.sin(a[0]) * np.cos(b[0]) * np.cos(d)
    return float(np.degrees(np.arctan2(y, x)) % 360)


def hourly(station):
    """Return hourly means with wave power split into directed parts.

    ``along`` and ``across`` are H squared times period, projected on and to the
    right of the bearing to Snowbird. Waves and wind are reported by the
    direction they come from, so 180 degrees is added.
    """
    parts = []
    for path in (
        old.RAW_OLD / f"noaa_{station}_pre2007.csv",
        old.RAW_NEW / f"noaa_{station}.csv",
    ):
        if path.exists():
            head = pd.read_csv(path, nrows=0).columns
            names = {c: v for c, v in COLUMNS.items() if c in head}
            table = pd.read_csv(path, usecols=["time (UTC)", *names], low_memory=False)
            parts.append(table)
    obs = pd.concat(parts)
    obs.index = pd.to_datetime(obs.pop("time (UTC)"), utc=True).dt.tz_localize(None)
    obs = obs[obs.index >= "1994-10-01"]
    for column, (name, low, high) in COLUMNS.items():
        value = pd.to_numeric(obs.pop(column), errors="coerce")
        obs[name] = value.where((value >= low) & (value <= high))
    obs["H"] = obs.H.where(obs.H > 0)
    obs["T"] = obs["T"].where(obs["T"] > 0)
    place = SITES["hawaii" if station.startswith("51") else station]
    line = bearing(place, SNOWBIRD)
    obs["power"] = obs.H**2 * obs["T"]
    turn = np.radians(obs["dir"] + 180 - line)
    obs["along"], obs["across"] = obs.power * np.cos(turn), obs.power * np.sin(turn)
    obs["long"] = obs.power.where(obs["T"] >= 14, 0).where(obs.power.notna())
    turn = np.radians(obs.wdir + 180 - line)
    obs["wind_along"] = obs.wind * np.cos(turn)
    obs["wind_across"] = obs.wind * np.sin(turn)
    obs["frequency"] = 1 / obs["T"]
    return obs.drop(columns=["dir", "wdir"]).groupby(obs.index.ceil("h")).mean()


def daily(table):
    """Return 24-hour means ending 05 UTC and the pressure over the last 6 h."""
    index = pd.date_range(table.index.min().floor("D"), table.index.max(), freq="h")
    grid = table.reindex(index)
    mean = grid.rolling(24, min_periods=12).mean()
    mean["p_now"] = grid.p.rolling(6, min_periods=2).mean()
    # Change in daily mean peak frequency, in hertz per second.
    mean["df"] = (mean.frequency - mean.frequency.shift(24)) / 86400
    day = mean[mean.index.hour == CUTOFF_HOUR].copy()
    day.index = day.index.normalize()
    prior = pd.concat([day.H.shift(k) for k in (1, 2, 3)], axis=1)
    day["rise"] = day.H - prior.min(axis=1).where(prior.notna().sum(axis=1) >= 2)
    return day


def storm_distance(slope, period):
    """Return the distance in kilometres to the storm that made a swell.

    Deep-water waves of frequency f travel at g/(4 pi f), so a swell from one
    storm rises in frequency at df/dt = g/(4 pi R). Example: a rise of 0.0135 Hz
    per day gives R near 5,000 km. Slopes outside 1,000 to 12,000 km, or
    periods under 12 s, are treated as unknown.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        r = GRAVITY / (4 * np.pi * slope) / 1000
    return r.where((slope > 0) & (period >= 12) & r.between(1000, 12000))


def pressure_motion(now, before):
    """Fit a plane to pressure at the buoys and derive pattern motion.

    ``now`` and ``before`` hold pressure by site, 24 h apart. Returns gradient
    (hPa per 1000 km, east and north), mean change (hPa per day), and pattern
    speed (m/s) overall and toward Snowbird. The pattern moves along the
    gradient at -(dp/dt) / |grad p|. At least three sites are required.
    """
    places = np.array([SITES[s] for s in now.columns])
    centre = places.mean(axis=0)
    north = (places[:, 0] - centre[0]) * KM / 1000
    east = (places[:, 1] - centre[1]) * KM * np.cos(np.radians(centre[0])) / 1000
    line = np.radians(bearing(tuple(centre), SNOWBIRD))
    out = np.full((len(now), 5), np.nan)
    a, b = now.to_numpy(), before.to_numpy()
    for i in range(len(now)):
        ok = ~np.isnan(a[i]) & ~np.isnan(b[i])
        if ok.sum() < 3:
            continue
        design = np.column_stack([np.ones(ok.sum()), east[ok], north[ok]])
        _, gx, gy = np.linalg.lstsq(design, a[i][ok], rcond=None)[0]
        change = (a[i][ok] - b[i][ok]).mean()
        size = max(np.hypot(gx, gy), 2.0)
        speed = np.clip(-change / size * 1e6 / 86400, -40, 40)
        toward = speed * (gx * np.sin(line) + gy * np.cos(line)) / size
        out[i] = gx, gy, change, speed, toward
    names = ["grad_east", "grad_north", "p_change", "speed", "speed_to_snowbird"]
    return pd.DataFrame(out, now.index, names)


def climate(dates):
    """Return MJO and Nino 3.4 values already published on each issue date."""
    text = (OUT / "raw" / "rmm.txt").read_text().splitlines()[2:]
    rows = [line.split()[:5] for line in text if line.strip()]
    rmm = pd.DataFrame(rows, columns=["y", "mo", "d", "rmm1", "rmm2"]).astype(float)
    parts = rmm[["y", "mo", "d"]].set_axis(["year", "month", "day"], axis=1)
    rmm.index = pd.to_datetime(parts)
    rmm = rmm[["rmm1", "rmm2"]].where(lambda v: v.abs() < 20)
    weeks = []
    pattern = re.compile(r"^\s*(\d{2}[A-Z]{3}\d{4})(.*)$", re.M)
    for date, rest in pattern.findall((OUT / "raw" / "nino_weekly.txt").read_text()):
        # Fixed pairs of SST and anomaly; Nino 3.4 is the third pair.
        values = re.findall(r"(\d+\.\d)\s*(-?\d+\.\d)", rest)
        weeks.append((pd.to_datetime(date, format="%d%b%Y"), float(values[2][1])))
    nino = pd.Series(dict(weeks)).asfreq("D").ffill(limit=6)
    out = rmm.reindex(dates - pd.Timedelta(days=2)).reset_index(drop=True)
    out["nino34"] = nino.reindex(dates - pd.Timedelta(days=11)).to_numpy()
    return out.set_index(dates)


def build():
    """Write one row of deseasonalized, scaled features per issue date."""
    from joblib import Parallel, delayed

    names = ["51001", "51101", "46001", "46005", "46050", "46059"]
    load = Parallel(6)(delayed(lambda s: daily(hourly(s)))(s) for s in names)
    table = dict(zip(names, load))
    everything = pd.date_range("2005-10-01", "2026-12-26")
    early = old.winter_of(everything) < 2010
    table = {s: t.reindex(everything) for s, t in table.items()}
    table["hawaii"] = pd.concat([table["51001"][early], table["51101"][~early]])
    sites = list(SITES)
    now = pd.concat([table[s].p_now for s in sites], axis=1, keys=sites)
    move = pressure_motion(now, now.shift(1))
    h = table["hawaii"].assign(distance=lambda t: storm_distance(t.df, t["T"]))
    base = {
        "basic": h[["H", "rise"]],
        "swell": h[
            ["T", "Ta", "power", "along", "across", "long", "df", "distance"]
            + ["wind_along", "wind_across", "p"]
        ],
        "motion": pd.concat(
            [move]
            + [table[s][["H", "rise", "T"]].add_prefix(f"{s}_") for s in sites[1:]],
            axis=1,
        ),
    }
    dates = old.issue_dates(WINTERS)
    columns = {}
    for group, frame in base.items():
        for name in frame:
            for lag in LAGS:
                past = dates - pd.Timedelta(days=lag)
                columns[f"{group}|{name}|{lag}"] = frame[name].reindex(past).to_numpy()
    out = pd.DataFrame(columns, dates)
    for name, values in climate(dates).items():
        out[f"climate|{name}|0"] = values.to_numpy()
    basis = m.harmonics(dates)
    for name in out:
        value = out[name].to_numpy(float)
        ok = ~np.isnan(value)
        coef = np.linalg.lstsq(basis[ok], value[ok], rcond=None)[0]
        value = value - basis @ coef
        out[name] = value / np.nanstd(value)
    out.to_parquet(OUT / "features.parquet")
    return out


SETS = {
    "basic": ("basic",),
    "swell": ("basic", "swell"),
    "motion": ("motion",),
    "buoys": ("basic", "swell", "motion"),
    "climate": ("climate",),
    "everything": ("basic", "swell", "motion", "climate"),
}


def select(table, name):
    """Return the columns of one feature set, with missing values at the mean."""
    keep = [c for c in table if c.split("|")[0] in SETS[name]]
    return np.nan_to_num(table[keep].to_numpy(float))


if __name__ == "__main__":
    result = build()
    print(result.shape)
    print(result.notna().mean().groupby(lambda c: c.rsplit("|", 1)[0]).mean().round(2))
