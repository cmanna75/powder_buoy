"""Load raw snapshots and build daily tables for EXP-002 (MET-001, MET-005)."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pandera.pandas as pa
from pint import UnitRegistry

RAW_OLD = Path("data/exp002/raw")
RAW_NEW = Path("data/phase1/raw/2026-12-27")
OUT = Path("data/exp002")
STATIONS = ("51001", "51101", "46001", "46005", "46050", "46059")
COLUMNS = {
    "WVHT (m)": "wvht",
    "DPD (s)": "dpd",
    "WSPD (m s-1)": "wspd",
    "BAR (hPa)": "bar",
}
ISSUE_HOUR_UTC = 8
_units = UnitRegistry()
EVENT_IN = 0.25
EVENT_MM = (EVENT_IN * _units.inch).to("millimeter").magnitude

DAILY_BUOY = pa.DataFrameSchema(
    {
        "H": pa.Column(float, pa.Check.in_range(0, 20), nullable=True),
        "rise": pa.Column(float, pa.Check.in_range(-20, 20), nullable=True),
        "bar": pa.Column(float, pa.Check.in_range(850, 1100), nullable=True),
    },
    strict=False,
)
INCREMENTS = pa.SeriesSchema(float, pa.Check.in_range(0, 12), nullable=True)


def increments(counter: pd.Series) -> pd.Series:
    """Difference a daily cumulative counter in inches (MET-001).

    A gap, a missing reading or a falling counter gives a missing increment.
    The label D covers D 08:00 UTC to D+1 08:00 UTC.
    """
    daily = counter.sort_index().asfreq("D")
    step = daily.diff().round(2)
    return step.where(step >= 0)


def load_snowbird() -> pd.Series:
    """Return Snowbird daily precipitation increments in inches of water."""
    rows = []
    for path in (RAW_OLD / "snowbird_pre2007.json", RAW_NEW / "snowbird.json"):
        for series in json.loads(path.read_text())[0]["data"]:
            if series["stationElement"]["elementCode"] == "PREC":
                rows += [(v["date"], v.get("value")) for v in series["values"]]
    frame = pd.DataFrame(rows, columns=["date", "value"]).astype({"value": float})
    counter = frame.set_index(pd.to_datetime(frame["date"]))["value"]
    return INCREMENTS.validate(increments(counter))


def load_hourly(station: str) -> pd.DataFrame:
    """Return hourly means of quality-screened observations, indexed by UTC."""
    parts = [
        pd.read_csv(p, usecols=["time (UTC)", *COLUMNS])
        for p in (
            RAW_OLD / f"noaa_{station}_pre2007.csv",
            RAW_NEW / f"noaa_{station}.csv",
        )
        if p.exists()
    ]
    obs = pd.concat(parts).rename(columns=COLUMNS)
    obs.index = pd.to_datetime(obs.pop("time (UTC)"), utc=True).dt.tz_localize(None)
    obs["wvht"] = obs.wvht.where((obs.wvht > 0) & (obs.wvht <= 20))
    obs["dpd"] = obs.dpd.where((obs.dpd > 0) & (obs.dpd <= 30))
    obs["wspd"] = obs.wspd.where(obs.wspd.between(0, 60))
    obs["bar"] = obs.bar.where(obs.bar.between(900, 1080))
    # Label each hour by its end so a row never holds a later observation.
    return obs.groupby(obs.index.ceil("h")).mean()


def daily_buoy(hourly: pd.DataFrame, delay_hours: int = 3) -> pd.DataFrame:
    """Summarize the 24 h ending ``delay_hours`` before each issue time (MET-005).

    The index is the issue date. H is in metres; rise is H minus the lowest H
    of the previous three days and needs at least two of them.
    """
    grid = hourly.reindex(
        pd.date_range(
            hourly.index.min().floor("D"), hourly.index.max().ceil("D"), freq="h"
        )
    )
    shifted = grid.shift(delay_hours)
    mean = shifted.rolling(24, min_periods=12).mean()
    day = mean[mean.index.hour == ISSUE_HOUR_UTC].copy()
    day.index = day.index.normalize()
    day = day.rename(columns={"wvht": "H"})
    prior = pd.concat([day.H.shift(k) for k in (1, 2, 3)], axis=1)
    day["rise"] = day.H - prior.min(axis=1).where(prior.notna().sum(axis=1) >= 2)
    day["dbar"] = day.bar.diff()
    return DAILY_BUOY.validate(day)


def pops(rise: pd.Series, threshold: float) -> tuple[pd.Series, pd.Series]:
    """Return (pop day, pop onset); an onset has no pop day in the prior 3 days."""
    hot = rise >= threshold
    recent = hot.astype(float).shift(1).rolling(3, min_periods=1).max().fillna(0) > 0
    return hot, hot & ~recent


def winter_of(dates: pd.DatetimeIndex) -> np.ndarray:
    """Name a winter by the year in which it ends."""
    return np.asarray(dates.year + (dates.month >= 7))


def issue_dates(winters) -> pd.DatetimeIndex:
    """Return 1 November to 31 March (no 29 February) for each winter."""
    days = [pd.date_range(f"{w - 1}-11-01", f"{w}-03-31") for w in winters]
    all_days = days[0].append(days[1:]) if len(days) > 1 else days[0]
    return all_days[~((all_days.month == 2) & (all_days.day == 29))]


def window_total(
    inc: pd.Series, dates: pd.DatetimeIndex, start: int, length: int
) -> np.ndarray:
    """Sum increments over ``length`` days from D+start; missing if any day is."""
    total = sum(
        inc.reindex(dates + pd.Timedelta(days=start + k)).to_numpy()
        for k in range(length)
    )
    return np.round(total, 2)
