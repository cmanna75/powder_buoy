"""Build matched forecast and observation tables for EXP-020 (MET-020)."""

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pandera.pandas as pa
from pint import UnitRegistry

from ..exp002 import data as old

RAW = Path("data/exp020/raw")
OUT = Path("data/exp020")
WINTERS = range(2021, 2028)
MM_PER_IN = UnitRegistry()("1 inch").to("millimeter").magnitude
QUANTILES = (0.1, 0.25, 0.5, 0.75, 0.9)
AMOUNT = pa.SeriesSchema(float, pa.Check.in_range(0, 12), nullable=True)
SNOWBIRD_SHIFT = 8  # The station day ends at 08 UTC.


def read_ensemble(source, variable):
    """Return (init dates, lead hours, values[init, member, lead]).

    Values are averaged over the four surrounding grid points.
    """
    files = sorted(RAW.glob(f"{source}_{variable}_*.npz"))
    parts = [np.load(f) for f in files]
    values = np.concatenate([p["values"].mean(axis=(-1, -2)) for p in parts])
    inits = pd.DatetimeIndex(np.concatenate([p["init"] for p in parts]))
    order = np.argsort(inits)
    return inits[order], parts[0]["hours"], values[order]


def window_sum(hours, rate, starts, length):
    """Integrate a mean rate (mm/s) over windows of ``length`` hours, in inches.

    ``rate[..., j]`` is the mean over the step ending at ``hours[j]``. The
    running total is interpolated, so a step crossing a window edge is split in
    proportion to time. Example: 1 mm/h from 0 to 48 h gives 24 mm for 8-32 h.
    """
    step = np.diff(hours) * 3600
    total = np.zeros(rate.shape)
    total[..., 1:] = np.cumsum(rate[..., 1:] * step, axis=-1)

    def at(h):
        j = np.clip(np.searchsorted(hours, h, side="left"), 1, len(hours) - 1)
        w = (h - hours[j - 1]) / (hours[j] - hours[j - 1])
        return total[..., j - 1] * (1 - w) + total[..., j] * w

    starts = np.asarray(starts, float)
    out = np.full((*rate.shape[:-1], len(starts)), np.nan)
    ok = starts + length <= hours[-1]
    out[..., ok] = (at(starts[ok] + length) - at(starts[ok])) / MM_PER_IN
    return np.maximum(out, 0)


def window_mean(hours, values, starts, length):
    """Average instantaneous values over steps inside each window."""
    out = [
        values[..., (hours >= s) & (hours <= s + length)].mean(axis=-1)
        if s + length <= hours[-1]
        else np.full(values.shape[:-1], np.nan)
        for s in starts
    ]
    return np.stack(out, axis=-1)


def daily(element):
    """Return one daily SNOTEL variable indexed by its date label."""
    for series in json.loads((RAW / "snotel_daily.json").read_text())[0]["data"]:
        if series["stationElement"]["elementCode"] == element:
            rows = series["values"]
            dates = pd.to_datetime([r["date"] for r in rows])
            values = [r.get("value") for r in rows]
            return pd.Series(values, dates, dtype=float).asfreq("D")
    raise KeyError(element)


def increments():
    """Return daily liquid precipitation in inches (MET-001)."""
    return AMOUNT.validate(old.increments(daily("PREC")))


def noon_utc_totals(dates, leads):
    """Return 24-hour totals ending 12 UTC on D+k+1, from hourly readings.

    A fall larger than 0.15 in marks the reading missing; smaller falls are
    gauge noise and count as zero.
    """
    parts = []
    for winter in WINTERS:
        text = (RAW / f"snotel_hourly_{winter}.json").read_text()
        rows = json.loads(text)[0]["data"][0]["values"]
        parts.append(
            pd.Series(
                [r.get("value") for r in rows],
                pd.to_datetime([r["date"] for r in rows]) + pd.Timedelta(hours=8),
                dtype=float,
            )
        )
    hourly = pd.concat(parts)
    hourly = hourly[~hourly.index.duplicated()]
    out = []
    for k in leads:
        end = dates + pd.Timedelta(days=int(k) + 1, hours=12)
        start = end - pd.Timedelta(days=1)
        change = hourly.reindex(end).to_numpy() - hourly.reindex(start).to_numpy()
        out.append(np.where(change < -0.15, np.nan, np.maximum(change, 0)))
    return np.round(np.column_stack(out), 2)


def nbm_quantiles(dates, leads, field="Q24"):
    """Return NBM amounts in inches, shape (date, lead, quantile).

    NBP prints liquid (Q24) in hundredths of an inch and snow (S24) in tenths,
    for 24-hour periods ending at the 12 UTC column.
    """
    text = json.loads((RAW / "nbm_sbdu1.json").read_text())
    scale = {"Q24": 100, "S24": 10}[field]
    out = np.full((len(dates), len(leads), 5), np.nan)
    for i, date in enumerate(dates):
        block = text.get(f"{date:%Y-%m-%d} blend_nbptx")
        if block:
            out[i] = parse_nbp(block, leads, field) / scale
    return out


def parse_nbp(block, leads, field):
    """Read one bulletin by character column, keyed on its forecast hours."""
    lines = {m[1]: m[0] for m in re.finditer(r"^ (\w+) .*$", block, re.M)}
    # Column ends are found from the forecast-hour row, not from field order.
    ends = {int(m[0]): m.end() for m in re.finditer(r"\d+", lines["FHR"][5:])}
    out = np.full((len(leads), 5), np.nan)
    for j, k in enumerate(leads):
        hour = 24 * (int(k) + 1) + 5
        if hour not in ends:
            continue
        stop = ends[hour] + 5
        for q, name in enumerate(("P1", "P2", "P5", "P7", "P9")):
            row = lines.get(field + name)
            if row is None:
                continue
            found = re.search(r"(-?\d+)\s*$", row[:stop].replace("|", " "))
            if found and stop - found.end(1) <= 1:
                value = int(found[1])
                out[j, q] = value if value >= 0 else np.nan
    return out


def issue_dates():
    """Return every issue date in the 2021 to 2027 winters."""
    from .acquire import season

    days = [d for w in WINTERS for d in season(w)]
    return pd.DatetimeIndex(days)
