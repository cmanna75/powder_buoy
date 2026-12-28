"""Download the EXP-020 inputs: two ensembles, NBM bulletins and SNOTEL.

Each source is written once under ``data/exp020/raw`` and never overwritten.
Run ``python -m src.exp020.acquire gefs|ifs|nbm|snotel``.
"""

import json
import re
import sys
import warnings
from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd
import requests

RAW = Path("data/exp020/raw")
WINTERS = range(2021, 2028)
LAST = pd.Timestamp("2026-12-26")
LATS, LONS = [40.5, 40.75], [-111.75, -111.5]
STORES = {
    "gefs": (
        "dynamical-noaa-gefs",
        "noaa-gefs-forecast-35-day/v0.2.0.icechunk/",
        {
            "precipitation_surface": 24,
            "temperature_2m": 9,
            "precipitable_water_atmosphere": 9,
            "wind_u_100m": 9,
        },
    ),
    "ifs": (
        "dynamical-ecmwf-ifs-ens",
        "ecmwf-ifs-ens-forecast-15-day-0-25-degree/v0.1.0.icechunk/",
        {"precipitation_surface": 15, "temperature_2m": 15},
    ),
}
NBM = "https://noaa-nbm-grib2-pds.s3.amazonaws.com/blend.{d:%Y%m%d}/07/text/{f}.t07z"
AWDB = "https://wcc.sc.egov.usda.gov/awdbRestApi/services/v1/data"
STATION = "SBDU1"


def season(winter):
    """Return 1 November to 31 March of ``winter``, stopping at ``LAST``."""
    days = pd.date_range(f"{winter - 1}-11-01", f"{winter}-03-31")
    return days[days <= LAST]


def ensemble(name):
    """Save every member at the four grid points around Snowbird."""
    import icechunk
    import xarray as xr

    warnings.filterwarnings("ignore")
    bucket, prefix, variables = STORES[name]
    repo = icechunk.Repository.open(
        icechunk.s3_storage(
            bucket=bucket, prefix=prefix, region="us-west-2", anonymous=True
        )
    )
    session = repo.readonly_session("main")
    ds = xr.open_zarr(session.store, chunks=None, consolidated=False)
    # Integer positions avoid building pandas indexes inside worker threads.
    inits = ds.init_time.values
    leads = ds.lead_time.values / np.timedelta64(1, "h")
    lat = [int(np.flatnonzero(ds.latitude.values == v)[0]) for v in LATS]
    lon = [int(np.flatnonzero(ds.longitude.values == v)[0]) for v in LONS]
    if len(set(inits)) != len(inits):
        raise ValueError("duplicate initialization times")
    note = {
        "store": f"s3://{bucket}/{prefix}",
        "snapshot": session.snapshot_id,
        "retrieved": datetime.now(UTC).isoformat(),
    }
    (RAW / f"{name}_source.json").write_text(json.dumps(note, indent=2))

    def one(job):
        variable, max_days, month, days = job
        path = RAW / f"{name}_{variable}_{month}.npz"
        if path.exists():
            return
        rows = np.flatnonzero(np.isin(inits, days.values))
        steps = np.flatnonzero(leads <= max_days * 24)
        part = (
            ds[variable]
            .isel(init_time=rows, lead_time=steps, latitude=lat, longitude=lon)
            .transpose("init_time", "ensemble_member", "lead_time", ...)
            .load()
        )
        np.savez_compressed(
            path,
            values=part.values.astype("float32"),
            init=inits[rows].astype("datetime64[D]"),
            hours=leads[steps].astype("float32"),
        )

    jobs = []
    for variable, max_days in variables.items():
        for winter in WINTERS:
            days = season(winter)
            for month, group in days.to_series().groupby(days.to_period("M")):
                jobs.append((variable, max_days, month, pd.DatetimeIndex(group)))
    with ThreadPoolExecutor(6) as pool:
        for k, _ in enumerate(pool.map(one, jobs), 1):
            print(name, k, len(jobs), flush=True)


def station_block(session, url):
    """Find one station's text in an alphabetical bulletin by range requests."""
    size = int(session.head(url, timeout=20).headers.get("Content-Length", 0))
    if not size:
        return None
    header = re.compile(r"^ ?(\w+) +NBM ", re.M)
    low, high = 0, size
    step = 24_000
    while high - low > step:
        middle = (low + high) // 2
        text = session.get(
            url, headers={"Range": f"bytes={middle}-{middle + step - 1}"}, timeout=20
        ).text
        names = header.findall(text)
        if not names:
            return None
        if names[0] <= STATION <= names[-1]:
            low = max(0, middle - step)
            high = middle + 2 * step
            break
        if STATION < names[0]:
            high = middle + step
        else:
            low = middle
    text = session.get(
        url, headers={"Range": f"bytes={low}-{high + step}"}, timeout=20
    ).text
    found = re.search(rf"^ ?{STATION} +NBM .*?(?=^ ?\w+ +NBM |\Z)", text, re.M | re.S)
    return found.group(0) if found else None


def nbm():
    """Save the Snowbird block of the 07 UTC probabilistic and extended text.

    A rerun requests only the bulletins still missing. NOAA dropped the version
    number from the header in November 2026, so the match does not need it.
    """
    path = RAW / "nbm_sbdu1.json"
    saved = json.loads(path.read_text()) if path.exists() else {}
    session = requests.Session()
    session.mount("https://", requests.adapters.HTTPAdapter(pool_maxsize=24))
    days = [d for w in WINTERS for d in season(w)]

    def one(job):
        day, kind = job
        url = NBM.format(d=day, f=kind)
        for _ in range(3):
            try:
                return day, kind, station_block(session, url)
            except requests.RequestException:
                continue
        return day, kind, None

    kinds = ("blend_nbptx", "blend_nbetx")
    jobs = [(d, k) for d in days for k in kinds if not saved.get(f"{d:%Y-%m-%d} {k}")]
    with ThreadPoolExecutor(16) as pool:
        rows = list(pool.map(one, jobs))
    out = saved | {f"{d:%Y-%m-%d} {k}": text for d, k, text in rows}
    path.write_text(json.dumps(out, indent=1, sort_keys=True))
    print("nbm", len(out), "missing", sum(v is None for v in out.values()))


def snotel():
    """Save daily variables and hourly precipitation for station 766."""
    base = {"stationTriplets": "766:UT:SNTL", "returnFlags": "true"}
    daily = base | {
        "elements": "PREC,WTEQ,SNWD,TAVG,TMAX,TMIN",
        "duration": "DAILY",
        "beginDate": "1989-10-01",
        "endDate": "2026-12-27",
    }
    (RAW / "snotel_daily.json").write_text(
        requests.get(AWDB, params=daily, timeout=60).text
    )

    def one(winter):
        query = base | {
            "elements": "PREC",
            "duration": "HOURLY",
            "beginDate": f"{winter - 1}-10-31 00:00",
            "endDate": f"{winter}-04-30 23:00",
        }
        text = requests.get(AWDB, params=query, timeout=60).text
        (RAW / f"snotel_hourly_{winter}.json").write_text(text)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(one, WINTERS))
    print("snotel done")


if __name__ == "__main__":
    RAW.mkdir(parents=True, exist_ok=True)
    source = sys.argv[1]
    {"nbm": nbm, "snotel": snotel}.get(source, lambda: ensemble(source))()
