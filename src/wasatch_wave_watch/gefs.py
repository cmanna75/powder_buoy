"""Archive issue-time GEFS point extracts and build MET-009 forecast features."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import icechunk
import numpy as np
import pandas as pd
import requests
import xarray as xr

from .dataset import UNITS
from .sources import digest, read_json, write_json

COLLECTION = "https://stac.dynamical.org/noaa-gefs-forecast-35-day/collection.json"
FIELDS = {
    "precip_rate": ("precipitation_surface", "site"),
    "precipitable_water": ("precipitable_water_atmosphere", "site"),
    "eastward_wind": ("wind_u_100m", "site"),
    "pacific_height": ("geopotential_height_500hpa", "pacific"),
}


def winter_dates(winter: int) -> pd.DatetimeIndex:
    """List daily UTC initialization dates in the November–March season."""
    return pd.date_range(f"{winter - 1}-11-01", f"{winter}-03-31", freq="D")


def forecast_steps(settings: dict) -> pd.TimedeltaIndex:
    """Give all GEFS three-hour interval endpoints needed for the target windows."""
    needed = (
        settings["minimum_run_age_hours"]
        + 24 * max(settings["leads_days"])
        + settings["window_hours"]
    )
    return pd.timedelta_range(
        "3h", pd.Timedelta(hours=3 * ((needed + 2) // 3)), freq="3h"
    )


def _open(root: Path):
    metadata_path = root / "gefs_snapshot.json"
    if metadata_path.exists():
        metadata = read_json(metadata_path)
        store = icechunk.Repository.open(icechunk.http_storage(metadata["asset"]))
        return xr.open_zarr(
            store.readonly_session(snapshot_id=metadata["snapshot"]).store, chunks=None
        )
    response = requests.get(COLLECTION, timeout=(10, 30))
    response.raise_for_status()
    collection = response.json()
    asset = collection["assets"]["icechunk-https"]["href"]
    store = icechunk.Repository.open(icechunk.http_storage(asset))
    session = store.readonly_session("main")
    write_json(
        metadata_path,
        {"collection": COLLECTION, "asset": asset, "snapshot": session.snapshot_id},
    )
    return xr.open_zarr(session.store, chunks=None)


def acquire(root: Path, settings: dict, date: str | None = None) -> None:
    """Extract and retain the point values with original run and member labels."""
    root.mkdir(parents=True, exist_ok=True)
    dataset = _open(root)
    steps = forecast_steps(settings)
    cases = (
        {date: pd.DatetimeIndex([pd.Timestamp(date)])}
        if date
        else {
            str(winter): winter_dates(winter)
            for winter in range(settings["winter_start"], settings["final_winter"] + 1)
        }
    )
    for label, days in cases.items():
        path = root / f"gefs_{label}.parquet"
        receipt = root / f"gefs_{label}.json"
        request = {
            "site": settings["site"],
            "pacific": settings["pacific"],
            "fields": list(FIELDS),
            "last_lead_hours": steps[-1].total_seconds() / 3600,
            "snapshot": read_json(root / "gefs_snapshot.json")["snapshot"],
        }
        if (
            path.exists()
            and receipt.exists()
            and read_json(receipt) == request | {"sha256": digest(path)}
        ):
            continue
        runs = days + pd.Timedelta(hours=settings["initialization_hour_utc"])
        missing = runs.difference(pd.DatetimeIndex(dataset.init_time.values))
        if not missing.empty:
            raise ValueError(
                f"GEFS snapshot has no initialization coordinate for {missing[0]}"
            )

        def extract(item):
            name, (variable, point) = item
            latitude, longitude = settings[point]
            data = dataset[variable].sel(
                latitude=latitude, longitude=longitude, method="nearest"
            )
            values = (
                data.sel(
                    init_time=slice(runs[0], runs[-1]),
                    lead_time=slice(steps[0], steps[-1]),
                )
                .load()
                .to_series()
            )
            return values.rename(name)

        with ThreadPoolExecutor(max_workers=4) as pool:
            available = list(pool.map(extract, FIELDS.items()))
        frame = pd.concat(available, axis=1).sort_index()
        temporary = path.with_suffix(".pending.parquet")
        frame.to_parquet(temporary)
        temporary.replace(path)
        write_json(receipt, request | {"sha256": digest(path)})
        print(
            f"Archived GEFS {label}: {len(runs)} runs, {len(frame):,} member-times",
            flush=True,
        )


def overlap_seconds(
    leads_hours: np.ndarray, start_hours: float, hours: int
) -> np.ndarray:
    """Return seconds of each archived rate interval inside a target window."""
    ends = np.asarray(leads_hours, dtype=float)
    starts = np.r_[0.0, ends[:-1]]
    return 3600 * np.maximum(
        0, np.minimum(ends, start_hours + hours) - np.maximum(starts, start_hours)
    )


def window_features(raw: pd.DataFrame, settings: dict) -> pd.DataFrame:
    """Integrate each member over each MET-009 window and summarize the ensemble."""
    name = "precip_rate"
    leads = pd.TimedeltaIndex(
        raw.index.get_level_values("lead_time").unique()
    ).sort_values()
    lead_hours = leads.total_seconds().to_numpy() / 3600
    matrix = raw[name].unstack("lead_time").reindex(columns=leads)
    threshold_mm = (settings["threshold_inches"] * UNITS.inch).to("mm").magnitude
    results = []
    for lead in settings["leads_days"]:
        start = settings["minimum_run_age_hours"] + 24 * lead
        weights = overlap_seconds(lead_hours, start, settings["window_hours"])
        if not np.isclose(weights.sum(), settings["window_hours"] * 3600):
            raise ValueError(f"GEFS extract cannot cover lead {lead}")
        inside = weights > 0
        rates = matrix.loc[:, inside]
        # A complete member is required. Exclude invalid rates, retaining true zero.
        totals = (
            rates.where(rates.ge(0))
            .mul(weights[inside], axis=1)
            .sum(axis=1, min_count=int(inside.sum()))
        )
        grouped = totals.groupby(level="init_time")
        result = pd.DataFrame(
            {
                "members": grouped.count(),
                "gefs_mean_mm": grouped.mean(),
                "gefs_sd_mm": grouped.std(),
                "gefs_raw_probability": totals.ge(threshold_mm)
                .where(totals.notna())
                .groupby(level="init_time")
                .mean(),
            }
        )
        if result.empty:
            raise ValueError("GEFS extract has no forecast member data")
        for field in (field for field in FIELDS if field != name):
            atmospheric = (
                raw[field].unstack("lead_time").reindex(columns=leads).loc[:, inside]
            )
            average = atmospheric.mean(axis=1, skipna=False)
            result[field] = average.groupby(level="init_time").mean()
        result = result.assign(lead_days=lead).reset_index()
        result["init_time"] = pd.to_datetime(result["init_time"], utc=True)
        result["issue_utc"] = result["init_time"] + pd.Timedelta(
            hours=settings["minimum_run_age_hours"]
        )
        results.append(result)
    return pd.concat(results, ignore_index=True)


def main() -> None:
    """Archive GEFS runs for a study or a single issue date."""
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=Path("data/phase2/gefs"))
    cli.add_argument("--config", type=Path, default=Path("configs/phase2.json"))
    cli.add_argument("--date")
    args = cli.parse_args()
    acquire(args.root, read_json(args.config), args.date)


if __name__ == "__main__":
    main()
