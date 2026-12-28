"""Build and audit the Phase 1 observation and forecast-case tables."""

import json
from datetime import timedelta, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pandera.pandas as pa
from pint import UnitRegistry

NOAA_NAMES = {
    "WVHT": "wave_height_m",
    "DPD": "dominant_period_s",
    "APD": "average_period_s",
    "MWD": "wave_direction_deg",
    "WD": "wind_direction_deg",
    "WSPD": "wind_speed_m_s",
    "BAR": "pressure_hpa",
    "PTDY": "pressure_tendency_hpa",
    "ATMP": "air_temperature_c",
    "DEWP": "dew_point_c",
    "WTMP": "sea_temperature_c",
}
AXDS_NAMES = {
    "sea_surface_swell_wave_significant_height": "swell_height_m",
    "sea_surface_swell_wave_period": "swell_period_s",
    "sea_surface_swell_wave_from_direction": "swell_direction_deg",
    "sea_surface_wind_wave_significant_height": "wind_wave_height_m",
    "sea_surface_wind_wave_period": "wind_wave_period_s",
}
UNITS = UnitRegistry()
ACCEPTED_AWDB_FLAGS = {"V", "E"}
SNOW_SCHEMA = pa.DataFrameSchema(
    {"precipitation_increment_inches": pa.Column(float, pa.Check.ge(0), nullable=True)}
)
WAVE_SCHEMA = pa.DataFrameSchema(
    {"wave_height_m": pa.Column(float, pa.Check.ge(0), nullable=True)}
)


def station_dates(times: pd.DatetimeIndex, offset_hours: float) -> pd.DatetimeIndex:
    """Return station-local calendar dates from UTC instants."""
    return times.tz_convert(timezone(timedelta(hours=offset_hours))).tz_localize(None)


def winter_year(dates: pd.DatetimeIndex) -> np.ndarray:
    """Label winters by the year containing January."""
    return dates.year.to_numpy() + (dates.month >= 10).astype(int)


def precipitation_increments(
    counters: pd.Series, valid: pd.Series, precision: int
) -> pd.DataFrame:
    """Derive MET-001 interval amounts on a complete station calendar."""
    previous_valid = valid.shift(fill_value=False)
    reset = (counters.index.month == 10) & (counters.index.day == 1)
    difference = counters.diff().round(precision)
    stated = np.select(
        [~valid & counters.isna(), ~valid, reset, ~previous_valid, difference.lt(0)],
        [
            "missing_counter",
            "quality_flag",
            "water_year_reset",
            "missing_previous",
            "negative_correction",
        ],
        default="valid",
    )
    return pd.DataFrame(
        {
            "precipitation_increment_inches": difference.where(stated == "valid"),
            "precipitation_interval_status": stated,
        },
        index=counters.index,
    )


def load_snowbird(raw: Path) -> tuple[pd.DataFrame, dict]:
    """Load daily source counters, retaining source and original quality information."""
    (metadata,) = json.loads((raw / "snowbird_station.json").read_text())
    (record,) = json.loads((raw / "snowbird.json").read_text())
    if record["stationTriplet"] != metadata["stationTriplet"]:
        raise ValueError("Mismatch between Snowbird observations and metadata")
    series = {
        item["stationElement"]["elementCode"]: item
        for item in record["data"]
        if item["stationElement"]["ordinal"] == 1
    }
    precision = series["PREC"]["stationElement"]["dataPrecision"]
    if series["PREC"]["stationElement"]["storedUnitCode"] != "in":
        raise ValueError("Expected the USDA water-year counter in inches")
    daily = pd.concat(
        {
            element: pd.DataFrame(item["values"]).set_index("date")
            for element, item in series.items()
            if item["values"]
        },
        axis=1,
    )
    daily.columns = [f"{element}_{field}" for element, field in daily.columns]
    daily.index = pd.DatetimeIndex(pd.to_datetime(daily.index), name="station_date")
    daily = daily.sort_index().asfreq("D")
    quality = daily["PREC_qcFlag"].isin(ACCEPTED_AWDB_FLAGS)
    valid = quality & np.isfinite(daily["PREC_value"]) & daily["PREC_value"].ge(0)
    increments = precipitation_increments(daily["PREC_value"], valid, precision)
    daily = daily.join(increments)
    offset = timezone(timedelta(hours=metadata["dataTimeZone"]))
    # The AWDB label names the accumulation day. The daily PREC counter
    # corresponds to the next station midnight outside the water-year reset.
    daily["interval_end_utc"] = (
        (daily.index + pd.Timedelta(days=1)).tz_localize(offset).tz_convert("UTC")
    )
    daily["interval_start_utc"] = daily["interval_end_utc"] - pd.Timedelta(days=1)
    daily["winter"] = winter_year(daily.index)
    return SNOW_SCHEMA.validate(daily), metadata


def _read_buoy(path: Path, columns: dict) -> pd.DataFrame:
    source = pd.read_csv(path, low_memory=False)
    source.columns = source.columns.str.split(" ", n=1).str[0]
    time = pd.to_datetime(
        source.pop("time"), utc=True, errors="raise", format="ISO8601"
    )
    values = (
        source[list(columns)]
        .rename(columns=columns)
        .apply(pd.to_numeric, errors="raise")
    )
    values = values.where(np.isfinite(values))
    angles = [column for column in values if column.endswith("_deg")]
    positive = [
        column
        for column in values
        if column.endswith(("_height_m", "_period_s", "_speed_m_s"))
    ]
    values[positive] = values[positive].where(values[positive].ge(0))
    for column in angles:
        angle = np.deg2rad(values[column].where(values[column].between(0, 360)))
        values[f"{column}_sin"] = np.sin(angle)
        values[f"{column}_cos"] = np.cos(angle)
    values = values.drop(columns=angles)
    values.index = pd.DatetimeIndex(time, name="observation_time_utc")
    return values.sort_index()


def _hour_bins(values: pd.DataFrame) -> pd.DataFrame:
    hourly = values.resample("h", label="right", closed="left").median()
    return hourly.rename_axis("bin_closed_utc")


def load_hourly(
    raw: Path, station: str, *, include_partitions: bool = True
) -> pd.DataFrame:
    """Aggregate source rows into finished UTC bins, retaining gaps."""
    hourly = _hour_bins(_read_buoy(raw / f"noaa_{station}.csv", NOAA_NAMES))
    if station == "51101" and include_partitions:
        axds_path = raw / "axds_51101.csv"
        axds = _read_buoy(axds_path, AXDS_NAMES)
        flags = pd.read_csv(axds_path, low_memory=False)
        flags.columns = flags.columns.str.split(" ", n=1).str[0]
        flags.index = pd.to_datetime(flags["time"], utc=True, format="ISO8601")
        flags = flags.sort_index()
        for column in axds:
            partition = (
                "sea_surface_swell_wave"
                if column.startswith("swell")
                else "sea_surface_wind_wave"
            )
            flag = flags[f"{partition}_significant_height_qc_agg"]
            axds[column] = axds[column].where(flag.isin([1, 2]))
        hourly = hourly.join(_hour_bins(axds), how="left")
    return WAVE_SCHEMA.validate(hourly)


def daily_features(
    hourly: pd.DataFrame, issues: pd.DatetimeIndex, delay_hours: int, minimum: int
) -> pd.DataFrame:
    """Compute MET-002 trailing summaries from bins available by issuance."""
    cutoff = issues - pd.Timedelta(hours=delay_hours)
    rolling = hourly.rolling("24h", min_periods=minimum)
    medians = rolling.median()
    current = medians.reindex(cutoff).set_axis(issues)
    previous = (
        medians["wave_height_m"].reindex(cutoff - pd.Timedelta(days=1)).set_axis(issues)
    )
    current = current.rename(columns={"wave_height_m": "wave_median_m"})
    current["wave_height_change_m"] = current["wave_median_m"] - previous
    for name in ("mean", "min", "max", "std"):
        summary = getattr(rolling["wave_height_m"], name)()
        current[f"wave_{name}_m"] = summary.reindex(cutoff).set_axis(issues)
    return current


def targets(
    snow: pd.DataFrame,
    issues: pd.DatetimeIndex,
    lead_days: int,
    days: int,
    inches: float,
) -> pd.DataFrame:
    """Construct MET-001 complete future intervals without filling missing amounts."""
    end = issues + pd.Timedelta(days=lead_days + days)
    measured = snow.set_index("interval_end_utc")["precipitation_increment_inches"]
    quantity = (
        measured.rolling(days, min_periods=days).sum().reindex(end).set_axis(issues)
    )
    # Convert the declared target once, then compare at source counter precision.
    threshold = (inches * UNITS.inch).to("inch").magnitude
    exceedance = quantity.ge(threshold) | np.isclose(
        quantity, threshold, atol=1e-10, rtol=0
    )
    result = pd.DataFrame(
        {
            "target_end_utc": end,
            "amount_inches": quantity,
            "event": exceedance.astype(float).where(quantity.notna()),
        },
        index=issues,
    )
    return result


def prepare(root: Path, settings: dict) -> None:
    """Build hourly, daily, and coverage datasets before inspecting outcomes."""
    raw = root / "raw" / settings["end_date"]
    processed = root / "processed"
    processed.mkdir(parents=True, exist_ok=True)
    snow, metadata = load_snowbird(raw)
    snow.to_parquet(processed / "snowbird_daily.parquet")
    issues = pd.DatetimeIndex(snow["interval_end_utc"], name="issue_utc")
    local = station_dates(issues, metadata["dataTimeZone"])
    winter = winter_year(local)
    issue_season = local.month.isin([11, 12, 1, 2, 3])
    counts = []
    availability = {}
    gaps = []
    for station in settings["stations"]:
        hourly = load_hourly(raw, station)
        hourly.to_parquet(processed / f"{station}_hourly.parquet")
        features = daily_features(
            hourly,
            issues,
            settings["publication_delay_hours"],
            settings["minimum_hour_bins"],
        )
        features.to_parquet(processed / f"{station}_daily.parquet")
        available = features["wave_height_change_m"].notna()
        availability[station] = available
        groups = features.notna().loc[issue_season].groupby(winter[issue_season]).sum()
        counts.append(
            groups.rename_axis("winter").reset_index().assign(station=station)
        )
        gaps.extend(coverage_gaps(available, station))
    snow_valid = snow["precipitation_increment_inches"].notna().set_axis(issues)
    gaps.extend(coverage_gaps(snow_valid, "Snowbird"))
    flags = snow["precipitation_interval_status"].value_counts().rename_axis("status")
    flags.to_csv(processed / "snowbird_interval_counts.csv", header=["days"])
    joint = pd.DataFrame(availability)
    joint["Snowbird"] = snow_valid
    joint["51101_and_snowbird"] = joint["51101"] & snow_valid
    joint["both_hawaii_and_snowbird"] = joint["51101_and_snowbird"] & joint["51001"]
    joint["all_stations_and_snowbird"] = (
        joint[list(availability)].all(axis=1) & snow_valid
    )
    # Future-label availability is used only as a coverage mask, without reading event values.
    known = pd.concat(
        [
            snow_valid.shift(-(lead + offset), fill_value=False)
            for lead in (0, settings["maximum_lag_days"])
            for offset in range(1, settings["target_days"] + 1)
        ],
        axis=1,
    ).all(axis=1)
    joint["51101_and_boundary_leads"] = joint["51101"] & known
    joint["scheduled"] = True
    coverage = joint.loc[issue_season].groupby(winter[issue_season]).sum()
    coverage.rename_axis("winter").to_csv(processed / "coverage.csv")
    pd.concat(counts, ignore_index=True, sort=False).to_csv(
        processed / "station_variable_coverage.csv", index=False
    )
    pd.DataFrame(gaps).to_csv(processed / "gaps.csv", index=False)


def coverage_gaps(available: pd.Series, station: str) -> list[dict]:
    """List runs of missing availability, with inclusive day boundaries."""
    changes = available.ne(available.shift()).cumsum()
    return [
        {
            "station": station,
            "first_day_utc": span.index[0],
            "last_day_utc": span.index[-1],
            "days": len(span),
        }
        for _, span in available[~available].groupby(changes)
    ]
