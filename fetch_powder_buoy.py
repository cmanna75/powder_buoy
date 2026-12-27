"""Fetch historical NOAA wave heights for the Powder Buoy."""

from pathlib import Path

import pandas as pd
from erddapy import ERDDAP

SERVER = "https://coastwatch.pfeg.noaa.gov/erddap"
DATASET_ID = "cwwcNDBCMet"
STATION = "51101"
OUT_CSV = Path("data/powder_buoy_51101_wave_height.csv")


def main() -> int:
    """Download significant wave heights and save a timestamped CSV."""
    erddap = ERDDAP(server=SERVER, protocol="tabledap", response="csvp")
    erddap.dataset_id = DATASET_ID
    erddap.variables = ["time", "WVHT"]
    erddap.constraints = {"station=": STATION}

    # NOAA's dataset combines the historical archive and recent observations.
    # The csvp header includes units, so the first row after it is data.
    waves = erddap.to_pandas(response="csvp", requests_kwargs={"timeout": 60.0})
    waves = (
        waves[["time (UTC)", "WVHT (m)"]]
        .dropna()
        .rename(columns={"WVHT (m)": "sea_surface_wave_significant_height (m)"})
    )
    if waves.empty:
        raise RuntimeError(f"NOAA returned no wave heights for station {STATION}.")

    waves["time (UTC)"] = pd.to_datetime(waves["time (UTC)"], utc=True)
    waves = waves.sort_values("time (UTC)")

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    waves.to_csv(OUT_CSV, index=False)
    print(f"Saved {len(waves):,} rows to {OUT_CSV}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
