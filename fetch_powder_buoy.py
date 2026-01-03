# pull_wave_height.py
from __future__ import annotations

import sys
from typing import Optional, List

import pandas as pd
from erddapy import ERDDAP


SERVER = "https://erddap.sensors.axds.co/erddap"
DATASET_ID = "gov-ndbc-51101"
OUT_CSV = "data/powder_buoy_51101_wave_height.csv"


def pick_wave_height_var(var_names: List[str]) -> Optional[str]:
    """
    Pick a wave height variable from the dataset variable list.

    Prefer the 'wave_height' name (common on station-specific ERDDAP datasets),
    but fall back to other common conventions.
    """
    preferred = [
        "wave_height",  # most likely on this dataset
        "significant_wave_height",
        "WVHT",  # common on aggregated NDBC tables
        "waveHeight",
        "wave_height_m",
    ]
    for v in preferred:
        if v in var_names:
            return v

    # Fuzzy fallbacks (very conservative)
    candidates = []
    for v in var_names:
        lv = v.lower()
        if "wave" in lv and "height" in lv:
            candidates.append(v)
        elif lv in {"wvht"}:
            candidates.append(v)

    return candidates[0] if candidates else None


def main() -> int:
    # 1) Fetch dataset info (variables + attributes) so we can choose the right variable name.
    e = ERDDAP(server=SERVER, protocol="tabledap")
    info_url = e.get_info_url(dataset_id=DATASET_ID, response="csv")
    info = pd.read_csv(info_url)

    var_names = sorted(info.loc[info["Row Type"] == "variable", "Variable Name"].unique())
    wave_var = pick_wave_height_var(var_names)

    if not wave_var:
        print("Could not find a wave-height variable in this dataset.")
        print("Available variables include:")
        print(var_names)
        return 1

    print(f"Using wave-height variable: {wave_var}")

    # 2) Download ALL records for time + wave height.
    # No time constraint = full dataset history (can be large; ERDDAP will still stream CSV).
    e = ERDDAP(server=SERVER, protocol="tabledap", response="csv")
    e.dataset_id = DATASET_ID
    e.variables = ["time", wave_var]

    # Helpful for debugging; you can paste this in a browser.
    print("ERDDAP download URL:")
    print(e.get_download_url())

    df = e.to_pandas(parse_dates=True, skiprows=(1,))

    # 3) Clean + sort
    # ERDDAP returns columns like "time (UTC)" and "<var> (<units>)"
    # Find them robustly:
    time_col = next((c for c in df.columns if c.lower().startswith("time")), None)
    wave_col = next((c for c in df.columns if c.lower().startswith(wave_var.lower())), None)

    if not time_col or not wave_col:
        print("Unexpected column names returned:")
        print(list(df.columns))
        return 1

    df = df[[time_col, wave_col]].dropna().sort_values(time_col)

    # 4) Save
    df.to_csv(OUT_CSV, index=False)
    print(f"Saved {len(df):,} rows to {OUT_CSV}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
