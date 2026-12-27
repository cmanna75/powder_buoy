"""Fetch historical daily observations for Snowbird SNOTEL."""

from pathlib import Path

import pandas as pd
import requests

BASE_URL = "https://wcc.sc.egov.usda.gov/awdbRestApi/services/v1/data"
OUT_CSV = Path("data/snowbird_snotel_full.csv")
PARAMS = {
    "stationTriplets": "766:UT:SNTL",
    "elements": "WTEQ,SNWD,PREC",
    "duration": "DAILY",
    "beginDate": "1980-01-01 00:00",
    "endDate": "0",  # AWDB's relative date for today
    "periodRef": "END",
    "centralTendencyType": "NONE",
    "returnFlags": "false",
    "returnOriginalValues": "false",
    "returnSuspectData": "false",
}


def main() -> None:
    """Download daily observations and write one row per date."""
    response = requests.get(BASE_URL, params=PARAMS, timeout=(10, 60))
    response.raise_for_status()

    rows = []
    for station in response.json():
        for series in station["data"]:
            element = series["stationElement"]["elementCode"]
            for observation in series["values"]:
                rows.append((observation["date"], element, observation["value"]))
    if not rows:
        raise RuntimeError("USDA returned no Snowbird SNOTEL observations.")

    observations = pd.DataFrame(rows, columns=["date", "element", "value"])
    observations["date"] = pd.to_datetime(observations["date"])
    snowbird = (
        observations.pivot(index="date", columns="element", values="value")
        .reindex(columns=["PREC", "SNWD", "WTEQ"])
        .rename(columns={"PREC": "prec_water_year_inches"})
        .sort_index()
        .reset_index()
    )

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    snowbird.to_csv(OUT_CSV, index=False)
    print(f"Saved {len(snowbird):,} rows to {OUT_CSV}")


if __name__ == "__main__":
    main()
