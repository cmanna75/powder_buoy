import requests
import pandas as pd
import os

BASE_URL = "https://wcc.sc.egov.usda.gov/awdbRestApi/services/v1/data"

params = {
    "stationTriplets": "766:UT:SNTL",
    "elements": "WTEQ,SNWD,PREC",
    "duration": "DAILY",
    "beginDate": "1980-01-01 00:00",
    "endDate": "2100-01-01 00:00",
    "periodRef": "END",
    "centralTendencyType": "NONE",
    "returnFlags": "false",
    "returnOriginalValues": "false",
    "returnSuspectData": "false",
}

r = requests.get(BASE_URL, params=params)
r.raise_for_status()
payload = r.json()

rows = []

# payload is a list of stations; each has "stationTriplet" and "data"
for station_block in payload:
    triplet = station_block["stationTriplet"]
    for series in station_block["data"]:
        element = series["stationElement"]["elementCode"]  # e.g. WTEQ, SNWD, PREC
        for v in series["values"]:
            rows.append(
                {
                    "stationTriplet": triplet,
                    "date": v["date"],   # already "YYYY-MM-DD"
                    "element": element,
                    "value": v["value"],
                }
            )

df = pd.DataFrame(rows)
df["date"] = pd.to_datetime(df["date"])

# Pivot to wide format: one row per date, columns per element
snowbird = (
    df.pivot(index="date", columns="element", values="value")
      .sort_index()
      .reset_index()
)

print(snowbird.head())
os.makedirs("data", exist_ok = True)
snowbird.to_csv("data/snowbird_snotel_full.csv")