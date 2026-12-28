"""Fetch the EXP-002 archives that are missing and record every checksum."""

import hashlib
import json
from datetime import UTC, datetime
from pathlib import Path

import requests

from src.exp002 import data as d
from src.exp002 import run

NOAA = (
    "https://coastwatch.pfeg.noaa.gov/erddap/tabledap/cwwcNDBCMet.csvp?time,latitude,longitude,"
    "WVHT,DPD,APD,MWD,WD,WSPD,BAR,PTDY,ATMP,DEWP,WTMP&station=%22{}%22"
    "&time%3E=1988-09-01T00:00:00Z&time%3C2007-10-01T00:00:00Z"
)
AWDB = (
    "https://wcc.sc.egov.usda.gov/awdbRestApi/services/v1/data"
    "?stationTriplets=766%3AUT%3ASNTL&elements={}&duration={}&beginDate={}&endDate={}"
)
SOURCES = Path("research/experiments/EXP-002-sources.json")


def requests_needed():
    """Map each local file to its source URL."""
    urls = {
        d.RAW_OLD / f"noaa_{s}_pre2007.csv": NOAA.format(s) for s in ("51001", *run.NET)
    }
    urls[d.RAW_OLD / "snowbird_pre2007.json"] = (
        AWDB.format("PREC%2CWTEQ", "DAILY", "1988-10-01+00%3A00", "2007-09-30+00%3A00")
        + "&returnFlags=true&returnOriginalValues=true&returnSuspectData=false"
    )
    urls[d.RAW_OLD / "snowbird_hourly_check.json"] = (
        AWDB.format("PREC", "HOURLY", "2016-12-01+00%3A00", "2017-03-01+00%3A00")
        + "&returnFlags=true"
    )
    for y in (2012, 2020, 2025):
        span = (f"{y - 1}-12-01+00%3A00", f"{y}-03-01+00%3A00")
        urls[d.OUT / "raw_daylabel" / f"h{y}.json"] = AWDB.format(
            "PREC", "HOURLY", *span
        )
    return urls


def main():
    """Download missing files, then write the source manifest."""
    manifest = {}
    for path, url in requests_needed().items():
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            reply = requests.get(url, timeout=(10, 300))
            reply.raise_for_status()
            path.write_bytes(reply.content)
        manifest[str(path)] = {
            "request": url,
            "bytes": path.stat().st_size,
            "saved_at_utc": datetime.fromtimestamp(
                path.stat().st_mtime, UTC
            ).isoformat(),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        }
    shared = [d.RAW_NEW / f"noaa_{s}.csv" for s in d.STATIONS] + [
        d.RAW_NEW / "snowbird.json"
    ]
    for path in shared:
        manifest[str(path)] = {
            "request": "shared with EXP-001; see EXP-001-sources.json",
            "bytes": path.stat().st_size,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        }
    SOURCES.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"{len(manifest)} files recorded in {SOURCES}")


if __name__ == "__main__":
    main()
