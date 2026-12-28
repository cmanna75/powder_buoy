"""Archive the NOAA and USDA responses used by the Phase 1 study."""

import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, datetime
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.parse import urlencode

import requests
from requests.adapters import HTTPAdapter
from urllib3.util import Retry

from fetch_powder_buoy import DATASET_ID, SERVER
from fetch_snowbird_data import BASE_URL

NOAA_FIELDS = "time,latitude,longitude,WVHT,DPD,APD,MWD,WD,WSPD,BAR,PTDY,ATMP,DEWP,WTMP"
AXDS_SERVER = "https://erddap.sensors.axds.co/erddap"
AXDS_FIELDS = (
    "time,sea_surface_swell_wave_significant_height,sea_surface_swell_wave_period,"
    "sea_surface_swell_wave_from_direction,sea_surface_wind_wave_significant_height,"
    "sea_surface_wind_wave_period,sea_surface_swell_wave_significant_height_qc_agg,"
    "sea_surface_wind_wave_significant_height_qc_agg"
)


def read_json(path: Path) -> dict:
    """Read a JSON object from disk."""
    return json.loads(path.read_text())


def write_json(path: Path, value: dict) -> None:
    """Write stable, readable JSON."""
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def digest(path: Path) -> str:
    """Identify a particular version of a raw or derived file."""
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def request_urls(settings: dict) -> dict[str, str]:
    """Build public source requests for the requested date range."""
    bounds = (
        f"&time>={settings['start_date']}T00:00:00Z"
        f"&time<{settings['end_date']}T00:00:00Z"
    )
    query = {
        "stationTriplets": settings["snowbird"],
        "elements": "PREC,WTEQ,SNWD,TOBS,TMIN,TMAX,TAVG",
        "duration": "DAILY",
        "beginDate": f"{settings['start_date']} 00:00",
        "endDate": f"{settings['end_date']} 00:00",
        "returnFlags": "true",
        "returnOriginalValues": "true",
        "returnSuspectData": "false",
    }
    station_query = urlencode(
        {"stationTriplets": settings["snowbird"], "returnStationElements": "true"}
    )
    sources = {
        "snowbird.json": f"{BASE_URL}?{urlencode(query)}",
        "snowbird_station.json": f"{BASE_URL.rsplit('/', 1)[0]}/stations?{station_query}",
        "noaa_info.csv": f"{SERVER}/info/{DATASET_ID}/index.csv",
        "axds_info.csv": f"{AXDS_SERVER}/info/gov-ndbc-51101/index.csv",
        "axds_51101.csv": (
            f"{AXDS_SERVER}/tabledap/gov-ndbc-51101.csvp?{AXDS_FIELDS}{bounds}"
        ),
    }
    for station in settings["stations"]:
        sources[f"noaa_{station}.csv"] = (
            f'{SERVER}/tabledap/{DATASET_ID}.csvp?{NOAA_FIELDS}&station="{station}"{bounds}'
        )
        sources[f"station_{station}.csv"] = (
            f"{SERVER}/tabledap/{DATASET_ID}.csvp?station_id,station_name,station_type,"
            f'owner_name,data_coverage_start,data_coverage_end&station="{station}"&distinct()'
        )
    return sources


def _download(directory: Path, name: str, url: str) -> dict:
    path = directory / name
    receipt = directory / f"{name}.receipt.json"
    if receipt.exists() and path.exists():
        previous = read_json(receipt)
        if previous["request"] == url and previous["sha256"] == digest(path):
            return previous
    retry = Retry(total=3, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])
    with requests.Session() as session:
        session.mount("https://", HTTPAdapter(max_retries=retry))
        with session.get(url, timeout=(15, 180), stream=True) as response:
            response.raise_for_status()
            with NamedTemporaryFile(dir=directory, delete=False) as temporary:
                temporary_path = Path(temporary.name)
                try:
                    for chunk in response.iter_content(chunk_size=1 << 20):
                        temporary.write(chunk)
                    temporary.flush()
                    temporary_path.replace(path)
                finally:
                    temporary_path.unlink(missing_ok=True)
    result = {
        "request": url,
        "bytes": path.stat().st_size,
        "sha256": digest(path),
        "retrieved_at_utc": datetime.now(UTC).isoformat(),
    }
    write_json(receipt, result)
    print(f"Archived {name} ({result['bytes']:,} bytes)", flush=True)
    return result


def acquire(directory: Path, settings: dict) -> None:
    """Archive immutable input bytes and write their retrieval manifest."""
    directory.mkdir(parents=True, exist_ok=True)
    sources = request_urls(settings)
    with ThreadPoolExecutor(max_workers=3) as pool:
        results = {
            name: pool.submit(_download, directory, name, url)
            for name, url in sources.items()
        }
        manifest = {name: result.result() for name, result in results.items()}
    write_json(directory / "manifest.json", manifest)


def verify_manifest(directory: Path) -> dict:
    """Check that all snapshot bytes still match the manifest."""
    manifest = read_json(directory / "manifest.json")
    for name, record in manifest.items():
        if digest(directory / name) != record["sha256"]:
            raise ValueError(f"Snapshot checksum mismatch for {name}")
    return manifest
