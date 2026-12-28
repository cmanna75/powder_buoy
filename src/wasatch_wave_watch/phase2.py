"""Fit, verify, and issue short-range Snowbird forecasts with MET-010."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from .dataset import daily_features, load_hourly, targets, winter_year
from .gefs import window_features
from .lag import bootstrap_weights
from .sources import _download, digest, read_json, request_urls, write_json

WEST = ("46050", "46059", "46005")
PACIFIC = (*WEST, "46001", "51101", "51001")
BUOY_FIELDS = (
    "wave_median_m",
    "wave_height_change_m",
    "dominant_period_s",
    "pressure_hpa",
    "wind_speed_m_s",
    "wind_direction_deg_sin",
    "wind_direction_deg_cos",
)
GEFS_PRECIP = ("gefs_raw_probability", "gefs_mean_mm", "gefs_sd_mm")
GEFS_ATMOS = (*GEFS_PRECIP, "precipitable_water", "eastward_wind", "pacific_height")
REFERENCES = {
    "buoys_only": "climatology",
    "gefs_raw": "climatology",
    "gefs_calibrated": "gefs_raw",
    "weather": "gefs_calibrated",
    "weather_oregon": "weather",
    "weather_west": "weather",
    "weather_network": "weather",
    "weather_tree": "weather",
    "weather_tree_west": "weather_tree",
}


def _model_fields(stations: tuple[str, ...]) -> tuple[str, ...]:
    return tuple(f"{station}_{field}" for station in stations for field in BUOY_FIELDS)


def _inputs() -> dict[str, tuple[str, ...]]:
    # Within each lead, the same seasonal terms go into all fitted models.
    season = ("season_sin", "season_cos", "season_sin2", "season_cos2")
    return {
        "climatology": season,
        "buoys_only": (*season, *_model_fields(WEST)),
        "gefs_calibrated": (*season, *GEFS_PRECIP),
        "weather": (*season, *GEFS_ATMOS),
        "weather_oregon": (*season, *GEFS_ATMOS, *_model_fields(("46050",))),
        "weather_west": (*season, *GEFS_ATMOS, *_model_fields(WEST)),
        "weather_network": (*season, *GEFS_ATMOS, *_model_fields(PACIFIC)),
        "weather_tree": (*season, *GEFS_ATMOS),
        "weather_tree_west": (*season, *GEFS_ATMOS, *_model_fields(WEST)),
    }


def load_gefs(path: Path, settings: dict) -> pd.DataFrame:
    """Verify a cached extract before computing member-window features."""
    receipt = read_json(path.with_suffix(".json"))
    if (
        receipt["sha256"] != digest(path)
        or receipt["site"] != settings["site"]
        or receipt["pacific"] != settings["pacific"]
    ):
        raise ValueError(f"GEFS extract does not match its receipt: {path}")
    return window_features(pd.read_parquet(path), settings)


def design_rows(nwp: pd.DataFrame, processed: Path, settings: dict) -> pd.DataFrame:
    """Join forecasts and buoy observations using their known-at-issuance clocks."""
    issues = pd.DatetimeIndex(nwp["issue_utc"].unique(), name="issue_utc").sort_values()
    merged = nwp.copy()
    merged["winter"] = winter_year(
        pd.DatetimeIndex(past_station_dates(merged.issue_utc))
    )
    local_target = past_station_dates(merged.issue_utc) + pd.to_timedelta(
        merged.lead_days, unit="D"
    )
    angle = 2 * np.pi * local_target.dt.dayofyear / 365.2425
    merged = merged.assign(
        season_sin=np.sin(angle),
        season_cos=np.cos(angle),
        season_sin2=np.sin(2 * angle),
        season_cos2=np.cos(2 * angle),
    )
    available_buoys = []
    for station in PACIFIC:
        wave = pd.read_parquet(processed / f"{station}_hourly.parquet")
        values = daily_features(
            wave, issues, settings["buoy_delay_hours"], settings["minimum_hour_bins"]
        )
        # If the station's wave-change windows are incomplete, keep its inputs missing.
        values = values.loc[:, BUOY_FIELDS].where(
            values["wave_height_change_m"].notna(), np.nan
        )
        available_buoys.append(values.add_prefix(f"{station}_"))
    merged = merged.join(pd.concat(available_buoys, axis=1), on="issue_utc")
    return merged.loc[merged.members.ge(settings["minimum_members"])].sort_values(
        ["issue_utc", "lead_days"]
    )


def past_station_dates(utc: pd.Series) -> pd.Series:
    """Translate UTC issue instants to Snowbird's fixed station dates."""
    return (utc - pd.Timedelta(hours=8)).dt.tz_localize(None)


def label_rows(cases: pd.DataFrame, snow: pd.DataFrame, settings: dict) -> pd.DataFrame:
    """Attach validating intervals reconstructed with the audited daily clock."""
    labelled = []
    for lead, group in cases.groupby("lead_days"):
        issue = pd.DatetimeIndex(group.issue_utc, name="issue_utc")
        observed = targets(
            snow,
            issue,
            int(lead),
            settings["window_hours"] // 24,
            settings["threshold_inches"],
        )
        labelled.append(group.join(observed, on="issue_utc"))
    return pd.concat(labelled).sort_values(["issue_utc", "lead_days"])


def _model(tree: bool, seed: int):
    if tree:
        return HistGradientBoostingClassifier(
            max_iter=70,
            max_leaf_nodes=7,
            learning_rate=0.06,
            min_samples_leaf=25,
            l2_regularization=3.0,
            early_stopping=False,
            random_state=seed,
        )
    return make_pipeline(
        SimpleImputer(strategy="median", add_indicator=True, keep_empty_features=True),
        StandardScaler(),
        LogisticRegression(alpha=2.0, max_iter=400),
    )


def predict_cases(
    train: pd.DataFrame, test: pd.DataFrame, settings: dict
) -> pd.DataFrame:
    """Predict each lead with models fitted only on already available observations."""
    records = []
    for lead, test_lead in test.groupby("lead_days"):
        first = test_lead.issue_utc.min()
        history = train.loc[
            train.lead_days.eq(lead)
            & train.event.notna()
            & (train.target_end_utc + pd.Timedelta(days=1)).le(first)
        ]
        if history.event.nunique() != 2:
            raise ValueError(f"Too little earlier verification data for lead {lead}")
        output = test_lead.copy()
        output["training_cases"] = len(history)
        output["training_last_target_available_utc"] = (
            history.target_end_utc.max() + pd.Timedelta(days=1)
        )
        output["gefs_raw"] = test_lead["gefs_raw_probability"]
        for name, fields in _inputs().items():
            estimator = _model("tree" in name, settings["seed"])
            estimator.fit(history[list(fields)], history.event)
            output[name] = estimator.predict_proba(test_lead[list(fields)])[:, 1]
        records.append(output)
    return pd.concat(records).sort_values(["issue_utc", "lead_days"])


def _uncertainty(differences: pd.Series, year: np.ndarray, settings: dict) -> tuple:
    weights = bootstrap_weights(
        year,
        settings["bootstrap_replicates"],
        settings["bootstrap_block_days"],
        settings["seed"],
    )
    estimate = weights @ differences.to_numpy() / weights.sum(axis=1)
    return tuple(np.quantile(estimate, [0.025, 0.975]))


def score(
    cases: pd.DataFrame, settings: dict, references: dict | None = None
) -> pd.DataFrame:
    """Measure paired Brier improvement, reliability inputs, and discrimination."""
    cases = (
        cases.loc[cases.event.notna()].copy().sort_values(["issue_utc", "lead_days"])
    )
    rows = []
    for group, ref in (REFERENCES if references is None else references).items():
        left = (cases[ref] - cases.event) ** 2
        right = (cases[group] - cases.event) ** 2
        losses = cases.assign(
            reference_loss=left, candidate_loss=right, difference=left - right
        )
        for lead, series in losses.groupby("lead_days"):
            low, high = _uncertainty(
                series.difference, series.winter.to_numpy(), settings
            )
            auc = (
                roc_auc_score(series.event, series[group])
                if series.event.nunique() == 2
                else np.nan
            )
            rows.append(
                {
                    "model": group,
                    "reference": ref,
                    "lead_days": str(lead),
                    "cases": len(series),
                    "brier": series.candidate_loss.mean(),
                    "reference_brier": series.reference_loss.mean(),
                    "delta": series.difference.mean(),
                    "ci_low": low,
                    "ci_high": high,
                    "roc_auc": auc,
                }
            )
        daily = losses.groupby(["issue_utc", "winter"]).agg(
            count=("lead_days", "nunique"),
            difference=("difference", "mean"),
            brier=("candidate_loss", "mean"),
            reference_brier=("reference_loss", "mean"),
        )
        daily = daily[daily["count"].eq(len(settings["leads_days"]))]
        low, high = _uncertainty(
            daily.difference,
            daily.index.get_level_values("winter").to_numpy(),
            settings,
        )
        rows.append(
            {
                "model": group,
                "reference": ref,
                "lead_days": "0–3",
                "cases": len(daily),
                "brier": daily.brier.mean(),
                "reference_brier": daily.reference_brier.mean(),
                "delta": daily.difference.mean(),
                "ci_low": low,
                "ci_high": high,
                "roc_auc": np.nan,
            }
        )
    return pd.DataFrame(rows)


def _reliability(cases: pd.DataFrame) -> pd.DataFrame:
    groups = []
    for model in ("climatology", "gefs_raw", "weather", "weather_west"):
        observed = cases[["lead_days", "event", model]].dropna()
        bins = pd.cut(observed[model], np.linspace(0, 1, 11), include_lowest=True)
        group = observed.groupby([observed.lead_days, bins], observed=True).agg(
            expected=(model, "mean"),
            observed=("event", "mean"),
            cases=("event", "size"),
        )
        groups.append(
            group.reset_index().rename(columns={model: "bin"}).assign(model=model)
        )
    return pd.concat(groups, ignore_index=True)


def _study_rows(root: Path, processed: Path, settings: dict) -> pd.DataFrame:
    weather = pd.concat(
        [
            load_gefs(root / "gefs" / f"gefs_{year}.parquet", settings)
            for year in range(settings["winter_start"], settings["final_winter"] + 1)
        ],
        ignore_index=True,
    )
    design = design_rows(weather, processed, settings)
    return label_rows(
        design, pd.read_parquet(processed / "snowbird_daily.parquet"), settings
    )


def run(root: Path, processed: Path, settings: dict) -> None:
    """Run the blocked hindcast and retain case-level forecasts and metrics."""
    out = root / "verification"
    out.mkdir(parents=True, exist_ok=True)
    cases = _study_rows(root, processed, settings)
    dev = cases.loc[cases.winter.le(settings["development_end"])]
    development = [
        predict_cases(
            dev.loc[dev.winter.lt(year)], dev.loc[dev.winter.eq(year)], settings
        )
        for year in range(settings["winter_start"] + 2, settings["development_end"] + 1)
    ]
    training = dev
    final = predict_cases(
        training, cases.loc[cases.winter.gt(settings["development_end"])], settings
    )
    final.to_parquet(out / "forecast_cases.parquet", index=False)
    score(pd.concat(development), settings).to_csv(
        out / "development_skill.csv", index=False
    )
    score(final, settings).to_csv(out / "reserved_skill.csv", index=False)
    _reliability(final).to_csv(out / "reliability.csv", index=False)
    coverage = final.groupby(["winter", "lead_days"]).agg(
        forecasts=("issue_utc", "size"),
        verifying_cases=("event", "count"),
        oregon_cases=("46050_wave_height_change_m", "count"),
    )
    coverage.to_csv(out / "coverage.csv")
    write_json(
        out / "manifest.json",
        {
            "settings": settings,
            "gefs": read_json(root / "gefs" / "gefs_snapshot.json"),
            "gefs_extracts": {
                p.name: digest(p)
                for p in sorted((root / "gefs").glob("gefs_2[0-9][0-9][0-9].parquet"))
            },
            "observations": {
                p.name: digest(p)
                for p in sorted(processed.glob("*.parquet"))
                if p.name == "snowbird_daily.parquet"
                or p.name.endswith("_hourly.parquet")
            },
            "code": {
                p.name: digest(p) for p in sorted(Path(__file__).parent.glob("*.py"))
            },
            "lockfile": digest(Path("uv.lock")),
            "outputs": {
                p.name: digest(p)
                for p in sorted(out.iterdir())
                if p.name != "manifest.json"
            },
        },
    )


def recent_buoys(root: Path, date: str) -> Path:
    """Archive a small NOAA observation slice ending at the requested issue date."""
    issue_time = pd.Timestamp(date) + pd.Timedelta(hours=8)
    observations = root / "recent_buoys" / date
    observations.mkdir(parents=True, exist_ok=True)
    query = {
        "start_date": (issue_time - pd.Timedelta(days=4)).strftime("%Y-%m-%d"),
        "end_date": (issue_time + pd.Timedelta(days=1)).strftime("%Y-%m-%d"),
        "snowbird": "766:UT:SNTL",
        "stations": PACIFIC,
    }
    sources = request_urls(query)
    files = [
        (f"noaa_{station}.csv", sources[f"noaa_{station}.csv"]) for station in PACIFIC
    ]
    with ThreadPoolExecutor(max_workers=3) as pool:
        receipts = {
            name: future
            for name, future in (
                (name, pool.submit(_download, observations, name, url))
                for name, url in files
            )
        }
        completed = {}
        for name, future in receipts.items():
            try:
                completed[name] = future.result()
            except Exception as exc:
                # A source outage should not prevent the weather-only forecast.
                completed[name] = {"error": str(exc)}
    for station in PACIFIC:
        if "error" in completed[f"noaa_{station}.csv"]:
            hourly = pd.DataFrame(
                {
                    field: [np.nan]
                    for field in BUOY_FIELDS
                    if field != "wave_height_change_m"
                },
                index=pd.DatetimeIndex([issue_time], tz="UTC"),
            ).rename(columns={"wave_median_m": "wave_height_m"})
        else:
            hourly = load_hourly(observations, station, include_partitions=False)
        hourly.to_parquet(observations / f"{station}_hourly.parquet")
    write_json(observations / "manifest.json", completed)
    return observations


def issue(
    root: Path,
    processed: Path,
    settings: dict,
    date: str,
    forecast_parquet: Path | None,
    buoy_inputs: Path | None = None,
) -> Path:
    """Issue one dated forecast using completed archived seasons and available inputs."""
    training = _study_rows(root, processed, settings)
    forecast_parquet = forecast_parquet or (root / "gefs" / f"gefs_{date}.parquet")
    current = design_rows(
        load_gefs(forecast_parquet, settings), buoy_inputs or processed, settings
    )
    if len(current) != len(settings["leads_days"]):
        raise ValueError("GEFS did not have enough members for every requested lead")
    expected_init = pd.Timestamp(date, tz="UTC") + pd.Timedelta(
        hours=settings["initialization_hour_utc"]
    )
    if not current.init_time.eq(expected_init).all():
        raise ValueError("The GEFS initialization does not match the requested date")
    if current.issue_utc.max() > pd.Timestamp.now(tz="UTC"):
        raise ValueError("The configured GEFS availability cutoff has not passed")
    forecast = predict_cases(training, current, settings)
    output = root / f"forecast_{date}.csv"
    fields = [
        "init_time",
        "issue_utc",
        "lead_days",
        "members",
        *(
            "gefs_raw",
            "gefs_calibrated",
            "weather",
            "weather_oregon",
            "weather_west",
            "weather_network",
        ),
    ]
    forecast[fields].assign(
        oregon_available=forecast["46050_wave_height_change_m"].notna(),
        west_available_sites=forecast[
            [f"{station}_wave_height_change_m" for station in WEST]
        ]
        .notna()
        .sum(axis=1),
        verification_window_start_utc=forecast.issue_utc
        + pd.to_timedelta(forecast.lead_days, unit="D"),
        verification_window_end_utc=forecast.issue_utc
        + pd.to_timedelta(forecast.lead_days, unit="D")
        + pd.Timedelta(hours=settings["window_hours"]),
    ).to_csv(output, index=False)
    return output


def main() -> None:
    """Run the Phase 2 pilot or issue a single experimental forecast."""
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=["verify", "issue"])
    cli.add_argument("--root", type=Path, default=Path("data/phase2"))
    cli.add_argument(
        "--processed", type=Path, default=Path("data/phase1_corrected/processed")
    )
    cli.add_argument("--config", type=Path, default=Path("configs/phase2.json"))
    cli.add_argument("--date")
    cli.add_argument("--forecast-parquet", type=Path)
    cli.add_argument("--refresh-buoys", action="store_true")
    args = cli.parse_args()
    settings = read_json(args.config)
    with threadpool_limits(limits=1):
        if args.stage == "verify":
            run(args.root, args.processed, settings)
            print(f"Completed GEFS verification under {args.root / 'verification'}")
        else:
            if not args.date:
                cli.error("issue requires --date YYYY-MM-DD")
            observations = args.root / "recent_buoys" / args.date
            if args.refresh_buoys:
                observations = recent_buoys(args.root, args.date)
            elif not (observations / "manifest.json").is_file():
                observations = None
            print(
                issue(
                    args.root,
                    args.processed,
                    settings,
                    args.date,
                    args.forecast_parquet,
                    observations,
                )
            )


if __name__ == "__main__":
    main()
