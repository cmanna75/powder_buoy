"""Run the archived Phase 1 study from coverage through held-out verification."""

import argparse
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from threadpoolctl import threadpool_limits

from .dataset import daily_features, prepare, station_dates, targets, winter_year
from .forecast import forecast_cases, reliability, score_forecasts
from .lag import lag_curve, pop_dates, storm_onsets
from .sources import acquire, digest, read_json, verify_manifest, write_json

REPO = Path(__file__).resolve().parents[2]


def _inputs_signature(root: Path, settings: dict) -> dict:
    raw = root / "raw" / settings["end_date"]
    verify_manifest(raw)
    processed = root / "processed"
    inputs = [
        raw / "manifest.json",
        processed / "coverage.csv",
        processed / "snowbird_daily.parquet",
        REPO / "uv.lock",
        *[processed / f"{station}_daily.parquet" for station in settings["stations"]],
        *[processed / f"{station}_hourly.parquet" for station in settings["stations"]],
        *[
            Path(__file__).with_name(name)
            for name in (
                "dataset.py",
                "forecast.py",
                "lag.py",
                "phase1.py",
                "sources.py",
            )
        ],
    ]
    return {path.name: digest(path) for path in inputs}


def _observations(root: Path, settings: dict) -> tuple:
    processed = root / "processed"
    snow = pd.read_parquet(processed / "snowbird_daily.parquet")
    features = {
        name: pd.read_parquet(processed / f"{name}_daily.parquet")
        for name in settings["stations"]
    }
    date_index = pd.DatetimeIndex(snow["interval_end_utc"], name="issue_utc")
    (station,) = read_json(
        root / "raw" / settings["end_date"] / "snowbird_station.json"
    )
    offset = station["dataTimeZone"]
    return snow, features, date_index, offset


def _winter_split(root: Path, settings: dict) -> tuple[list[int], list[int]]:
    coverage = pd.read_csv(root / "processed" / "coverage.csv", index_col="winter")
    development = coverage.loc[
        settings["first_winter"] : settings["holdout_start_winter"] - 1
    ]
    coverage_ratio = development["51101_and_boundary_leads"] / development["scheduled"]
    eligible = coverage_ratio.loc[coverage_ratio.ge(settings["coverage_threshold"])]
    holdout = coverage.loc[settings["holdout_start_winter"] : settings["last_winter"]]
    if len(eligible) <= settings["minimum_training_winters"] or holdout.empty:
        raise ValueError("Insufficient coverage for development and reserved winters")
    return eligible.index.tolist(), holdout.index.tolist()


def _labels(snow, issues, settings, leads, *, inches=None, days=None) -> dict:
    inches = settings["target_inches"] if inches is None else inches
    days = settings["target_days"] if days is None else days
    return {lead: targets(snow, issues, lead, days, inches) for lead in leads}


def _event_grid(labels: dict, dates: pd.DatetimeIndex) -> pd.DataFrame:
    return pd.DataFrame(
        {lead: frame["event"].reindex(dates) for lead, frame in labels.items()}
    )


def _dates(issues: pd.DatetimeIndex, offset: float, winters: list[int]):
    local = station_dates(issues, offset)
    winter = winter_year(local)
    mask = local.month.isin([11, 12, 1, 2, 3]) & np.isin(winter, winters)
    return issues[mask], winter[mask], local.month.to_numpy()[mask]


def _lag_diagnostics(
    root, out, settings, snow, issues, dates, winters, months, pops, labels
) -> None:
    wave = pd.read_parquet(root / "processed" / "51101_daily.parquet")[
        "wave_height_change_m"
    ]
    strata = winters * 100 + months
    correlations = []
    for lead, frame in labels.items():
        pair = pd.DataFrame(
            {
                "wave": wave.reindex(dates),
                "amount": frame["amount_inches"].reindex(dates),
            }
        )
        pair = (pair - pair.groupby(strata).transform("mean")).dropna()
        correlations.append(
            {
                "lead_days": lead,
                "cases": len(pair),
                "pearson": pearsonr(pair["wave"], pair["amount"]).statistic,
                "spearman": spearmanr(pair["wave"], pair["amount"]).statistic,
            }
        )
    pd.DataFrame(correlations).to_csv(out / "development_correlations.csv", index=False)
    event_grid = _event_grid(labels, dates)
    common = event_grid.notna().all(axis=1)
    common_events = event_grid.where(common, np.nan)
    lag_curve(common_events, pops, winters, months, settings, replicates=0).to_csv(
        out / "development_common_dates.csv"
    )
    curves = []
    alternatives = [(0.10, 2), (0.50, 2), (1.0, 2), (0.25, 1), (0.25, 3)]
    for inches, days in alternatives:
        alternate = _labels(snow, issues, settings, labels, inches=inches, days=days)
        result = lag_curve(
            _event_grid(alternate, dates), pops, winters, months, settings, replicates=0
        )
        curves.append(
            result.assign(
                inches=inches,
                window_days=days,
                delay_hours=settings["publication_delay_hours"],
            )
        )
    hourly = pd.read_parquet(root / "processed" / "51101_hourly.parquet")
    delayed = daily_features(
        hourly,
        issues,
        settings["sensitivity_delay_hours"],
        settings["minimum_hour_bins"],
    )["wave_height_change_m"]
    delayed_threshold = delayed.reindex(dates).quantile(settings["pop_quantile"])
    delayed_pops = pop_dates(
        delayed, delayed_threshold, settings["pop_episode_gap_days"]
    )
    curves.append(
        lag_curve(
            event_grid, delayed_pops, winters, months, settings, replicates=0
        ).assign(
            inches=settings["target_inches"],
            window_days=settings["target_days"],
            delay_hours=settings["sensitivity_delay_hours"],
        )
    )
    pd.concat(curves).to_csv(out / "development_target_and_delay_sensitivity.csv")
    stratified = []
    for name, groups in (("winter", winters), ("issue_month", months)):
        for value in np.unique(groups):
            include = groups == value
            curve = lag_curve(
                event_grid.iloc[include],
                pops,
                winters[include],
                months[include],
                settings,
                replicates=0,
            )
            stratified.append(curve.assign(group=name, value=value))
    pd.concat(stratified).to_csv(out / "development_lag_by_winter_and_month.csv")
    onsets = storm_onsets(
        snow.set_index("interval_end_utc")["precipitation_increment_inches"]
    )
    onset_rows = []
    for date in dates[pops.reindex(dates).eq(1)]:
        window = onsets.reindex(
            pd.date_range(date + pd.Timedelta(days=1), periods=31, freq="D")
        )
        hit = np.flatnonzero(window.eq(1))
        first = (
            int(hit[0]) if len(hit) and window.iloc[: hit[0]].notna().all() else np.nan
        )
        onset_rows.append(
            {
                "issue_utc": date,
                "first_wet_interval_start_lead_days": first,
                "known_onset_status_days": int(window.notna().sum()),
            }
        )
    pd.DataFrame(onset_rows).to_csv(out / "development_time_to_onset.csv", index=False)


def develop(root: Path, settings: dict) -> dict:
    """Explore eligible development winters and freeze one lead per primary test."""
    inputs = _inputs_signature(root, settings)
    snow, features, issues, offset = _observations(root, settings)
    development, holdout = _winter_split(root, settings)
    out = root / "development"
    out.mkdir(exist_ok=True)
    dates, winters, months = _dates(issues, offset, development)
    wave = features["51101"]["wave_height_change_m"]
    threshold = wave.reindex(dates).quantile(settings["pop_quantile"])
    pops = pop_dates(wave, threshold, settings["pop_episode_gap_days"])
    leads = range(settings["maximum_lag_days"] + 1)
    labels = _labels(snow, issues, settings, leads)
    events = _event_grid(labels, dates)
    curve = lag_curve(events, pops, winters, months, settings)
    eligible = curve.loc[curve["matched_pops"].ge(settings["minimum_matched_pops"])]
    lag_lead = int(eligible["risk_difference"].idxmax())
    curve.to_csv(out / "development_lag.csv")
    _lag_diagnostics(
        root, out, settings, snow, issues, dates, winters, months, pops, labels
    )
    selection = {
        "clock_offset_hours": offset,
        "development_winters": development,
        "reserved_winters": holdout,
        "association_lead_days": lag_lead,
        "association_threshold_m": threshold,
    }
    forecasts = []
    for lead, label in labels.items():
        cases = forecast_cases(
            features, label, selection, settings, lead, development, expanded=False
        )
        usable = cases[["climatology", "51101", "event"]].dropna()
        improvement = (usable.climatology - usable.event) ** 2 - (
            usable["51101"] - usable.event
        ) ** 2
        forecasts.append(
            {
                "lead_days": lead,
                "paired_cases": len(usable),
                "brier_improvement": improvement.mean(),
            }
        )
    score = pd.DataFrame(forecasts).set_index("lead_days")
    score.to_csv(out / "development_forecast_leads.csv")
    selection.update(
        {
            "forecast_lead_days": int(score["brier_improvement"].idxmax()),
            "settings": settings,
            "input_sha256": inputs,
            "base_git_revision": subprocess.check_output(
                ["git", "rev-parse", "HEAD"], cwd=REPO, text=True
            ).strip(),
        }
    )
    write_json(out / "selection.json", selection)
    return selection


def _errors(cases: pd.DataFrame) -> pd.DataFrame:
    columns = ["amount_inches", "climatology_amount_inches", "51101_amount_inches"]
    paired = cases[columns].dropna()
    result = []
    for name in columns[1:]:
        residual = paired[name] - paired["amount_inches"]
        result.append(
            {
                "model": name,
                "paired_cases": len(residual),
                "mae_inches": residual.abs().mean(),
                "rmse_inches": np.sqrt(residual.pow(2).mean()),
                "bias_inches": residual.mean(),
                "correlation": paired[name].corr(paired["amount_inches"]),
            }
        )
    return pd.DataFrame(result)


def verify(root: Path, settings: dict) -> None:
    """Check the frozen design and score only the selected leads on reserved winters."""
    frozen_path = root / "development" / "selection.json"
    selection = read_json(frozen_path)
    if selection["settings"] != settings or selection[
        "input_sha256"
    ] != _inputs_signature(root, settings):
        raise ValueError(
            "Inputs or methods changed since lead selection. Preserve the run and review the design."
        )
    snow, features, issues, offset = _observations(root, settings)
    out = root / "verification"
    out.mkdir(exist_ok=True)
    dates, years, months = _dates(issues, offset, selection["reserved_winters"])
    lag_lead = selection["association_lead_days"]
    wave = features["51101"]["wave_height_change_m"]
    pops = pop_dates(
        wave, selection["association_threshold_m"], settings["pop_episode_gap_days"]
    )
    events = _event_grid(_labels(snow, issues, settings, [lag_lead]), dates)
    association = lag_curve(events, pops, years, months, settings)
    association.to_csv(out / "association.csv")
    by_winter = []
    for winter in np.unique(years):
        select = years == winter
        result = lag_curve(
            events.iloc[select],
            pops,
            years[select],
            months[select],
            settings,
            replicates=0,
        )
        by_winter.append(result.assign(winter=winter))
    pd.concat(by_winter).to_csv(out / "association_by_winter.csv")
    lead = selection["forecast_lead_days"]
    label = _labels(snow, issues, settings, [lead])[lead]
    cases = forecast_cases(
        features,
        label,
        selection,
        settings,
        lead,
        selection["reserved_winters"],
        expanded=True,
    )
    pd.DataFrame(cases.attrs.pop("coefficients")).to_csv(
        out / "model_coefficients.csv", index=False
    )
    cases.to_parquet(out / "forecast_cases.parquet")
    cases.to_csv(out / "forecast_cases.csv")
    scores = score_forecasts(cases, settings)
    scores.to_csv(out / "forecast_skill.csv", index=False)
    assessment = []
    for block in settings["sensitivity_block_days"]:
        altered = settings | {"bootstrap_block_days": block}
        lag = lag_curve(events, pops, years, months, altered)
        comparison = score_forecasts(cases, altered)
        lag.assign(block_days=block).to_csv(out / f"association_block_{block}.csv")
        assessment.append(comparison.assign(block_days=block))
    pd.concat(assessment, ignore_index=True).to_csv(
        out / "forecast_block_sensitivity.csv", index=False
    )
    per_winter = [
        score_forecasts(case, settings).assign(winter=winter)
        for winter, case in cases.groupby("winter")
    ]
    pd.concat(per_winter, ignore_index=True).to_csv(
        out / "forecast_by_winter.csv", index=False
    )
    reliability(cases).to_csv(out / "reliability.csv", index=False)
    _errors(cases).to_csv(out / "amount_error.csv", index=False)
    delayed = {
        station: daily_features(
            pd.read_parquet(root / "processed" / f"{station}_hourly.parquet"),
            issues,
            settings["sensitivity_delay_hours"],
            settings["minimum_hour_bins"],
        )
        for station in settings["stations"]
    }
    delayed_cases = forecast_cases(
        delayed,
        label,
        selection,
        settings,
        lead,
        selection["reserved_winters"],
        expanded=True,
    )
    score_forecasts(delayed_cases, settings).to_csv(
        out / "forecast_delay_sensitivity.csv", index=False
    )
    event_cases = (
        events.rename(columns={lag_lead: "event"})
        .assign(pop=pops.reindex(dates))
        .dropna()
    )
    event_cases = event_cases.assign(
        outcome=np.select(
            [
                event_cases["event"].eq(1) & event_cases["pop"].eq(1),
                event_cases["event"].eq(1) & event_cases["pop"].eq(0),
                event_cases["event"].eq(0) & event_cases["pop"].eq(1),
            ],
            ["hit", "miss", "false_alarm"],
            default="correct_negative",
        )
    )
    event_cases.to_csv(out / "pop_cases.csv")
    write_json(
        out / "verification.json",
        {
            "frozen_selection_sha256": digest(frozen_path),
            "outputs": {
                path.name: digest(path)
                for path in sorted(out.iterdir())
                if path.is_file() and path.name != "verification.json"
            },
        },
    )


def main() -> None:
    """Run one auditable stage of the Phase 1 experiment."""
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=["acquire", "coverage", "develop", "verify"])
    cli.add_argument("--root", type=Path, default=Path("data/phase1"))
    cli.add_argument("--config", type=Path, default=REPO / "configs" / "phase1.json")
    args = cli.parse_args()
    settings = read_json(args.config)
    raw = args.root / "raw" / settings["end_date"]
    with threadpool_limits(limits=1):
        if args.stage == "acquire":
            acquire(raw, settings)
        elif args.stage == "coverage":
            verify_manifest(raw)
            prepare(args.root, settings)
        elif args.stage == "develop":
            if (args.root / "verification" / "verification.json").exists():
                raise ValueError(
                    "Reserved results already exist. Use a new experiment root for further development."
                )
            selected = develop(args.root, settings)
            print(
                f"Frozen leads: association {selected['association_lead_days']}, forecast {selected['forecast_lead_days']}"
            )
        else:
            verify(args.root, settings)
    print(f"Completed {args.stage} under {args.root}")


if __name__ == "__main__":
    main()
