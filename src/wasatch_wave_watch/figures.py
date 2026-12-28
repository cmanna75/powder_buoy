"""Render scientific figures directly from the archived Phase 1 tables."""

import argparse
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
from matplotlib import pyplot as plt  # noqa: E402


def _save(figure, output, name):
    figure.tight_layout()
    figure.savefig(output / f"{name}.png", dpi=160, bbox_inches="tight")
    plt.close(figure)


def render(root: Path) -> None:
    """Build coverage, lag, skill, calibration, and case-study figures."""
    output = root / "figures"
    output.mkdir(exist_ok=True)
    coverage = pd.read_csv(root / "processed" / "coverage.csv", index_col="winter").loc[
        2008:2026
    ]
    coverage = coverage[
        ["51101", "51001", "46001", "46005", "46050", "46059", "Snowbird"]
    ].div(coverage["scheduled"], axis=0)
    figure, ax = plt.subplots(figsize=(8.0, 5.4))
    panel = ax.imshow(coverage, aspect="auto", vmin=0, vmax=1, cmap="viridis")
    ax.set_xticks(range(len(coverage.columns)), coverage.columns)
    ax.set_yticks(range(len(coverage.index)), coverage.index)
    ax.set_title("Usable daily coverage in the November–March issue season")
    figure.colorbar(panel, ax=ax, label="Fraction of scheduled dates")
    _save(figure, output, "coverage")

    lag = pd.read_csv(root / "development" / "development_lag.csv")
    check = pd.read_csv(root / "verification" / "association.csv").iloc[0]
    figure, ax = plt.subplots(figsize=(8.0, 4.4))
    ax.fill_between(
        lag.lead_days,
        100 * lag.scan_low,
        100 * lag.scan_high,
        alpha=0.19,
        color="#216b86",
        label="Development 95% simultaneous band",
    )
    ax.plot(
        lag.lead_days, 100 * lag.risk_difference, color="#216b86", label="Development"
    )
    ax.errorbar(
        check.lead_days,
        100 * check.risk_difference,
        yerr=[
            [100 * max(0, check.risk_difference - check.pointwise_low)],
            [100 * max(0, check.pointwise_high - check.risk_difference)],
        ],
        fmt="o",
        color="#a34720",
        capsize=3,
        label="Reserved winters, 95% interval",
    )
    ax.axhline(0, color="#333333", linewidth=0.8)
    ax.set(
        xlabel="Lag after the buoy pop (days)",
        ylabel="Storm risk difference (percentage points)",
    )
    ax.legend()
    _save(figure, output, "lag")

    scores = pd.read_csv(root / "verification" / "forecast_skill.csv").dropna(
        subset=["improvement", "ci_low", "ci_high"]
    )
    figure, ax = plt.subplots(figsize=(8.6, 4.8))
    y = np.arange(len(scores))
    ax.errorbar(
        scores.improvement,
        y,
        xerr=[
            (scores.improvement - scores.ci_low).clip(lower=0),
            (scores.ci_high - scores.improvement).clip(lower=0),
        ],
        fmt="o",
        color="#216b86",
        capsize=3,
    )
    ax.set_yticks(
        y,
        [
            f"{model} vs. {reference} (n={count})"
            for model, reference, count in zip(
                scores.model, scores.reference, scores.paired_cases
            )
        ],
    )
    ax.invert_yaxis()
    ax.axvline(0, color="#333333", linewidth=0.8)
    ax.set(
        xlabel="Paired Brier score improvement",
        title="Reserved winters and 95% block intervals",
    )
    _save(figure, output, "forecast_skill")

    reliability = pd.read_csv(root / "verification" / "reliability.csv")
    figure, ax = plt.subplots(figsize=(5.7, 5.1))
    ax.plot([0, 1], [0, 1], color="#9fa5a5", linewidth=1)
    for model in ("climatology", "51101", "network"):
        bins = reliability.loc[reliability.model.eq(model)]
        ax.plot(bins.forecast_mean, bins.observed_rate, marker="o", label=model)
        for item in bins.itertuples():
            ax.annotate(
                str(item.cases),
                (item.forecast_mean, item.observed_rate),
                xytext=(4, 4),
                textcoords="offset points",
                fontsize=7,
            )
    ax.set(
        xlim=(0, 1),
        ylim=(0, 1),
        xlabel="Mean forecast probability",
        ylabel="Observed storm frequency",
        title="Calibration in the reserved winters",
    )
    ax.legend()
    _save(figure, output, "reliability")

    cases = pd.read_csv(
        root / "verification" / "pop_cases.csv", parse_dates=["issue_utc"]
    )
    wave = pd.read_parquet(root / "processed" / "51101_daily.parquet")["wave_median_m"]
    snow = pd.read_parquet(root / "processed" / "snowbird_daily.parquet").set_index(
        "interval_end_utc"
    )
    available = cases.loc[cases.outcome.isin(["hit", "miss", "false_alarm"])]
    examples = available.drop_duplicates("outcome").sort_values("outcome")
    if len(examples):
        figure, panels = plt.subplots(
            len(examples), 1, figsize=(8.4, 2.7 * len(examples)), squeeze=False
        )
        for ax, example in zip(panels[:, 0], examples.itertuples()):
            issue = example.issue_utc
            start = issue + pd.Timedelta(days=int(check.lead_days))
            end = start + pd.Timedelta(days=2)
            sample = slice(issue - pd.Timedelta(days=3), end + pd.Timedelta(days=2))
            wave.loc[sample].plot(ax=ax, color="#216b86")
            ax.set(
                ylabel="Wave height (m)",
                title=f"{example.outcome.replace('_', ' ').title()} · {issue.date()}",
            )
            ax.axvline(issue, color="#333333", linestyle=":")
            ax.axvspan(start, end, color="#a34720", alpha=0.12)
            precip = ax.twinx()
            rain = snow.loc[sample, "precipitation_increment_inches"]
            precip.bar(rain.index, rain, width=0.45, color="#a34720", alpha=0.55)
            precip.set_ylabel("Precipitation (in)")
        _save(figure, output, "case_timelines")


def main() -> None:
    """Render the archived study figures."""
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", type=Path, default=Path("data/phase1"))
    render(cli.parse_args().root)


if __name__ == "__main__":
    main()
