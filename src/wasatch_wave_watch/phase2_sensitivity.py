"""Test MET-011 shrunk buoy corrections to the calibrated GEFS probability."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit, logit
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from .phase2 import WEST, _model_fields, _study_rows, predict_cases, score
from .sources import read_json, write_json

PENALTIES = (0.1, 0.5, 2.0, 8.0)


def _adjust(train: pd.DataFrame, test: pd.DataFrame, penalty: float) -> pd.Series:
    fields = list(_model_fields(WEST))
    coverage = [f"{station}_wave_height_change_m" for station in WEST]
    eligible = train.loc[train[coverage].notna().any(axis=1) & train.event.notna()]
    issue = test.loc[test[coverage].notna().any(axis=1)]
    corrected = test.gefs_calibrated.copy()
    if issue.empty or eligible.empty:
        return corrected
    transform = make_pipeline(
        SimpleImputer(strategy="median", keep_empty_features=True), StandardScaler()
    )
    x = transform.fit_transform(eligible[fields])
    offset = logit(eligible.gefs_calibrated.clip(1e-6, 1 - 1e-6).to_numpy())
    outcome = eligible.event.to_numpy()

    def objective(beta):
        linear = offset + x @ beta
        losses = np.logaddexp(0, linear) - outcome * linear
        value = losses.mean() + penalty * (beta @ beta) / 2
        gradient = x.T @ (expit(linear) - outcome) / len(x) + penalty * beta
        return value, gradient

    fit = minimize(objective, np.zeros(x.shape[1]), jac=True, method="L-BFGS-B")
    if not fit.success:
        raise ValueError(f"Offset model failed to converge: {fit.message}")
    corrected.loc[issue.index] = expit(
        logit(issue.gefs_calibrated.clip(1e-6, 1 - 1e-6))
        + transform.transform(issue[fields]) @ fit.x
    )
    return corrected


def _by_lead(train: pd.DataFrame, cases: pd.DataFrame, penalty: float) -> pd.Series:
    return pd.concat(
        [
            _adjust(train.loc[train.lead_days.eq(lead)], group, penalty)
            for lead, group in cases.groupby("lead_days")
        ]
    )


def run(root: Path, processed: Path, settings: dict) -> None:
    """Select shrinkage on development folds and evaluate it on the earlier pilot comparison."""
    rows = _study_rows(root, processed, settings)
    earlier = rows.loc[rows.winter.le(settings["development_end"])]
    history = pd.concat(
        [
            predict_cases(
                earlier.loc[earlier.winter.lt(winter)],
                earlier.loc[earlier.winter.eq(winter)],
                settings,
            )
            for winter in range(
                settings["winter_start"] + 1, settings["development_end"] + 1
            )
        ],
        ignore_index=True,
    )
    choices = []
    for penalty in PENALTIES:
        differences = []
        for winter in sorted(history.winter.unique())[1:]:
            train = history.loc[history.winter.lt(winter)]
            test = history.loc[history.winter.eq(winter)]
            alternative = _by_lead(train, test, penalty)
            differences.append(
                (test.gefs_calibrated - test.event) ** 2
                - (alternative - test.event) ** 2
            )
        choices.append(
            {
                "penalty": penalty,
                "development_brier_gain": pd.concat(differences).mean(),
            }
        )
    results = pd.DataFrame(choices)
    selected = results.iloc[results.development_brier_gain.argmax()]
    test = pd.read_parquet(
        root / "verification" / "forecast_cases.parquet"
    ).reset_index(drop=True)
    test["anchored_west"] = (
        _by_lead(history, test, selected.penalty)
        if selected.development_brier_gain > 0
        else test.gefs_calibrated
    )
    out = root / "sensitivity"
    out.mkdir(exist_ok=True)
    results.to_csv(out / "development_penalties.csv", index=False)
    score(test, settings, {"anchored_west": "gefs_calibrated"}).to_csv(
        out / "anchored_skill.csv", index=False
    )
    test[
        [
            "issue_utc",
            "lead_days",
            "winter",
            "event",
            "gefs_calibrated",
            "anchored_west",
        ]
    ].to_csv(out / "cases.csv", index=False)
    available = test.loc[
        test["46050_wave_height_change_m"].notna() & test.event.notna()
    ]
    delta = (available.weather - available.event) ** 2 - (
        available.weather_oregon - available.event
    ) ** 2
    write_json(
        out / "selection.json",
        {
            "selected_penalty": float(selected.penalty)
            if selected.development_brier_gain > 0
            else None,
            "oregon_available_dates": int(available.issue_utc.nunique()),
            "oregon_complete_case_brier_gain": float(delta.mean()),
        },
    )


def main() -> None:
    """Run the exploratory buoy residual correction."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("data/phase2"))
    parser.add_argument(
        "--processed", type=Path, default=Path("data/phase1_corrected/processed")
    )
    parser.add_argument("--config", type=Path, default=Path("configs/phase2.json"))
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        run(args.root, args.processed, read_json(args.config))


if __name__ == "__main__":
    main()
