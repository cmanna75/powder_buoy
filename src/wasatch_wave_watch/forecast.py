"""Fit and evaluate issuance-aware Phase 1 forecast baselines."""

import numpy as np
import pandas as pd
from scipy.special import expit, logit
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from .dataset import station_dates, winter_year
from .lag import bootstrap_weights, pop_dates

MODEL_REFERENCE = {
    "pop": "climatology",
    "51101": "climatology",
    "51101_rich": "51101",
    "51001": "climatology",
    "hawaii": "51101",
    "alaska": "hawaii",
    "west_coast": "hawaii",
    "network": "51101",
    "network_boosted": "network",
}
RICH_FIELDS = (
    "wave_height_change_m",
    "wave_median_m",
    "wave_std_m",
    "dominant_period_s",
    "wave_direction_deg_sin",
    "wave_direction_deg_cos",
    "wind_speed_m_s",
    "wind_direction_deg_sin",
    "wind_direction_deg_cos",
    "pressure_hpa",
    "pressure_tendency_hpa",
)


def _seasonal(index: pd.DatetimeIndex, lead_days: int, offset: float) -> pd.DataFrame:
    angle = 2 * np.pi * (station_dates(index, offset).dayofyear + lead_days) / 365.2425
    return pd.DataFrame(
        {
            f"{function.__name__}{harmonic}": function(harmonic * angle)
            for harmonic in (1, 2)
            for function in (np.sin, np.cos)
        },
        index=index,
    )


def _logistic():
    return make_pipeline(
        SimpleImputer(strategy="median", add_indicator=True, keep_empty_features=True),
        StandardScaler(),
        LogisticRegression(alpha=1.0, max_iter=300),
    )


def _model_features(
    features: dict[str, pd.DataFrame],
) -> dict[str, tuple[pd.DataFrame, pd.Series]]:
    changes = pd.concat(
        {
            station: values["wave_height_change_m"]
            for station, values in features.items()
        },
        axis=1,
    )
    variables = {}
    for station, values in features.items():
        fields = list(RICH_FIELDS)
        if station == "51101":
            fields += [
                "swell_height_m",
                "swell_period_s",
                "swell_direction_deg_sin",
                "swell_direction_deg_cos",
                "wind_wave_height_m",
                "wind_wave_period_s",
            ]
        recent = values[fields].assign(
            wave_change_two_days_ago_m=values["wave_height_change_m"].shift(2)
        )
        variables[station] = recent.add_prefix(f"{station}_")
    result = {
        station: (changes[[station]], changes[station].notna())
        for station in ("51101", "51001")
    }
    groups = {
        "51101_rich": ["51101"],
        "hawaii": ["51101", "51001"],
        "alaska": ["51101", "51001", "46001"],
        "west_coast": ["51101", "51001", "46005", "46050", "46059"],
        "network": list(features),
    }
    for name, stations in groups.items():
        radar = pd.concat([variables[station] for station in stations], axis=1)
        for station in stations[1:]:
            radar[f"{station}_minus_51101_wave_change_m"] = (
                changes[station] - changes["51101"]
            )
        result[name] = (radar, changes[stations].notna().any(axis=1))
    result["network_boosted"] = result["network"]
    return result


def _frequency_adjusted(climate: pd.Series, y: pd.Series, pop: pd.Series) -> pd.Series:
    result = pd.Series(np.nan, index=pop.index)
    for state in (0, 1):
        dates = y.index.intersection(pop.index[pop.eq(state)])
        predicted = climate.loc[dates].mean()
        if len(dates):
            # Shrink the observed group rate toward its climatological expectation.
            observed = (y.loc[dates].sum() + 10 * predicted) / (len(dates) + 10)
            shift = logit(np.clip(observed, 0.001, 0.999)) - logit(
                np.clip(predicted, 0.001, 0.999)
            )
            current = pop.index[pop.eq(state)]
            result.loc[current] = expit(logit(climate.loc[current]) + shift)
    return result


def forecast_cases(
    features: dict[str, pd.DataFrame],
    labels: pd.DataFrame,
    selection: dict,
    settings: dict,
    lead: int,
    test_winters: list[int],
    *,
    expanded: bool,
) -> pd.DataFrame:
    """Train MET-004 models on prior winters and archive each verified forecast."""
    issue = labels.index
    offset = selection["clock_offset_hours"]
    local = station_dates(issue, offset)
    winters = winter_year(local)
    in_season = local.month.isin([11, 12, 1, 2, 3])
    development = np.isin(winters, selection["development_winters"])
    wave = features["51101"]["wave_height_change_m"]
    verification_delay = pd.Timedelta(hours=settings["verification_delay_hours"])
    seasonal = _seasonal(issue, lead, offset)
    model_inputs = (
        _model_features(features)
        if expanded
        else {"51101": (wave.to_frame(), wave.notna())}
    )
    sample_fields = ["station_eligible"]
    records = []
    coefficients = []
    for winter in test_winters:
        preceding = [year for year in selection["development_winters"] if year < winter]
        if len(preceding) < settings["minimum_training_winters"]:
            continue
        evaluation = issue[(winters == winter) & in_season]
        starts = evaluation.min()
        known = labels["target_end_utc"] + verification_delay <= starts
        train = issue[development & in_season & known & labels["event"].notna()]
        if labels.loc[train, "event"].nunique() < 2:
            continue
        y = labels.loc[train, "event"]
        climate_model = _logistic().fit(seasonal.loc[train], y)
        climate_dates = train.union(evaluation)
        climate = pd.Series(
            climate_model.predict_proba(seasonal.loc[climate_dates])[:, 1],
            index=climate_dates,
        )
        result = labels.loc[evaluation].assign(
            winter=winter,
            lead_days=lead,
            climatology=climate.loc[evaluation],
            station_eligible=wave.reindex(evaluation).notna(),
        )
        threshold = wave.loc[train].quantile(settings["pop_quantile"])
        pops = pop_dates(wave, threshold, settings["pop_episode_gap_days"])
        result["pop"] = _frequency_adjusted(climate, y, pops.reindex(climate_dates))
        result["observed_pop_signal"] = pops.reindex(evaluation)
        result["training_pop_threshold_m"] = threshold
        result["last_training_issue_utc"] = train.max()
        result["last_training_target_available_utc"] = (
            labels.loc[train, "target_end_utc"].max() + verification_delay
        )
        for model_name, (inputs, available) in model_inputs.items():
            frame = seasonal.join(inputs)
            fit_dates = train[
                available.reindex(train).fillna(False).to_numpy(dtype=bool)
            ]
            predict_dates = evaluation[
                available.reindex(evaluation).fillna(False).to_numpy(dtype=bool)
            ]
            result[model_name] = np.nan
            if not len(predict_dates) or y.reindex(fit_dates).nunique() < 2:
                continue
            if model_name == "network_boosted":
                model = HistGradientBoostingClassifier(
                    max_iter=80,
                    max_leaf_nodes=7,
                    min_samples_leaf=30,
                    l2_regularization=2.0,
                    early_stopping=False,
                    random_state=settings["seed"],
                )
            else:
                model = _logistic()
            model.fit(frame.loc[fit_dates], y.loc[fit_dates])
            result.loc[predict_dates, model_name] = model.predict_proba(
                frame.loc[predict_dates]
            )[:, 1]
            if model_name != "network_boosted":
                for field, fill, center, scale, weight in _model_parameters(
                    model, frame.columns
                ):
                    coefficients.append(
                        {
                            "winter": winter,
                            "lead_days": lead,
                            "model": model_name,
                            "feature": field,
                            "imputation": fill,
                            "center": center,
                            "scale": scale,
                            "weight": weight,
                        }
                    )
        for field, fill, center, scale, weight in _model_parameters(
            climate_model, seasonal.columns
        ):
            coefficients.append(
                {
                    "winter": winter,
                    "lead_days": lead,
                    "model": "climatology",
                    "feature": field,
                    "imputation": fill,
                    "center": center,
                    "scale": scale,
                    "weight": weight,
                }
            )
        if expanded:
            amount = labels.loc[train, "amount_inches"]
            mean = Ridge(alpha=1.0).fit(seasonal.loc[train], amount)
            result["climatology_amount_inches"] = np.maximum(
                0, mean.predict(seasonal.loc[evaluation])
            )
            predictors = seasonal.join(wave)
            wave_train = train[wave.loc[train].notna().to_numpy()]
            wave_test = evaluation[wave.loc[evaluation].notna().to_numpy()]
            if len(wave_test) and len(wave_train):
                regression = make_pipeline(StandardScaler(), Ridge(alpha=1.0))
                regression.fit(predictors.loc[wave_train], amount.loc[wave_train])
                result.loc[wave_test, "51101_amount_inches"] = np.maximum(
                    0, regression.predict(predictors.loc[wave_test])
                )
        records.append(result)
    if not records:
        raise ValueError(f"No walk-forward forecast cases for lead {lead}")
    frame = pd.concat(records)
    frame[sample_fields] = frame[sample_fields].astype(bool)
    frame.attrs["coefficients"] = coefficients
    return frame


def _model_parameters(model, columns) -> list[tuple]:
    imputer, scaler, classifier = (
        model.steps[0][1],
        model.steps[1][1],
        model.steps[2][1],
    )
    missingness = np.full(len(imputer.indicator_.features_), np.nan)
    fills = np.r_[imputer.statistics_, missingness]
    return [
        ("intercept", np.nan, 0.0, 1.0, classifier.intercept_[0]),
        *zip(
            imputer.get_feature_names_out(columns),
            fills,
            scaler.mean_,
            scaler.scale_,
            classifier.coef_[0],
        ),
    ]


def _interval(diff: pd.Series, weights: np.ndarray) -> tuple[float, float]:
    valid = diff.notna().to_numpy()
    counts = weights @ valid
    if not (counts > 0).any():
        return np.nan, np.nan
    samples = (weights @ diff.fillna(0).to_numpy())[counts > 0] / counts[counts > 0]
    return tuple(np.quantile(samples, [0.025, 0.975]))


def score_forecasts(cases: pd.DataFrame, settings: dict) -> pd.DataFrame:
    """Compute MET-004 paired skills on identical issue dates and targets."""
    weights = bootstrap_weights(
        cases["winter"].to_numpy(),
        settings["bootstrap_replicates"],
        settings["bootstrap_block_days"],
        settings["seed"],
    )
    known = cases["event"].notna()
    results = []
    for candidate, reference in MODEL_REFERENCE.items():
        if candidate not in cases or reference not in cases:
            continue
        available = known & cases[candidate].notna() & cases[reference].notna()
        observed = cases["event"].where(available)
        preds = cases[candidate]
        loss = (preds - observed) ** 2
        baseline = (cases[reference] - observed) ** 2
        improvement = baseline - loss
        low, high = _interval(improvement, weights)
        alerts = preds.ge(0.5) & available
        hits = (alerts & observed.eq(1)).sum()
        false_alarms = (alerts & observed.eq(0)).sum()
        misses = (~alerts & observed.eq(1)).sum()
        non_events = observed.eq(0).sum()
        both_outcomes = observed.nunique() == 2
        results.append(
            {
                "model": candidate,
                "reference": reference,
                "paired_cases": available.sum(),
                "known_targets": known.sum(),
                "available_forecasts": cases[candidate].notna().sum(),
                "event_rate": observed.mean(),
                "brier": loss.mean(),
                "reference_brier": baseline.mean(),
                "improvement": improvement.mean(),
                "ci_low": low,
                "ci_high": high,
                "brier_skill": improvement.mean() / baseline.mean()
                if baseline.mean() > 0
                else np.nan,
                "hits_at_0_5": hits,
                "misses_at_0_5": misses,
                "false_alarms_at_0_5": false_alarms,
                "detection_rate": hits / (hits + misses) if hits + misses else np.nan,
                "false_alarm_rate": false_alarms / non_events if non_events else np.nan,
                "precision_at_0_5": hits / (hits + false_alarms)
                if hits + false_alarms
                else np.nan,
                "roc_auc": roc_auc_score(observed[available], preds[available])
                if both_outcomes
                else np.nan,
                "average_precision": average_precision_score(
                    observed[available], preds[available]
                )
                if both_outcomes
                else np.nan,
            }
        )
    return pd.DataFrame(results)


def reliability(cases: pd.DataFrame) -> pd.DataFrame:
    """Summarize probability bins with observed frequencies and sample counts."""
    data = []
    models = ["climatology", *MODEL_REFERENCE]
    for model in models:
        if model not in cases:
            continue
        verified = cases[[model, "event"]].dropna()
        bins = pd.cut(verified[model], np.linspace(0, 1, 11), include_lowest=True)
        groups = verified.groupby(bins, observed=True).agg(
            forecast_mean=(model, "mean"),
            observed_rate=("event", "mean"),
            cases=("event", "count"),
        )
        data.append(groups.reset_index(drop=True).assign(model=model))
    return pd.concat(data, ignore_index=True)
