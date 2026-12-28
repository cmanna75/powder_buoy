"""Estimate season-matched risk differences and their blocked uncertainty."""

import numpy as np
import pandas as pd


def pop_dates(wave_change: pd.Series, threshold: float, gap: int) -> pd.Series:
    """Find MET-002 episode onsets from past eligible wave changes only."""
    above = wave_change.gt(threshold).astype(float).where(wave_change.notna())
    previous = above.shift().rolling(gap, min_periods=gap).max()
    onset = (above.eq(1) & previous.eq(0)).astype(float)
    return onset.where(above.notna() & (above.eq(0) | previous.notna()))


def bootstrap_weights(
    winters: np.ndarray, replicates: int, block_length: int, seed: int
) -> np.ndarray:
    """Resample circular daily blocks separately within each winter."""
    rng = np.random.default_rng(seed)
    weights = np.zeros((replicates, len(winters)), dtype=np.float64)
    if not replicates:
        return weights
    for winter in np.unique(winters):
        indices = np.flatnonzero(winters == winter)
        size = len(indices)
        block = min(block_length, size)
        starts = rng.integers(size, size=(replicates, (size + block - 1) // block))
        draws = ((starts[..., None] + np.arange(block)) % size).reshape(replicates, -1)
        np.add.at(
            weights, (np.arange(replicates)[:, None], indices[draws[:, :size]]), 1
        )
    return weights


def _risk_difference(
    events: np.ndarray,
    popped: np.ndarray,
    controls: np.ndarray,
    strata: np.ndarray,
    weights: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    # The first row of weights represents the original, unresampled dates.
    weighted_rd = np.zeros((len(weights), events.shape[1]))
    matched = np.zeros_like(weighted_rd)
    control_count = np.zeros(events.shape[1])
    for stratum in np.unique(strata):
        use = strata == stratum
        observed = events[use]
        usable = np.isfinite(observed)
        wet = observed == 1
        cases = usable & popped[use, None]
        reference = usable & controls[use, None]
        counts = weights[:, use] @ cases
        reference_counts = weights[:, use] @ reference
        case_events = weights[:, use] @ (cases & wet)
        reference_events = weights[:, use] @ (reference & wet)
        both = (counts > 0) & (reference_counts > 0)
        expected = (
            np.divide(
                reference_events,
                reference_counts,
                out=np.zeros_like(counts),
                where=both,
            )
            * counts
        )
        weighted_rd += np.where(both, case_events - expected, 0)
        matched += np.where(both, counts, 0)
        control_count += np.where(both[0], reference_counts[0], 0)
    effects = np.divide(
        weighted_rd, matched, out=np.full_like(weighted_rd, np.nan), where=matched > 0
    )
    return effects, matched[0], control_count


def lag_curve(
    events: pd.DataFrame,
    pops: pd.Series,
    winters: np.ndarray,
    months: np.ndarray,
    settings: dict,
    *,
    replicates: int | None = None,
) -> pd.DataFrame:
    """Estimate MET-003 risk differences and pointwise or simultaneous intervals."""
    replicates = settings["bootstrap_replicates"] if replicates is None else replicates
    popped = pops.reindex(events.index).eq(1)
    buffer = settings["control_buffer_days"]
    # The centered buffer belongs to descriptive matching, never to the forecast features.
    near_pop = pops.eq(1).rolling(2 * buffer + 1, center=True, min_periods=1).max()
    controls = pops.eq(0) & near_pop.eq(0)
    strata = winters * 100 + months
    weights = np.vstack(
        [
            np.ones(len(events)),
            bootstrap_weights(
                winters, replicates, settings["bootstrap_block_days"], settings["seed"]
            ),
        ]
    )
    estimates, total_pops, total_controls = _risk_difference(
        events.to_numpy(),
        popped.to_numpy(),
        controls.reindex(events.index).fillna(False).to_numpy(),
        strata,
        weights,
    )
    result = pd.DataFrame(
        {
            "risk_difference": estimates[0],
            "matched_pops": total_pops,
            "matched_controls": total_controls,
        },
        index=events.columns.rename("lead_days"),
    )
    if replicates:
        eligible = (total_pops >= settings["minimum_matched_pops"]) & np.isfinite(
            estimates[0]
        )
        columns = np.isfinite(estimates[1:]).any(axis=0)
        result[["pointwise_low", "pointwise_high", "scan_low", "scan_high"]] = np.nan
        if columns.any():
            result.loc[columns, ["pointwise_low", "pointwise_high"]] = np.nanquantile(
                estimates[1:, columns], [0.025, 0.975], axis=0
            ).T
        if eligible.any():
            differences = np.abs(estimates[1:, eligible] - estimates[0, eligible])
            complete_draws = np.isfinite(differences).all(axis=1)
            if complete_draws.any():
                radius = np.quantile(differences[complete_draws].max(axis=1), 0.95)
                result.loc[eligible, "scan_low"] = np.maximum(
                    -1, estimates[0, eligible] - radius
                )
                result.loc[eligible, "scan_high"] = np.minimum(
                    1, estimates[0, eligible] + radius
                )
    return result


def storm_onsets(amount: pd.Series, dry_days: int = 2) -> pd.Series:
    """Identify the first wet day after a confirmed dry separation."""
    prior_dry = amount.eq(0).astype(float).where(amount.notna()).shift()
    separated = prior_dry.rolling(dry_days, min_periods=dry_days).min()
    return (
        (amount.gt(0) & separated.eq(1))
        .astype(float)
        .where(amount.notna() & separated.notna())
    )
