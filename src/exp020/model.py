"""Censored logistic calibration (MET-020), buoy index (MET-021), scores."""

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, log_expit, logit

HALF = 0.05  # inches; half the gauge resolution
LEVELS = (np.arange(99) + 1) / 100


def harmonics(dates):
    """Return intercept, annual and semiannual terms for a DatetimeIndex."""
    angle = 2 * np.pi * np.asarray(dates.dayofyear) / 365.25
    waves = [f(m * angle) for m in (1, 2) for f in (np.sin, np.cos)]
    return np.column_stack([np.ones(len(dates)), *waves])


def _log_interval(total, loc, log_scale):
    """Log probability of a reading within 0.05 in, censored at zero."""
    scale = np.exp(log_scale)
    high = (np.sqrt(total + HALF) - loc) / scale
    low = (np.sqrt(np.maximum(total - HALF, 0)) - loc) / scale
    # F(high) - F(low), written to stay accurate in both tails.
    gap = np.maximum(high - low, 1e-12)
    inner = log_expit(high) + log_expit(-low) + np.log(-np.expm1(-gap))
    return np.where(total < HALF, log_expit(high), inner)


def fit(total, loc0, log_scale0, x, spread, penalty):
    """Fit location and scale corrections, shrunk toward the offsets.

    ``x`` holds standardized predictors, ``spread`` a standardized log spread.
    Returns (location coefficients with intercept first, scale coefficients).
    """
    design = np.column_stack([np.ones(len(total)), x])
    wide = np.column_stack([np.ones(len(total)), spread])
    p = design.shape[1]

    def loss(beta):
        loc = loc0 + design @ beta[:p]
        log_scale = log_scale0 + wide @ beta[p:]
        ridge = 0.5 * penalty * np.sum(beta**2)
        return -np.sum(_log_interval(total, loc, log_scale)) + ridge

    result = minimize(loss, np.zeros(p + wide.shape[1]), method="BFGS")
    return result.x[:p], result.x[p:]


def fit_climatology(total, dates):
    """Fit location and log scale as harmonics of the day of year."""
    basis = harmonics(dates)
    p = basis.shape[1]

    def loss(beta):
        return -np.sum(_log_interval(total, basis @ beta[:p], basis @ beta[p:]))

    start = np.zeros(2 * p)
    start[0], start[p] = np.sqrt(total).mean(), np.log(0.3)
    result = minimize(loss, start, method="BFGS")
    return result.x[:p], result.x[p:]


def exceed(loc, log_scale, amount):
    """Return P(total >= amount) in inches."""
    return expit((loc - np.sqrt(amount)) / np.exp(log_scale))


def quantiles(loc, log_scale, levels=LEVELS):
    """Return forecast quantiles in inches, shape (case, level)."""
    y = np.asarray(loc)[:, None] + np.exp(log_scale)[:, None] * logit(levels)
    return np.maximum(y, 0) ** 2


def pinball(q, total, levels):
    """Return the mean quantile loss over levels for each case."""
    miss = np.asarray(total)[:, None] - q
    return np.maximum(levels * miss, (levels - 1) * miss).mean(axis=1)


def crps(q, total):
    """Approximate CRPS in inches as twice the mean loss over 99 levels."""
    return 2 * pinball(q, total, LEVELS)


def ensemble_crps(members, total):
    """Return the exact CRPS of an equally weighted ensemble (case, member)."""
    m = np.sort(members, axis=1)
    n = m.shape[1]
    weight = 2 * np.arange(1, n + 1) - n - 1
    spread = (m * weight).sum(axis=1) / n**2
    return np.abs(m - np.asarray(total)[:, None]).mean(axis=1) - spread


def ridge_index(features, target, winters, penalties=(1, 10, 100, 1000, 10000)):
    """Choose a ridge penalty by leave-one-winter-out error and return the fit.

    ``features`` are standardized with missing values at zero (MET-021).
    """

    def solve(x, y, lam):
        return np.linalg.solve(x.T @ x + lam * np.eye(x.shape[1]), x.T @ y)

    errors = []
    for lam in penalties:
        sse = 0.0
        for w in np.unique(winters):
            out = winters == w
            coef = solve(features[~out], target[~out], lam)
            sse += np.sum((target[out] - features[out] @ coef) ** 2)
        errors.append(sse)
    best = penalties[int(np.argmin(errors))]
    return solve(features, target, best), best


def block_bootstrap(diff, dates, winters, draws=10_000, block=14, seed=20261227):
    """Resample mean paired differences in blocks within winters (MET-022).

    ``diff`` is (case, column) with missing values allowed. Returns the means
    and the resampled means, both ignoring missing values.
    """
    diff = np.asarray(diff, float).reshape(len(dates), -1)
    first = np.array([d.toordinal() for d in dates])
    starts = {w: first[winters == w].min() for w in np.unique(winters)}
    number = np.array([(o - starts[w]) // block for o, w in zip(first, winters)])
    rng = np.random.default_rng(seed)
    ok = ~np.isnan(diff)
    top = np.zeros((draws, diff.shape[1]))
    base = np.zeros((draws, diff.shape[1]))
    for w in starts:
        here = winters == w
        ids = np.unique(number[here])
        sums = np.array(
            [np.where(ok, diff, 0)[here & (number == b)].sum(0) for b in ids]
        )
        counts = np.array([ok[here & (number == b)].sum(0) for b in ids])
        weight = rng.multinomial(len(ids), np.full(len(ids), 1 / len(ids)), draws)
        top += weight @ sums
        base += weight @ counts
    with np.errstate(invalid="ignore"):
        return np.nanmean(diff, axis=0), top / base
