"""Matched risk differences with a winter re-pairing null (MET-006)."""

import numpy as np

SEASON = 151


def pair_sums(onset, hot, outcome):
    """Score every buoy winter against every snow winter.

    Parameters
    ----------
    onset, hot : ndarray, shape (winters, 151)
        Pop onsets and pop days; ``hot`` also masks unusable control days.
    outcome : ndarray, shape (winters, 151, lags)
        Outcome by snow winter, issue day and lag. NaN is missing.

    Returns
    -------
    total, count, treated : ndarray, shape (winters, winters, lags)
        Summed pop-minus-control differences, valid pops, and summed outcomes on pops.
    """
    n_w, _, n_l = outcome.shape
    total, count, treated = (np.zeros((n_w, n_w, n_l)) for _ in range(3))
    filled = np.nan_to_num(outcome)
    valid = ~np.isnan(outcome)
    day = np.arange(SEASON)
    for i in range(n_w):
        near = hot[i].copy()
        for k in (1, 2, 3):
            near[k:] |= hot[i][:-k]
        for d in np.flatnonzero(onset[i]):
            c = (~near) & (np.abs(day - d) <= 30)
            n = valid[:, c].sum(1)
            mean = filled[:, c].sum(1) / np.maximum(n, 1)
            ok = valid[:, d] & (n >= 5)
            total[i] += np.where(ok, filled[:, d] - mean, 0)
            treated[i] += np.where(ok, filled[:, d], 0)
            count[i] += ok
    return total, count, treated


def shuffle_test(onset, hot, outcome, n_perm=10_000, seed=20261227):
    """Return RD by lag, with pointwise and scan-wide one-sided p-values."""
    total, count, treated = pair_sums(onset, hot, outcome)
    n_w = len(onset)
    own = np.arange(n_w)
    rng = np.random.default_rng(seed)

    def rd(perm):
        return total[own, perm].sum(0) / count[own, perm].sum(0)

    observed = rd(own)
    null = np.array([rd(rng.permutation(n_w)) for _ in range(n_perm)])
    mean, sd = null.mean(0), null.std(0)
    z, z_null = (observed - mean) / sd, (null - mean) / sd
    n = count[own, own].sum(0)
    rate = treated[own, own].sum(0) / n
    return {
        "rd": observed,
        "z": z,
        "null_mean": mean,
        "null_sd": sd,
        "null_lo": np.quantile(null, 0.025, axis=0),
        "null_hi": np.quantile(null, 0.975, axis=0),
        "p_point": (1 + (null >= observed - 1e-12).sum(0)) / (n_perm + 1),
        "p_scan": (1 + (z_null.max(1)[:, None] >= z).sum(0)) / (n_perm + 1),
        "n_pops": n,
        "pop_rate": rate,
        "control_rate": rate - observed,
        "by_winter": total[own, own] / np.maximum(count[own, own], 1),
    }


def holm(p):
    """Return Holm-adjusted p-values."""
    p = np.asarray(p, float)
    order = np.argsort(p)
    adjusted = np.maximum.accumulate(p[order] * (len(p) - np.arange(len(p))))
    out = np.empty_like(p)
    out[order] = np.minimum(adjusted, 1)
    return out
