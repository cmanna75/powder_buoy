"""Climatology plus ridge-on-residual probability forecasts (MET-007)."""

import numpy as np
from sklearn.linear_model import LogisticRegression

PENALTIES = (0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0)


def season_basis(day):
    """Return [1, s, s^2] with s the day of season scaled to [-1, 1]."""
    s = (np.asarray(day, float) - 75) / 75
    return np.column_stack([np.ones_like(s), s, s**2])


def climatology(day, y, day_new):
    """Fit logit(p) quadratic in day of season and predict new days."""
    model = LogisticRegression(C=1e4, max_iter=1000)
    model.fit(season_basis(day)[:, 1:], y)
    return (
        model.predict_proba(season_basis(day)[:, 1:])[:, 1],
        model.predict_proba(season_basis(day_new)[:, 1:])[:, 1],
    )


def standardize(x, day, x_new, day_new):
    """Remove the training seasonal mean and scale; missing becomes zero."""
    basis, basis_new = season_basis(day), season_basis(day_new)
    out, out_new = np.zeros_like(x), np.zeros_like(x_new)
    for j in range(x.shape[1]):
        ok = np.isfinite(x[:, j])
        if ok.sum() < 100:
            continue
        beta = np.linalg.lstsq(basis[ok], x[ok, j], rcond=None)[0]
        res, res_new = x[:, j] - basis @ beta, x_new[:, j] - basis_new @ beta
        sd = res[ok].std()
        if sd > 0:
            out[:, j] = np.nan_to_num(res / sd)
            out_new[:, j] = np.nan_to_num(res_new / sd)
    return out, out_new


def ridge(z, target, z_new, penalty):
    """Solve (Z'Z/n + penalty I) b = Z'target/n for each target column."""
    n = len(z)
    gram = z.T @ z / n + penalty * np.eye(z.shape[1])
    return z_new @ np.linalg.solve(gram, z.T @ target / n)


def paired_summary(improvement, winters, alpha=0.05):
    """Average daily improvement by winter, then give a t interval over winters."""
    from scipy import stats

    means = np.array(
        [np.nanmean(improvement[winters == w]) for w in np.unique(winters)]
    )
    m, se = means.mean(), means.std(ddof=1) / np.sqrt(len(means))
    half = stats.t.ppf(1 - alpha / 2, len(means) - 1) * se
    return {
        "mean": m,
        "lo": m - half,
        "hi": m + half,
        "p_two_sided": 2 * stats.t.sf(abs(m / se), len(means) - 1),
        "winters_better": int((means > 0).sum()),
        "n_winters": len(means),
    }
