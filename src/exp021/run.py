"""Nested winter cross-validation for EXP-021 (MET-024)."""

import json
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.ensemble import ExtraTreesRegressor, HistGradientBoostingRegressor
from sklearn.linear_model import Ridge

from ..exp002 import data as old
from ..exp020 import data as d20
from ..exp020 import model as m
from . import features as f

WINDOWS = {"1-3": (1, 3), "8-13": (8, 6), "14-20": (14, 7), "21-27": (21, 7)}
LONG = ("8-13", "14-20", "21-27")
PRIMARY = ("buoys", "climate", "everything")
SEED = 20261228


def models():
    """Return every candidate; ``None`` predicts climatology."""
    out = {"climatology": None}
    for a in (100, 1000, 10000):
        out[f"ridge_{a}"] = Ridge(alpha=a)
    for depth, rounds in ((2, 60), (3, 150)):
        out[f"boost_{depth}_{rounds}"] = HistGradientBoostingRegressor(
            max_depth=depth,
            max_iter=rounds,
            learning_rate=0.05,
            min_samples_leaf=60,
            l2_regularization=10,
            random_state=SEED,
        )
    for leaf in (30, 100):
        out[f"trees_{leaf}"] = ExtraTreesRegressor(
            60,
            min_samples_leaf=leaf,
            max_features=0.33,
            bootstrap=True,
            max_samples=0.5,
            random_state=SEED,
        )
    return out


def fit_predict(name, x, y, new):
    """Fit one candidate on rows with a target and predict new rows."""
    model = models()[name]
    if model is None:
        return np.zeros(len(new))
    ok = ~np.isnan(y)
    return model.fit(x[ok], y[ok]).predict(new)


def anomalies(total, dates, train):
    """Return sqrt totals minus a seasonal mean fitted on training rows."""
    y = np.sqrt(total)
    ok = train & ~np.isnan(y)
    basis = m.harmonics(dates)
    return y - basis @ np.linalg.lstsq(basis[ok], y[ok], rcond=None)[0]


def one_winter(x, total, dates, winters, held, names=None):
    """Predict one held-out winter with a model chosen inside the others.

    Returns the chosen name, the held-out anomaly and every prediction.
    """
    names = list(names or models())
    train = winters != held
    y = anomalies(total, dates, train)
    rest = np.unique(winters[train])
    folds = np.random.default_rng(SEED).permutation(len(rest)) % 5
    error = dict.fromkeys(names, 0.0)
    for k in range(5):
        out = np.isin(winters, rest[folds == k])
        fit = train & ~out
        for name in names:
            guess = fit_predict(name, x[fit], y[fit], x[out])
            error[name] += np.nansum((y[out] - guess) ** 2)
    best = min(error, key=error.get)
    here = winters == held
    guesses = {n: fit_predict(n, x[train], y[train], x[here]) for n in names}
    return best, y[here], guesses


def targets(dates):
    """Return total liquid in inches for each window."""
    inc = d20.increments()
    return {n: old.window_total(inc, dates, a, k) for n, (a, k) in WINDOWS.items()}


def sign_flip(gain, draws=100_000):
    """Return the one-sided sign-flip p-value for a mean above zero."""
    rng = np.random.default_rng(SEED)
    flips = rng.choice([-1.0, 1.0], (draws, len(gain)))
    return (1 + np.sum((flips @ gain) / len(gain) >= gain.mean())) / (1 + draws)


def score(results, winters):
    """Summarize held-out squared errors by winter for one set and window."""
    rows = {}
    chosen = [r[0] for r in results]
    names = ["auto", *results[0][2]]
    base = np.array([np.nanmean(r[1] ** 2) for r in results])
    truth = np.concatenate([r[1] for r in results])
    for name in names:
        guess = [r[2][r[0] if name == "auto" else name] for r in results]
        error = [np.nanmean((r[1] - g) ** 2) for r, g in zip(results, guess)]
        gain = base - np.array(error)
        both = np.concatenate(guess)
        ok = ~np.isnan(truth)
        flat = np.std(both[ok]) < 1e-12
        rows[name] = {
            "skill_pct": 100 * gain.mean() / base.mean(),
            "winters_better": int((gain > 0).sum()),
            "p": 1.0 if not gain.any() else sign_flip(gain),
            "se_pct": 100 * gain.std(ddof=1) / np.sqrt(len(gain)) / base.mean(),
            "corr": 0.0 if flat else np.corrcoef(truth[ok], both[ok])[0, 1],
        }
    picks = pd.Series(chosen).value_counts().to_dict()
    return pd.DataFrame(rows).T.rename_axis("model").reset_index(), picks


def experiment(jobs, dates, winters):
    """Run every (label, features, totals) job over all held-out winters."""
    tasks = [(k, w) for k in range(len(jobs)) for w in np.unique(winters)]
    done = Parallel(20, verbose=0)(
        delayed(one_winter)(jobs[k][1], jobs[k][2], dates, winters, w) for k, w in tasks
    )
    out = {}
    for (k, _), r in zip(tasks, done):
        out.setdefault(jobs[k][0], []).append(r)
    return out


def main(stage):
    """Run the planned scores (``real``) or planted signals (``planted``)."""
    table = pd.read_parquet(f.OUT / "features.parquet")
    dates = table.index
    winters = old.winter_of(dates)
    totals = targets(dates)
    if stage == "real":
        jobs = [
            ((s, w), f.select(table, s), totals[w]) for s in f.SETS for w in WINDOWS
        ]
    else:
        jobs = []
        z = np.nan_to_num(table["swell|along|0"].to_numpy())
        z = z / z.std()
        root = np.sqrt(totals["14-20"])
        for share in (0.02, 0.05, 0.10):
            bump = z * np.nanstd(root) * np.sqrt(share / (1 - share))
            fake = np.maximum(root + bump, 0) ** 2
            jobs.append((("buoys", f"planted_{share}"), f.select(table, "buoys"), fake))
    results = experiment(jobs, dates, winters)
    frames, picks, saved = [], {}, []
    for (s, w), r in results.items():
        frame, pick = score(r, winters)
        frames.append(frame.assign(set=s, window=w))
        picks[f"{s} {w}"] = pick
        saved.append(
            pd.DataFrame(
                {
                    "date": dates,
                    "winter": winters,
                    "set": s,
                    "window": w,
                    "y": np.concatenate([a[1] for a in r]),
                    "auto": np.concatenate([a[2][a[0]] for a in r]),
                }
            )
        )
    out = pd.concat(frames)
    if stage == "real":
        pick = out.set.isin(PRIMARY) & out.window.isin(LONG) & (out.model == "auto")
        p = out.loc[pick, "p"].to_numpy(float)
        order = np.argsort(p)
        steps = np.maximum.accumulate(p[order] * (len(p) - np.arange(len(p))))
        holm = np.empty(len(p))
        holm[order] = np.minimum(steps, 1)
        out.loc[pick, "p_holm"] = holm
    out.to_csv(f.OUT / f"{stage}_scores.csv", index=False)
    pd.concat(saved).to_parquet(f.OUT / f"{stage}_cases.parquet")
    (f.OUT / f"{stage}_picks.json").write_text(json.dumps(picks, indent=1))
    print(out[out.model == "auto"].round(3).to_string(), json.dumps(picks), sep="\n")


if __name__ == "__main__":
    main(sys.argv[1])
