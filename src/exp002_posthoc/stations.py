"""Exploratory: which buoys carry the 0-4 day skill, and could chance do it.

Uses MET-007 with the frozen ``netfull`` penalty. The chance check gives the
model buoy data from randomly re-paired winters, keeping the snow in place.
"""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from src.exp002 import data as d
from src.exp002 import forecast as fc
from src.exp002 import run

LEADS = 5
PENALTY = 3.0
SHUFFLES = 200
SETS = {
    "Hawaii": ("hawaii",),
    "Alaska 46001": ("46001",),
    "Washington 46005": ("46005",),
    "Oregon 46050": ("46050",),
    "California 46059": ("46059",),
    "all": ("hawaii", *run.NET),
    "all but Alaska": ("hawaii", "46005", "46050", "46059"),
}


def skill(x, y, winters, day, ok):
    """Return paired Brier gains by lead on the confirmation winters."""
    gains, refs, labels = [], [], []
    for w in run.TEST:
        tr, te = ok & (winters < w), ok & (winters == w)
        z, z_te = fc.standardize(x[tr], day[tr], x[te], day[te])
        base = [fc.climatology(day[tr], y[tr, k], day[te]) for k in range(LEADS)]
        c_tr, c_te = (np.column_stack([b[i] for b in base]) for i in (0, 1))
        p = np.clip(c_te + fc.ridge(z, y[tr] - c_tr, z_te, PENALTY), 0.01, 0.99)
        ref = (c_te - y[te]) ** 2
        gains.append(ref - (p - y[te]) ** 2)
        refs.append(ref)
        labels.append(winters[te])
    return np.vstack(gains), np.vstack(refs), np.concatenate(labels)


def shuffled(args):
    """Score the full network with buoy winters re-paired at random."""
    x, y, winters, day, ok, seed = args
    n = len(run.DEV + run.TEST)
    order = np.random.default_rng(seed).permutation(n)
    mixed = x.reshape(n, 151, -1)[order].reshape(x.shape)
    gain, ref, _ = skill(mixed, y, winters, day, ok)
    return gain.mean(0) / ref.mean(0)


def main():
    """Write the station and chance tables."""
    buoys, inc = run.load()
    everyone = run.DEV + run.TEST
    dates = d.issue_dates(everyone)
    buoys["hawaii"] = pd.concat(
        [buoys["51001"].loc[:"2009-06-30"], buoys["51101"].loc["2009-07-01":]]
    )
    cols = ["H", "rise", "dpd", "wspd", "bar", "dbar"]
    at = {
        s: buoys[s].reindex(dates)[cols].to_numpy(float) for s in ("hawaii", *run.NET)
    }
    y = run.outcomes(inc, everyone)[0][:, :LEADS]
    winters, day = d.winter_of(dates), np.tile(np.arange(151), len(everyone))
    ok = np.isfinite(y).all(1) & np.isfinite(at["hawaii"][:, 0])
    rows = []
    for name, stations in SETS.items():
        gain, ref, w = skill(np.hstack([at[s] for s in stations]), y, winters, day, ok)
        for k in range(LEADS):
            s = fc.paired_summary(gain[:, k], w)
            rows.append(
                {
                    "inputs": name,
                    "lead": k,
                    "skill_pct": 100 * gain[:, k].mean() / ref[:, k].mean(),
                    **s,
                }
            )
    out = pd.DataFrame(rows)
    out.to_csv(d.OUT / "station_skill.csv", index=False)
    print(
        out.pivot(index="inputs", columns="lead", values="skill_pct")
        .round(2)
        .to_string()
    )
    print(out[out.inputs == "Alaska 46001"].round(5).to_string())
    x = np.hstack([at[s] for s in SETS["all"]])
    with ProcessPoolExecutor(8) as pool:
        null = np.array(
            list(
                pool.map(
                    shuffled, [(x, y, winters, day, ok, i) for i in range(SHUFFLES)]
                )
            )
        )
    real = out[out.inputs == "all"].skill_pct.to_numpy()
    chance = pd.DataFrame(
        {
            "lead": range(LEADS),
            "real_pct": real,
            "best_of_shuffles_pct": 100 * null.max(0),
            "p": (1 + (100 * null >= real).sum(0)) / (SHUFFLES + 1),
        }
    )
    chance.to_csv(d.OUT / "station_chance.csv", index=False)
    print(chance.round(3).to_string())


if __name__ == "__main__":
    main()
