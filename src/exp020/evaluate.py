"""Score the saved EXP-020 cases with the planned tests (MET-022)."""

import json

import numpy as np
import pandas as pd

from . import data as d
from . import model as m
from .run import BANDS, EVENT, IFS_MAX, TEST


def wide(cases, column, ks):
    """Return a (date, lead) table of one column and its dates and winters."""
    table = cases[cases.k.isin(ks)].pivot(index="date", columns="k", values=column)
    winters = cases.drop_duplicates("date").set_index("date").winter
    return table, winters.reindex(table.index).to_numpy()


def compare(cases, worse, better, ks, pool=False):
    """Bootstrap ``worse - better``; positive values favour ``better``."""
    a, winters = wide(cases, worse, ks)
    b, _ = wide(cases, better, ks)
    diff = a - b
    a = a.where(diff.notna())
    if pool:
        diff = diff.mean(axis=1, skipna=False).to_frame()
        a = a.mean(axis=1, skipna=False).to_frame()
    mean, draws = m.block_bootstrap(diff.to_numpy(), diff.index, winters)
    low, high = np.nanpercentile(draws, [2.5, 97.5], axis=0)
    return pd.DataFrame(
        {
            "gain": mean,
            "low": low,
            "high": high,
            "p_one_sided": (1 + (draws <= 0).sum(axis=0)) / (1 + len(draws)),
            "reference": a.mean().to_numpy(),
            "n": diff.notna().sum().to_numpy(),
        },
        index=diff.columns,
    )


def holm(p):
    """Return Holm-adjusted p-values."""
    order = np.argsort(p)
    steps = np.asarray(p)[order] * (len(p) - np.arange(len(p)))
    out = np.empty(len(p))
    out[order] = np.minimum(np.maximum.accumulate(steps), 1)
    return out


def main():
    """Write the planned and secondary score tables."""
    everything = pd.read_parquet(d.OUT / "cases.parquet")
    hit = (everything.y >= EVENT).where(everything.y.notna()).astype(float)
    big = (everything.y >= 1.0).where(everything.y.notna()).astype(float)
    for c in [c for c in everything if c.startswith("p_")]:
        everything[f"brier_{c[2:]}"] = (everything[c] - hit) ** 2
    for c in [c for c in everything if c.startswith("big_")]:
        everything[f"bigbrier_{c[4:]}"] = (everything[c] - big) ** 2
    cases = everything[everything.winter.isin(TEST)]
    leads = range(1, 21)

    # Test 1: useful horizon, fixed order.
    one = compare(cases, "brier_clim", "brier_best", range(1, IFS_MAX + 1))
    passed = (one.p_one_sided < 0.05).cumprod().astype(bool)
    one["passed"] = passed
    one.to_csv(d.OUT / "test1_horizon.csv")

    # Test 2: value added by the buoys.
    rows = []
    for band, (a, b) in BANDS.items():
        for name in ("hawaii", "network"):
            r = compare(cases, "crps_best", f"crps_best_{name}", range(a, b + 1), True)
            rows.append({"band": band, "index": name, **r.iloc[0].to_dict()})
    two = pd.DataFrame(rows)
    two["p_holm"] = holm(two.p_one_sided)
    two.to_csv(d.OUT / "test2_buoys.csv", index=False)

    # Test 3: against NBM, two-sided.
    nbm = pd.read_parquet(d.OUT / "nbm_cases.parquet")
    nbm = nbm[nbm.winter.isin(TEST)]
    three = compare(nbm, "pin_nbm", "pin_best", range(1, 9), True)
    three["p_two_sided"] = np.minimum(
        1, 2 * np.minimum(three.p_one_sided, 1 - three.p_one_sided)
    )
    three.to_csv(d.OUT / "test3_nbm.csv", index=False)
    nbm.groupby("k").mean(numeric_only=True).to_csv(d.OUT / "nbm_by_lead.csv")
    parts = []
    for name in ("best", "nbm_cal", "best_nbm", "clim"):
        r = compare(nbm, "pin_nbm", f"pin_{name}", range(1, 9))
        parts.append(r.assign(model=name))
    pd.concat(parts).to_csv(d.OUT / "nbm_gain_by_lead.csv")

    # Positive control: the network index alone, winters 2021-2026.
    control = everything[everything.winter <= 2026]
    parts = [
        compare(control, "crps_clim", f"crps_{n}_only", leads).assign(model=n)
        for n in ("network", "hawaii")
    ]
    pd.concat(parts).to_csv(d.OUT / "control_buoy_only.csv")

    # Secondary: every model against climatology, by lead.
    parts = []
    models = ("best", "gefs", "ifs", "raw_gefs", "raw_ifs", "best_hawaii")
    for score in ("brier", "bigbrier", "crps"):
        for name in (*models, "best_network"):
            r = compare(cases, f"{score}_clim", f"{score}_{name}", leads)
            r["skill_pct"] = 100 * r.gain / r.reference
            parts.append(r.assign(score=score, model=name).reset_index())
    skill = pd.concat(parts)
    skill.to_csv(d.OUT / "skill_by_lead.csv", index=False)

    cut = pd.cut(cases.p_best, np.linspace(0, 1, 11), include_lowest=True)
    group = cases.assign(bin=cut, hit=hit, band=pd.cut(cases.k, [0, 5, 12, 20]))
    group = group.dropna(subset=["p_best", "hit"])
    group.groupby(["band", "bin"], observed=True).agg(
        forecast=("p_best", "mean"), observed=("hit", "mean"), n=("hit", "size")
    ).to_csv(d.OUT / "reliability.csv")

    pd.set_option("display.width", 160)
    print(one.round(4), two.round(5), three.round(5), sep="\n\n")
    show = skill.pivot(index="k", columns=["score", "model"], values="skill_pct")
    print(show["brier"].round(1), show["bigbrier"].round(1), sep="\n\n")
    (d.OUT / "horizon.json").write_text(json.dumps(int(passed.sum())))


if __name__ == "__main__":
    main()
