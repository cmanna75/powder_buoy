"""EXP-002 entry point: ``develop``, then ``confirm``.

Implements MET-001 and MET-005 to MET-007. ``develop`` reads only winters
1990-2009 and writes frozen choices with code and input hashes. ``confirm``
refuses to run if any of them changed.
"""

import argparse
import hashlib
import json
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import pandas as pd

from . import association as assoc
from . import data as d
from . import forecast as fc

DEV = list(range(1990, 2010))
TEST = list(range(2010, 2027))
LAGS = range(31)
NET = ("46001", "46005", "46050", "46059")
MODELS = ("pop", "wave", "rich", "netwave", "netfull", "local", "netlocal")
LIGHT = {"wave_light": 0.1, "netfull_light": 0.1}  # Amendment 1, exploratory
REPORTED = (*MODELS, *LIGHT)
FROZEN = d.OUT / "frozen.json"
DESIGN = Path("research/experiments/EXP-002-design.md")


def signatures():
    """Hash the design, code and raw inputs."""
    files = [DESIGN, *sorted(Path("src/exp002").glob("*.py"))]
    files += sorted(d.RAW_OLD.glob("*"))
    files += [d.RAW_NEW / f"noaa_{s}.csv" for s in d.STATIONS] + [
        d.RAW_NEW / "snowbird.json"
    ]
    return {str(f): hashlib.sha256(f.read_bytes()).hexdigest() for f in files}


def load(delay=3):
    """Load all buoys and Snowbird."""
    buoys = {s: d.daily_buoy(d.load_hourly(s), delay) for s in d.STATIONS}
    return buoys, d.load_snowbird()


def cube(values, winters):
    """Reshape a per-issue-date array to (winters, 151, ...)."""
    values = np.asarray(values)
    return values.reshape(len(winters), assoc.SEASON, *values.shape[1:])


def outcomes(inc, winters, q=d.EVENT_IN, length=2):
    """Return the event indicator for each issue date and lag, NaN if missing."""
    dates = d.issue_dates(winters)
    total = np.column_stack([d.window_total(inc, dates, lag, length) for lag in LAGS])
    return np.where(np.isnan(total), np.nan, total >= q), total


def lore_outcomes(inc, winters):
    """Return 7-day totals and any-event flags for days 11-17 after issue."""
    dates = d.issue_dates(winters)
    week = d.window_total(inc, dates, 11, 7)
    pairs = np.column_stack([d.window_total(inc, dates, k, 2) for k in range(11, 17)])
    hit = np.where(np.isnan(pairs).any(1), np.nan, (pairs >= d.EVENT_IN).any(1))
    return np.column_stack([week, hit])


def pop_arrays(buoy, winters, threshold):
    """Return onset and pop-day arrays; days without a rise are not controls."""
    dates = d.issue_dates(winters)
    hot, onset = d.pops(buoy.rise.asfreq("D"), threshold)
    known = buoy.rise.reindex(dates).notna().to_numpy()
    onset = onset.reindex(dates, fill_value=False).to_numpy(bool)
    hot = hot.reindex(dates, fill_value=False).to_numpy(bool) | ~known
    return cube(onset, winters), cube(hot, winters)


def threshold_for(buoy, pct=90):
    """Return the development-winter percentile of rise."""
    return float(np.nanpercentile(buoy.rise.reindex(d.issue_dates(DEV)), pct))


def scan(buoy, inc, winters, threshold, **kw):
    """Run the 0-30 day association scan."""
    y, _ = outcomes(inc, winters, **kw)
    onset, hot = pop_arrays(buoy, winters, threshold)
    return assoc.shuffle_test(onset, hot, cube(y, winters))


def scan_frame(res):
    """Tabulate a scan."""
    keys = [k for k in res if k != "by_winter"]
    return pd.DataFrame({k: res[k] for k in keys}).rename_axis("lag")


def features(buoys, inc, winters_all, threshold):
    """Build each model's feature matrix on all issue dates."""
    dates = d.issue_dates(winters_all)
    hawaii = pd.concat(
        [buoys["51001"].loc[:"2009-06-30"], buoys["51101"].loc["2009-07-01":]]
    )
    full = hawaii.asfreq("D")
    wave = pd.concat([full.H.shift(k) for k in range(4)] + [full.rise], axis=1)
    met = ["dpd", "wspd", "bar", "dbar"]
    at = lambda frame: frame.reindex(dates).to_numpy(float)  # noqa: E731
    net = {s: buoys[s].asfreq("D") for s in NET}
    _, onset = d.pops(full.rise, threshold)
    local = np.sqrt(d.window_total(inc, dates, -2, 2))[:, None]
    parts = {"wave": at(wave), "rich": np.hstack([at(wave), at(full[met])])}
    parts["netwave"] = np.hstack(
        [parts["wave"]] + [at(net[s][["H", "rise"]]) for s in NET]
    )
    parts["netfull"] = np.hstack(
        [parts["rich"]] + [at(net[s][["H", "rise", *met]]) for s in NET]
    )
    parts["pop"] = onset.reindex(dates, fill_value=False).to_numpy(float)[:, None]
    parts["local"] = local
    parts["netlocal"] = np.hstack([parts["netfull"], local])
    parts["wave_light"], parts["netfull_light"] = parts["wave"], parts["netfull"]
    return dates, parts, full.H.reindex(dates).notna().to_numpy()


def predict(parts, y, total, day, train, test, penalties):
    """Fit on ``train`` rows and predict ``test`` rows for every lead."""
    n_test, n_l = test.sum(), y.shape[1]
    base_tr, base_te = np.zeros((train.sum(), n_l)), np.zeros((n_test, n_l))
    for k in range(n_l):
        base_tr[:, k], base_te[:, k] = fc.climatology(
            day[train], y[train, k], day[test]
        )
    basis, basis_te = fc.season_basis(day[train]), fc.season_basis(day[test])
    beta = np.linalg.lstsq(basis, total[train], rcond=None)[0]
    amt_res, amt_te = total[train] - basis @ beta, basis_te @ beta
    prob, amount = {"clim": base_te}, {"clim": amt_te}
    for name, grid in penalties.items():
        z, z_te = fc.standardize(
            parts[name][train], day[train], parts[name][test], day[test]
        )
        for pen in np.atleast_1d(grid):
            key = name if np.isscalar(grid) else (name, float(pen))
            prob[key] = np.clip(
                base_te + fc.ridge(z, y[train] - base_tr, z_te, pen), 0.01, 0.99
            )
            amount[key] = np.maximum(amt_te + fc.ridge(z, amt_res, z_te, pen), 0)
    return prob, amount


def develop():
    """Choose L* and ridge penalties using winters 1990-2009 only."""
    buoys, inc = load()
    inc = inc.loc[:"2009-06-30"]
    buoys = {s: b.loc[:"2009-06-30"] for s, b in buoys.items()}
    thr = threshold_for(buoys["51001"])
    res = scan(buoys["51001"], inc, DEV, thr)
    scan_frame(res).to_csv(d.OUT / "dev_scan.csv")
    lag = int(np.argmax(res["z"]))
    control_winters = DEV
    ctl = scan(buoys["46050"], inc, control_winters, threshold_for(buoys["46050"]))
    scan_frame(ctl).to_csv(d.OUT / "dev_positive_control.csv")

    buoys["51101"] = buoys["51001"].iloc[:0]
    dates, parts, ok = features(buoys, inc, DEV, thr)
    y, total = outcomes(inc, DEV)
    winters, day = d.winter_of(dates), np.tile(np.arange(assoc.SEASON), len(DEV))
    ok &= np.isfinite(y).all(1)
    err = {}
    grids = {m: fc.PENALTIES for m in MODELS}
    for w in DEV:
        te = ok & (winters == w)
        if not te.any():
            continue
        prob, _ = predict(parts, y, total, day, ok & (winters != w), te, grids)
        for key, p in prob.items():
            err.setdefault(key, []).append(((p - y[te]) ** 2))
    bs = {k: np.vstack(v).mean(0) for k, v in err.items()}
    chosen = {m: min(fc.PENALTIES, key=lambda pen: bs[(m, pen)].mean()) for m in MODELS}
    skill = pd.DataFrame({m: 1 - bs[(m, chosen[m])] / bs["clim"] for m in MODELS})
    skill.rename_axis("lead").to_csv(d.OUT / "dev_skill.csv")
    frozen = {
        "frozen_at_utc": datetime.now(UTC).isoformat(),
        "pop_threshold_m": thr,
        "selected_lag": lag,
        "penalties": chosen,
        "dev_rd_at_selected": float(res["rd"][lag]),
        "dev_p_scan_at_selected": float(res["p_scan"][lag]),
        "sha256": signatures(),
    }
    FROZEN.write_text(json.dumps(frozen, indent=2))
    print({k: v for k, v in frozen.items() if k != "sha256"})
    print(scan_frame(res).round(3).to_string())
    print("positive control\n", scan_frame(ctl).round(3).head(8).to_string())
    print(skill.round(4).to_string())


def confirm():
    """Run the frozen tests on winters 2010-2026."""
    frozen = json.loads(FROZEN.read_text())
    if frozen["sha256"] != signatures():
        raise SystemExit("Design, code or inputs changed since the freeze.")
    buoys, inc = load()
    thr, lag = frozen["pop_threshold_m"], frozen["selected_lag"]
    hawaii = buoys["51101"]
    res = scan(hawaii, inc, TEST, thr)
    scan_frame(res).to_csv(d.OUT / "confirm_scan.csv")
    pd.DataFrame(res["by_winter"], index=TEST).to_csv(
        d.OUT / "confirm_rd_by_winter.csv"
    )
    onset, hot = pop_arrays(hawaii, TEST, thr)
    lore = assoc.shuffle_test(onset, hot, cube(lore_outcomes(inc, TEST), TEST))
    names = ["L*", "lag13", "week_11_17_in"]
    src = [(res, lag), (res, 13), (lore, 0)]
    tests = pd.DataFrame(
        {
            "test": names,
            "effect": [r["rd"][k] for r, k in src],
            "null_lo": [r["null_lo"][k] for r, k in src],
            "null_hi": [r["null_hi"][k] for r, k in src],
            "p": [r["p_point"][k] for r, k in src],
            "mde_80": [2.487 * r["null_sd"][k] for r, k in src],
            "n_pops": [r["n_pops"][k] for r, k in src],
            "pop": [r["pop_rate"][k] for r, k in src],
            "control": [r["control_rate"][k] for r, k in src],
        }
    )
    tests["p_holm"] = assoc.holm(tests.p)
    tests.to_csv(d.OUT / "confirm_association.csv", index=False)
    hit = {
        k: float(lore[k][1])
        for k in ("pop_rate", "control_rate", "rd", "p_point", "n_pops")
    }
    ctl = scan(buoys["46050"], inc, TEST, threshold_for(buoys["46050"]))
    scan_frame(ctl).to_csv(d.OUT / "confirm_positive_control.csv")

    everyone = DEV + TEST
    dates, parts, ok = features(buoys, inc, everyone, thr)
    y, total = outcomes(inc, everyone)
    winters, day = d.winter_of(dates), np.tile(np.arange(assoc.SEASON), len(everyone))
    ok &= np.isfinite(y).all(1)
    cases = []
    for w in TEST:
        te = ok & (winters == w)
        prob, amount = predict(
            parts,
            y,
            total,
            day,
            ok & (winters < w),
            te,
            {**frozen["penalties"], **LIGHT},
        )
        for k in LAGS:
            block = pd.DataFrame({"date": dates[te], "winter": w, "lead": k})
            block["y"], block["total_in"] = y[te, k], total[te, k]
            for m in ("clim", *REPORTED):
                block[f"p_{m}"], block[f"a_{m}"] = prob[m][:, k], amount[m][:, k]
            cases.append(block)
    cases = pd.concat(cases, ignore_index=True)
    cases.to_parquet(d.OUT / "confirm_cases.parquet")

    def gain(new, ref, leads, alpha):
        sub = cases[cases.lead.isin(leads)]
        diff = (sub[f"p_{ref}"] - sub.y) ** 2 - (sub[f"p_{new}"] - sub.y) ** 2
        out = fc.paired_summary(diff.to_numpy(), sub.winter.to_numpy(), alpha)
        ref_bs = ((sub[f"p_{ref}"] - sub.y) ** 2).mean()
        return {
            "new": new,
            "ref": ref,
            "leads": f"{leads[0]}-{leads[-1]}",
            **out,
            "skill": diff.mean() / ref_bs,
        }

    bands = {
        "0-3": range(4),
        "4-7": range(4, 8),
        "8-11": range(8, 12),
        "12-15": range(12, 16),
        "16-30": range(16, 31),
    }
    primary = pd.DataFrame(
        [
            gain("wave", "clim", bands["12-15"], 0.0125),
            gain("wave", "clim", range(lag, lag + 1), 0.0125),
            gain("netfull", "wave", bands["0-3"], 0.0125),
            gain("netfull", "wave", bands["12-15"], 0.0125),
        ]
    )
    primary["p_bonferroni"] = np.minimum(primary.p_two_sided * 4, 1)
    primary.to_csv(d.OUT / "confirm_primary_forecast.csv", index=False)
    pairs = [(m, "clim") for m in REPORTED] + [
        ("rich", "wave"),
        ("netwave", "wave"),
        ("netfull", "netwave"),
        ("netlocal", "local"),
    ]
    pd.DataFrame(
        [gain(a, b, r, 0.05) for a, b in pairs for r in bands.values()]
    ).to_csv(d.OUT / "confirm_forecast_bands.csv", index=False)
    pd.DataFrame(
        [gain(m, "clim", range(k, k + 1), 0.05) for m in REPORTED for k in LAGS]
    ).to_csv(d.OUT / "confirm_forecast_leads.csv", index=False)

    from sklearn.metrics import roc_auc_score

    score, rel = [], []
    for band, leads in bands.items():
        sub = cases[cases.lead.isin(leads)]
        for m in ("clim", *REPORTED):
            err = sub[f"a_{m}"] - sub.total_in
            score.append(
                {
                    "band": band,
                    "model": m,
                    "brier": ((sub[f"p_{m}"] - sub.y) ** 2).mean(),
                    "auc": roc_auc_score(sub.y, sub[f"p_{m}"]),
                    "mae_in": err.abs().mean(),
                    "rmse_in": (err**2).mean() ** 0.5,
                    "bias_in": err.mean(),
                    "base_rate": sub.y.mean(),
                    "n": len(sub),
                }
            )
            if m in ("clim", "wave", "netfull"):
                g = sub.groupby(
                    pd.cut(sub[f"p_{m}"], np.linspace(0, 1, 11)), observed=True
                )
                r = g.agg(
                    forecast=(f"p_{m}", "mean"), observed=("y", "mean"), n=("y", "size")
                )
                rel.append(r.reset_index(drop=True).assign(band=band, model=m))
    pd.DataFrame(score).to_csv(d.OUT / "confirm_scores.csv", index=False)
    pd.concat(rel).to_csv(d.OUT / "confirm_reliability.csv", index=False)

    late, _ = load(delay=24)
    base = {"buoy": hawaii, "threshold": thr}
    variants = {
        "primary": base,
        "pop 80th pct": {**base, "threshold": threshold_for(buoys["51001"], 80)},
        "pop 95th pct": {**base, "threshold": threshold_for(buoys["51001"], 95)},
        "event 0.10 in": {**base, "q": 0.10},
        "event 0.50 in": {**base, "q": 0.50},
        "event 1.00 in": {**base, "q": 1.00},
        "24 h window": {**base, "length": 1},
        "72 h window": {**base, "length": 3},
        "24 h delay": {**base, "buoy": late["51101"]},
        "station 51001": {**base, "buoy": buoys["51001"]},
    }
    rows = []
    for name, kw in variants.items():
        kw = dict(kw)
        r = scan(kw.pop("buoy"), inc, TEST, kw.pop("threshold"), **kw)
        best = int(np.argmax(r["z"]))
        rows.append(
            {
                "variant": name,
                "n_pops": r["n_pops"][13],
                "rd_lag13": r["rd"][13],
                "p_lag13": r["p_point"][13],
                "rd_Lstar": r["rd"][lag],
                "p_Lstar": r["p_point"][lag],
                "best_lag": best,
                "rd_best": r["rd"][best],
                "p_scan_best": r["p_scan"][best],
            }
        )
    sens = pd.DataFrame(rows)
    sens.to_csv(d.OUT / "confirm_sensitivity.csv", index=False)
    dev_rd = pd.read_csv(d.OUT / "dev_scan.csv").rd
    summary = {
        "hit_rate_days_11_17": hit,
        "scan_min_p": float(res["p_scan"].min()),
        "scan_best_lag": int(np.argmax(res["z"])),
        "dev_confirm_curve_correlation": float(np.corrcoef(dev_rd, res["rd"])[0, 1]),
        "issue_dates_scored": int(cases.date.nunique()),
        "issue_dates_possible": len(d.issue_dates(TEST)),
        "completed_at_utc": datetime.now(UTC).isoformat(),
    }
    (d.OUT / "confirm_summary.json").write_text(json.dumps(summary, indent=2))
    for t in (tests, primary, sens):
        print(t.round(4).to_string(), "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["develop", "confirm"])
    {"develop": develop, "confirm": confirm}[parser.parse_args().stage]()
