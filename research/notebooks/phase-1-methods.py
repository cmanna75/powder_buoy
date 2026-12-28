# ---
# jupyter:
#   jupytext:
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Phase 1 methods: does a buoy predict Snowbird storms?
#
# A runnable walkthrough of both studies: Codex (EXP-001) and Claude (EXP-002). It uses their real code, so what you read is what ran.
#
# 1. Turn the snow gauge into storms
# 2. Turn wave heights into buoy pops
# 3. Ask whether storms follow pops
# 4. Ask whether buoys improve a forecast
# 5. Try your own buoy
#
# Full definitions: [EXP-002 methods](../methods/phase-1-exp002.md) and the [Phase 1 protocol](../../docs/scientific_protocol.md). Results: [side-by-side comparison](../experiments/phase-1-comparison.md).
#
# These winters have now been examined many times. Anything new you find here is a lead to check on future winters, not a confirmed result.

# %%
# ruff: noqa: D100
import json
import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = next(
    p for p in [Path.cwd(), *Path.cwd().parents] if (p / "pyproject.toml").exists()
)
os.chdir(ROOT)
sys.path.insert(0, str(ROOT))

from src.exp002 import data, run  # noqa: E402
from src.wasatch_wave_watch import dataset as codex_data  # noqa: E402
from src.wasatch_wave_watch import lag as codex_lag  # noqa: E402

buoys, snow = run.load()

# %% [markdown]
# ## 1. Storms (`MET-001`)
#
# The gauge reports a running total for the water year. Subtract yesterday's total to get each day's precipitation. **A storm is at least 0.25 in of water over 48 hours.**
#
# Example: 12.10 → 12.24 → 12.43 in gives 0.14 + 0.19 = 0.33 in, which counts.

# %%
example = pd.Series([12.10, 12.24, 12.43], pd.date_range("2020-01-01", periods=3))
print(data.increments(example))

storm, total = run.outcomes(snow, run.TEST)
print(f"\nChance of a storm in any 48-hour window: {np.nanmean(storm):.0%}")

# %% [markdown]
# **Watch the date labels.** The saved daily value is the reading at the *end* of its day. Codex's code treats it as the start, so its lead times are labelled one day short: its day 13 is day 14 here.

# %% [markdown]
# ## 2. Buoy pops
#
# | | Codex (`MET-002`) | Claude (`MET-005`) |
# | --- | --- | --- |
# | Wave height | 24-hour median | 24-hour mean |
# | Rise since | The day before | The lowest of the past 3 days |
# | Cutoff | 1.00 m | 1.67 m |
#
# Both cutoffs are the 90th percentile of that study's own development winters. Back-to-back pop days count once.

# %%
waves = buoys["51101"].loc["2025-11-01":"2026-03-31"]
threshold = run.threshold_for(buoys["51001"])
_, onset = data.pops(waves.rise, threshold)

fig, ax = plt.subplots(figsize=(9, 3))
ax.plot(waves.index, waves.H, color="#257de0", lw=2)
ax.plot(waves.index[onset], waves.H[onset], "o", color="#f47230", ms=8, mec="white")
ax.set(title="Winter 2026 at buoy 51101 (orange = pop)", ylabel="Wave height (m)")
ax.spines[["top", "right"]].set_visible(False)
plt.show()

# %% [markdown]
# ## 3. Do storms follow pops?
#
# Compare the storm rate after pops with the rate on similar days without one. The gap is the **risk difference**. Never quote a hit rate without the ordinary-day rate beside it.
#
# The studies differ in how they judge luck:
#
# - **Codex (`MET-003`)** compares within the same winter and month, then resamples 35-day blocks to get an interval.
# - **Claude (`MET-006`)** compares within 30 days, then pairs buoy winters with the *wrong* snow winters 10,000 times to see what chance alone produces.
#
# With 31 lags tested, one or two will look good by luck. `p_scan` accounts for that. `p_point` does not.

# %% [markdown]
# ### Claude's test, confirmation winters 2010–2026

# %%
claude = run.scan_frame(run.scan(buoys["51101"], snow, run.TEST, threshold))
columns = ["n_pops", "pop_rate", "control_rate", "rd", "p_point", "p_scan"]
claude.loc[11:17, columns].round(3)

# %% [markdown]
# ### Codex's test, development winters 2010–2022
#
# This rebuilds its published +9.0 points on day 13.

# %%
settings = json.loads(Path("configs/phase1.json").read_text())
selection = json.loads(Path("research/experiments/EXP-001-selection.json").read_text())
processed = Path("data/phase1/processed")
codex_snow = pd.read_parquet(processed / "snowbird_daily.parquet")
features = pd.read_parquet(processed / "51101_daily.parquet")
local = codex_data.station_dates(features.index, selection["clock_offset_hours"])
winters = codex_data.winter_year(local)
use = local.month.isin([11, 12, 1, 2, 3]) & np.isin(
    winters, selection["development_winters"]
)
issues = features.index[use]
events = pd.DataFrame(
    {
        k: codex_data.targets(codex_snow, issues, k, settings["target_days"], 0.25)[
            "event"
        ]
        for k in range(31)
    }
)
codex_pops = codex_lag.pop_dates(
    features["wave_height_change_m"],
    selection["association_threshold_m"],
    settings["pop_episode_gap_days"],
)
codex = codex_lag.lag_curve(
    events,
    codex_pops,
    winters[use],
    local.month.to_numpy()[use],
    settings,
    replicates=300,
)
codex.loc[11:17].round(3)

# %% [markdown]
# ### Check that the test can find something real
#
# Waves at Oregon buoy `46050` should line up with storms about a day later. If this fails, distrust any "no signal" result.

# %%
oregon = run.scan(buoys["46050"], snow, run.TEST, run.threshold_for(buoys["46050"]))
run.scan_frame(oregon).loc[0:4, columns].round(3)

# %% [markdown]
# ## 4. Do buoys improve a forecast?
#
# Start from the seasonal average, add buoy data, and see whether the probabilities get better. The **Brier score** is the average of (forecast − outcome)², so lower is better. **Skill** is the percentage improvement over the seasonal average, and 0% means no help.
#
# - **Codex (`MET-004`)** fits logistic models and scores one chosen lead on four winters.
# - **Claude (`MET-007`)** adds a cautious correction that shrinks toward the seasonal average, and scores all 31 leads on 17 winters.
#
# Each winter is predicted using earlier winters only. The table shows saved results by lead in days.

# %%
stations = pd.read_csv("data/exp002/station_skill.csv")
stations.pivot(index="inputs", columns="lead", values="skill_pct").round(1)

# %% [markdown]
# ## 5. Try your own
#
# Change the settings and rerun. Stations on hand: `51001`, `51101`, `46001`, `46005`, `46050`, `46059`. To add one, extend `STATIONS` in a copy of `src/exp002/data.py`. Editing the original breaks the frozen hashes for EXP-002.

# %%
STATION = "46059"
POP_PERCENTILE = 90
STORM_INCHES = 0.25
STORM_DAYS = 2
WINTERS = run.TEST

mine = run.scan(
    buoys[STATION],
    snow,
    WINTERS,
    run.threshold_for(buoys[STATION], POP_PERCENTILE),
    q=STORM_INCHES,
    length=STORM_DAYS,
)
run.scan_frame(mine).sort_values("p_scan")[columns].head(5).round(3)

# %% [markdown]
# ## Checklist for the next study
#
# 1. Write down the question, the cutoffs and the test winters before looking at results.
# 2. Check what each date label means.
# 3. Compare with ordinary days.
# 4. Count how many things you tried, and correct for it.
# 5. Include a signal you know is real, and data you know is scrambled.
# 6. Save the final test for last, and run it once.
