"""Draw the EXP-020 figures from saved tables."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ..exp020 import data as d
from ..exp020.evaluate import compare

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#191919", "#666666"


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#cccccc")
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.grid(axis="y", color="#eeeeee", lw=0.8)
    ax.set_axisbelow(True)


def skill(cases):
    """Plot Brier skill by lead for the weather models and the buoys alone."""
    fig, ax = plt.subplots(figsize=(8, 4.4))
    ax.axvspan(13, 20.4, color="#f5f5f5", lw=0)
    ax.axhline(0, color=MUTED, lw=0.8)
    lines = (
        ("brier_best", BLUE, "Weather models", (5.4, 47)),
        ("brier_network_only", ORANGE, "Five buoys alone", (3.2, 5.5)),
    )
    for column, color, label, spot in lines:
        t = compare(cases, "brier_clim", column, range(1, 21))
        scale = 100 / t.reference
        ax.fill_between(
            t.index, t.low * scale, t.high * scale, color=color, alpha=0.18, lw=0
        )
        ax.plot(
            t.index, t.gain * scale, color=color, lw=2, marker="o", ms=5, mec="white"
        )
        ax.text(*spot, label, color=INK, fontsize=10)
    ax.text(16.7, 66, "GEFS only", ha="center", fontsize=9, color=MUTED)
    ax.set_xticks(range(1, 21))
    ax.set_xlim(0.6, 20.4)
    ax.set_xlabel("Days ahead that the 48-hour window starts", color=MUTED, fontsize=9)
    ax.set_ylabel("Improvement over climatology (%)", color=MUTED, fontsize=9)
    _style(ax)
    fig.tight_layout()
    fig.savefig(d.OUT / "figures" / "skill.png", dpi=160)


def reliability():
    """Plot forecast against observed storm frequency in three lead bands."""
    t = pd.read_csv(d.OUT / "reliability.csv")
    fig, axes = plt.subplots(1, 3, figsize=(9, 3.4), sharey=True)
    titles = ("Days 1–5", "Days 6–12", "Days 13–20 (GEFS)")
    for ax, (_, g), title in zip(axes, t.groupby("band", sort=False), titles):
        g = g[g.n >= 20]
        ax.plot([0, 100], [0, 100], color="#bbbbbb", lw=1)
        ax.plot(
            100 * g.forecast,
            100 * g.observed,
            color=BLUE,
            lw=2,
            marker="o",
            mec="white",
        )
        ax.set_title(title, loc="left", fontsize=10.5, color=INK)
        ax.set_xlabel("Forecast chance (%)", fontsize=9, color=MUTED)
        ax.set_xticks(np.arange(0, 101, 25))
        _style(ax)
    axes[0].set_ylabel("How often it happened (%)", fontsize=9, color=MUTED)
    fig.tight_layout()
    fig.savefig(d.OUT / "figures" / "reliability.png", dpi=160)


if __name__ == "__main__":
    (d.OUT / "figures").mkdir(exist_ok=True)
    table = pd.read_parquet(d.OUT / "cases.parquet")
    table = table[table.winter >= 2024]
    hit = (table.y >= 0.25).where(table.y.notna()).astype(float)
    for name in ("clim", "best", "network_only"):
        table[f"brier_{name}"] = (table[f"p_{name}"] - hit) ** 2
    skill(table)
    reliability()
