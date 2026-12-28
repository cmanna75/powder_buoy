"""Draw the EXP-002 figures from saved tables."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from src.exp002 import data as d

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#191919", "#666666"
FIGS = d.OUT / "figures"


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#cccccc")
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.grid(axis="y", color="#eeeeee", lw=0.8)
    ax.set_axisbelow(True)


def lag_figure():
    """Plot the risk difference by lag in each era against the shuffled null."""
    eras = (
        ("dev", "Development: 1990–2009, buoy 51001"),
        ("confirm", "Confirmation: 2010–2026, buoy 51101"),
    )
    fig, axes = plt.subplots(2, 1, figsize=(8, 6.4), sharex=True, sharey=True)
    for ax, (name, title) in zip(axes, eras):
        t = pd.read_csv(d.OUT / f"{name}_scan.csv")
        ax.axvspan(11, 17, color="#f3f3f3", lw=0)
        ax.fill_between(
            t.lag,
            100 * t.null_lo,
            100 * t.null_hi,
            color="#dcdcdc",
            lw=0,
            label="95% range when winters are shuffled (single lag)",
        )
        ax.axhline(0, color=MUTED, lw=0.8)
        ax.plot(
            t.lag,
            100 * t.rd,
            color=BLUE,
            lw=2,
            marker="o",
            ms=5,
            mec="white",
            mew=1,
            label="After a buoy pop, compared with similar days",
        )
        ax.set_title(title, loc="left", fontsize=10.5, color=INK)
        ax.set_ylabel(
            "Change in storm chance\n(percentage points)", fontsize=9, color=MUTED
        )
        _style(ax)
    axes[0].text(
        14, 13.6, "about two weeks", ha="center", va="top", fontsize=8.5, color=MUTED
    )
    axes[0].set_ylim(-14.5, 14.5)
    axes[1].set_xlabel(
        "Days from pop to start of the 48-hour window", fontsize=9, color=MUTED
    )
    axes[1].set_xticks(range(0, 31, 5))
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(FIGS / "lag.png", dpi=160)
    plt.close(fig)


def skill_figure():
    """Plot forecast skill by lead for the Hawaiian buoy and the network."""
    t = pd.read_csv(d.OUT / "confirm_forecast_leads.csv")
    t["lead"] = t.leads.str.split("-").str[0].astype(int)
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.axhline(0, color=MUTED, lw=0.8)
    for model, color, label in (
        ("netfull", ORANGE, "Five-location Pacific network"),
        ("wave_light", BLUE, "Hawaiian buoy alone (light penalty)"),
    ):
        s = t[t.new == model].sort_values("lead")
        ax.plot(
            s.lead,
            100 * s.skill,
            color=color,
            lw=2,
            marker="o",
            ms=5,
            mec="white",
            mew=1,
            label=label,
        )
    ax.set_xlabel("Forecast lead (days)", fontsize=9, color=MUTED)
    ax.set_ylabel("Brier skill over climatology (%)", fontsize=9, color=MUTED)
    ax.legend(frameon=False, fontsize=9)
    _style(ax)
    fig.tight_layout()
    fig.savefig(FIGS / "skill.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    FIGS.mkdir(parents=True, exist_ok=True)
    lag_figure()
    skill_figure()
