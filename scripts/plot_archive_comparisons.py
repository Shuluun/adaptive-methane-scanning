"""Plot paired effects from two public STFC archive replays."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


BACKGROUND = "#F8FAF8"
INK = "#14343C"
SECONDARY = "#4B6064"


def read_estimates(source):
    with source.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if [row["site"] for row in rows] != ["Chilbolton"] * 2 + ["MIRICO"] * 3:
        raise ValueError("Expected two Chilbolton and three MIRICO comparisons in display order")
    estimates = []
    for row in rows:
        point, low, high = (float(row[key]) for key in ("change_percent", "lower_95", "upper_95"))
        if not all(math.isfinite(x) for x in (point, low, high)) or not low <= point <= high:
            raise ValueError(f"Invalid interval for {row['comparison']}")
        estimates.append((row["comparison"], point, low, high))
    return estimates


def render(estimates, output):
    fig = plt.figure(figsize=(11.4, 5.25), facecolor=BACKGROUND)
    fig.text(.042, .942, "Policy effects in two open-path archive replays",
             fontsize=22, fontweight="bold", color=INK, va="top")
    fig.text(.044, .852, "Each point uses the named fixed or age-based reference at its own site's recording cadence.",
             fontsize=10.5, color=SECONDARY, va="top")
    ax = fig.add_axes([.37, .189, .46, .544], facecolor=BACKGROUND)
    ax.set(xlim=(-49, 25), ylim=(-.42, 5.47), yticks=[])
    ax.set_xlabel("Change in mean squared error relative to the stated reference (%)",
                  color=INK, fontsize=9.5, labelpad=9)
    ax.grid(axis="x", color="#DCE5E2", linewidth=.8)
    ax.axvline(0, color="#72878A", linestyle=(0, (3, 3)), linewidth=1.4)
    for side in ("top", "left", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#B0C0BB")
    ax.tick_params(axis="x", colors=SECONDARY, labelsize=8.6, length=3)

    def panel_text(x, y, label, **kwargs):
        ax.text(x, y, label, transform=ax.get_yaxis_transform(), clip_on=False, va="center", **kwargs)

    panel_text(-.70, 5.17, "Chilbolton · 50 s full-scan setting", color=INK, fontsize=10.2, fontweight="bold")
    panel_text(-.70, 2.82, "MIRICO · 121.6 s step, three paths per frame",
               color=INK, fontsize=10.2, fontweight="bold")
    for y, (label, point, low, high) in zip((4.43, 3.62, 2.04, 1.23, .42), estimates):
        color = "#136F68" if high < 0 else "#AD4B36" if low > 0 else "#546F81"
        ax.errorbar(point, y, xerr=[[point - low], [high - point]],
                    color=color, fmt="o", elinewidth=2., markersize=6., capsize=3., zorder=4)
        panel_text(-.70, y, label, color=SECONDARY, fontsize=9.2)
        panel_text(1.055, y, f"{point:+.2f}%", color=color, fontsize=9.5, fontweight="bold")
    fig.text(.045, .061, "95% paired intervals by release (Chilbolton) and UTC day (exploratory MIRICO replay).",
             fontsize=9, color=SECONDARY)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=160, facecolor=BACKGROUND)
    plt.close(fig)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("summary", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    render(read_estimates(args.summary), args.output)


if __name__ == "__main__":
    main()
