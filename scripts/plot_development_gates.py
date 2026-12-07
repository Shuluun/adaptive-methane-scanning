"""Draw the matched adaptive-versus-fixed development grid from the public CSV."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from check_development_summary import BASELINES, CANDIDATES, check, compare


SPEEDS = (0.25, 1.0, 4.0)
SIZES = ("small", "medium", "large")
SCENARIOS = (
    ("continuous", "Continuous emission"),
    ("moving", "Moving plume"),
    ("cessation", "Emission stops"),
    ("wind_mismatch", "Wind-speed mismatch"),
)
POLICY_NAMES = ("P3  Evidence gate", "P4  Recovery reserve")
BACKGROUND = "#F9FAF8"
INK = "#152F38"
SECONDARY = "#40555B"
COLORS = ("#FAFAF8", "#E0E6E6", "#F4C978", "#136F68")
MARKS = ("—", "0", "1", "2")


def build_grids(rows):
    _, _, totals, _ = check(rows)
    cells = {policy: {} for policy in CANDIDATES}
    for row in rows:
        policy = row["candidate"]
        if (policy not in cells or row["reference"] not in BASELINES or row["scenario"] == "blank"
                or row["comparison_role"] != "declared_baseline"):
            continue
        key = row["scenario"], float(row["target_time_ratio"]), row["size"]
        if key not in cells[policy]:
            cells[policy][key] = 0
        cells[policy][key] += int(compare(row)[2] == "improved")
    grids = []
    for policy in CANDIDATES:
        matrix = [
            [cells[policy].get((scenario, speed, size), -1) for speed in SPEEDS for size in SIZES]
            for scenario, _ in SCENARIOS
        ]
        values = [n for row in matrix for n in row]
        if values.count(2) != totals[policy] or sum(n >= 0 for n in values) != 30:
            raise ValueError(f"Plot grid disagrees with the audited result: {policy}")
        grids.append((matrix, totals[policy]))
    return grids


def render(grids, destination):
    fig = plt.figure(figsize=(10.2, 7.4), facecolor=BACKGROUND)
    fig.text(.047, .946, "Where did adaptive scanning improve?",
             fontsize=24, weight="bold", color=INK)
    fig.text(.049, .895, "Paired 60-second simulations against a fixed full scan and a fixed corridor",
             fontsize=11.5, color=SECONDARY)

    left, width = .205, .746
    steps = len(SPEEDS) * len(SIZES)
    fig.text(left, .843, "Nominal full-scan time / 6-second estimator half-life",
             fontsize=9.5, color=SECONDARY)
    for group, speed in enumerate(SPEEDS):
        x = left + width * (group * len(SIZES) + len(SIZES) / 2) / steps
        fig.text(x, .815, f"{speed:g}×", fontsize=10.5, color=INK, ha="center", weight="bold")

    for (matrix, count), name, bottom in zip(grids, POLICY_NAMES, (.53, .242)):
        height = .224
        ax = fig.add_axes([left, bottom, width, height])
        ax.imshow(matrix, cmap=ListedColormap(COLORS), vmin=-1.5, vmax=2.5,
                  aspect="auto", interpolation="nearest")
        ax.set_yticks(range(len(SCENARIOS)), [label for _, label in SCENARIOS], color=INK, fontsize=9)
        ax.set_xticks([])
        ax.tick_params(axis="y", length=0, pad=10)
        for pos in range(1, steps):
            ax.axvline(pos - .5, color=BACKGROUND, lw=3 if pos % len(SIZES) == 0 else 1)
        for pos in range(1, len(SCENARIOS)):
            ax.axhline(pos - .5, color=BACKGROUND, lw=1)
        for spine in ax.spines.values():
            spine.set_color("#CBD5D3")
            spine.set_linewidth(.75)
        for row_i, row in enumerate(matrix):
            for col_i, val in enumerate(row):
                ax.text(col_i, row_i, MARKS[val + 1], color="white" if val == 2 else INK,
                        ha="center", va="center", weight="bold", fontsize=10)
        fig.text(left, bottom + height + .018, name, fontsize=11, weight="bold", color=INK)
        fig.text(left + width, bottom + height + .018, f"{count}/30 passed both",
                 fontsize=10, color="#136F68", ha="right", weight="bold")

    for i, size in enumerate(SIZES * len(SPEEDS)):
        fig.text(left + width * (i + .5) / steps, .217, size.capitalize(),
                 fontsize=8.2, color=SECONDARY, ha="center")
    fig.text(left, .177, "Simulated plume width", fontsize=9.3, color=SECONDARY)
    keys = ("2   Both fixed policies", "1   One fixed policy", "0   Neither", "—   Outside the grid")
    handles = [Patch(facecolor=COLORS[i], edgecolor="#BCC6C3", label=label)
               for i, label in zip((3, 2, 1, 0), keys)]
    fig.legend(handles=handles, ncol=4, loc="lower left", bbox_to_anchor=(.043, .085),
               frameon=False, fontsize=9, labelcolor=INK, columnspacing=1.5)
    fig.text(.049, .046, "Synthetic development results. Each cell uses the same five seeds for both fixed comparisons.",
             fontsize=8.5, color=SECONDARY)
    fig.savefig(destination, dpi=160, facecolor=BACKGROUND)
    plt.close(fig)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("summary", type=Path, help="pinned public development summary.csv")
    cli.add_argument("output", type=Path, help="destination PNG")
    args = cli.parse_args()
    with args.summary.open(encoding="utf-8-sig", newline="") as file:
        grids = build_grids(list(csv.DictReader(file)))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    render(grids, args.output)
    passing = ", ".join(f"{policy} {count}/30" for policy, (_, count) in zip(CANDIDATES, grids))
    print(f"Wrote {args.output}; verified {passing}")


if __name__ == "__main__":
    main()
