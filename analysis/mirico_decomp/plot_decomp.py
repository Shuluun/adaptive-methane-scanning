"""Render the prespecified MIRICO decomposition figure from the result table."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator, PercentFormatter, StrMethodFormatter
import numpy as np


SERIES = (
    ('static_improvement_pct', 'Static (WFIX)', '#B29409', 'o'),
    ('combined_improvement_pct', 'Static + adaptive', '#126E78', 's'),
    ('oracle_improvement_pct', 'ORACLE benchmark', '#777777', '^'),
)


def plot(source, target):
    with source.open(newline='', encoding='utf-8') as handle:
        rows = list(csv.DictReader(handle))
    cohorts = {label: sorted((row for row in rows if row['drop_retro4'] == label),
                             key=lambda row: float(row['period_s'])) for label in ('0', '1')}
    if any([float(row['period_s']) for row in group] != [121.6, 243.2, 486.4, 972.8]
           for group in cohorts.values()):
        raise ValueError('Missing expected MIRICO intervals')
    if target.exists():
        raise FileExistsError(target)

    fig, ax = plt.subplots(figsize=(8.5, 5.9), facecolor='white')
    fig.subplots_adjust(left=.137, right=.967, top=.821, bottom=.275)
    fig.text(.137, .947, 'MIRICO validation', size=19, weight='bold', color='#252525')
    fig.text(.137, .889, '3 paths per grid, last-reading estimator', size=12, color='#555555')

    plot_handles = []
    min_ci = max_ci = 0.
    for column, label, color, marker in SERIES:
        for drop, rows in cohorts.items():
            period = np.array([float(row['period_s']) for row in rows])
            effect = np.array([float(row[column]) for row in rows])
            low = np.array([float(row[f'{column}_ci_low']) for row in rows])
            high = np.array([float(row[f'{column}_ci_high']) for row in rows])
            min_ci = min(min_ci, float(low.min()))
            max_ci = max(max_ci, float(high.max()))
            if np.any(low > high):
                raise ValueError(f'Reversed confidence limits for {column}, drop={drop}')
            is_drop = drop == '1'
            ax.vlines(period, low, high, color=color, alpha=.45 if is_drop else .70,
                      linewidth=1.25, zorder=2)
            for cap in (low, high):
                ax.scatter(period, cap, marker='_', s=29, c=color, alpha=.55, zorder=2)
            line, = ax.plot(period, effect, linestyle='--' if is_drop else '-', color=color,
                            marker=marker, markersize=6.5, linewidth=1.90 if is_drop else 2.35,
                            markerfacecolor='white' if is_drop else color, markeredgewidth=1.45, zorder=3)
            if not is_drop:
                plot_handles.append(line)

    ax.set_xscale('log')
    ax.set_xlim(105, 1125)
    ax.xaxis.set_major_locator(FixedLocator([121.6, 243.2, 486.4, 972.8]))
    ax.xaxis.set_major_formatter(StrMethodFormatter('{x:.0f}'))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
    ax.set_ylim(min(-4, min_ci - 3), max(100, max_ci + 4))
    ax.set_xlabel('Revisit interval (seconds, log scale)', fontsize=13)
    ax.set_ylabel('Frame MSE reduction vs RR (%)', fontsize=13)
    ax.tick_params(labelsize=11, colors='#343434')
    ax.grid(axis='y', linewidth=.7, color='#DADADA')
    ax.set_axisbelow(True)
    ax.axhline(0, color='#A3A3A3', linewidth=.9, zorder=1)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color('#909090')

    fig.legend(plot_handles, [label for _, label, _, _ in SERIES], ncol=3, loc='lower left',
               bbox_to_anchor=(.122, .114), frameon=False, fontsize=11.4, columnspacing=1.48)
    cohort_handles = [Line2D([0], [0], color='#515151', linestyle=linestyle, linewidth=2)
                      for linestyle in ('-', '--')]
    fig.legend(cohort_handles, ['All paths', 'Drop RETRO_ID 4'], ncol=2, loc='lower left',
               bbox_to_anchor=(.122, .062), frameon=False, fontsize=10.9, columnspacing=1.5)
    fig.text(.137, .052, '95% paired-day intervals. Path-averaged CH₄. Exploratory, validation previously inspected.',
             size=9.55, color='#4F4F4F')
    fig.text(.137, .022, 'MIRICO only. Chilbolton is a separate site with a different archive.',
             size=9.55, color='#4F4F4F')
    fig.savefig(target, dpi=235, metadata={'Title': 'MIRICO validation: source of MSE reduction',
                                          'Description': 'Path-average methane concentrations; exploratory non-blind archive replay.'})
    plt.close(fig)
    print(f'{target} | matplotlib {matplotlib.__version__} | four logged intervals, two path sets')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('target', type=Path)
    arguments = parser.parse_args()
    plot(arguments.source, arguments.target)
