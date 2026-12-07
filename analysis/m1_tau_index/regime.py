"""Compute and plot the OU regime reference and the archive replay contrasts."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import platform
import sys

import numpy as np
import pandas as pd
import scipy

from ou_age import cost, whittle_indices


OUT = Path('outputs/m1_tau_index_20261206_001')
RR_COLOR = '#777777'
WFIX_COLOR = '#B29409'
WHITTLE_COLOR = '#19758E'
BURN = 4_096
COUNT = 32_768
BUDGET = 3


def fixed_distributions(weights):
    """Empirical steady age distribution for the original deterministic WFIX."""
    n = len(weights)
    anchors = n // math.gcd(n, BUDGET)
    rr_age, wfix_age = np.ones(n, dtype=int), np.ones(n, dtype=int)
    rr_history = []
    for t in range(2 * anchors):
        selected = (t * BUDGET + np.arange(BUDGET)) % n
        rr_age[selected] = 0
        if t >= anchors:
            rr_history.append(rr_age.copy())
        rr_age += 1
    passes = np.zeros(n)
    beams = np.arange(n)
    wfix_history = np.empty((COUNT, n), dtype=np.int32)
    increments = 1 / weights
    for t in range(BURN + COUNT):
        selected = np.lexsort((beams, passes))[:BUDGET]
        passes[selected] += increments[selected]
        wfix_age[selected] = 0
        if t >= BURN:
            wfix_history[t - BURN] = wfix_age
        wfix_age += 1
    return [np.array(h) for h in rr_history], [np.bincount(wfix_history[:, column]) for column in beams]


def whittle_expected(variance, tau, period):
    caps, indices = whittle_indices(variance, tau, period)
    beams = np.arange(len(tau))
    ages = np.ones(len(beams), dtype=np.int64)

    def choose(state):
        index = indices[beams, np.minimum(state, caps) - 1]
        return np.lexsort((beams, -index))[:BUDGET]

    seen = {}
    scores = []
    for t in range(BURN + COUNT):
        key = np.minimum(ages, caps).tobytes()
        if key in seen:
            period_len = t - seen[key]
            visited = np.zeros(len(beams), dtype=bool)
            # Traverse the cycle once to synchronize actual ages of visited paths.
            for _ in range(period_len):
                selected = choose(ages)
                visited[selected] = True
                ages[selected] = 0
                ages += 1
            stagnant = float(2 * variance[~visited].sum())
            exact = []
            for _ in range(period_len):
                ages[choose(ages)] = 0
                exact.append((cost(ages[visited] * period, variance[visited], tau[visited]).sum() + stagnant)
                             / len(beams))
                ages += 1
            return float(np.mean(exact)), period_len, int((~visited).sum())
        seen[key] = t
        ages[choose(ages)] = 0
        if t >= BURN:
            scores.append(float(cost(ages * period, variance, tau).mean()))
        ages += 1
    return float(np.mean(scores)), 0, None


def theory(verify_existing):
    beams = pd.read_csv(OUT / 'beam_params_dev.csv').query('drop_retro4 == 0')
    variance = beams.sigma2_ppm2.to_numpy()
    tau = beams.tau_model_s.to_numpy()
    median = float(np.median(tau))
    rr, wfix = fixed_distributions(beams.wfix_weight_ppm.to_numpy())
    actual = np.array([121.6, 243.2, 486.4, 972.8])
    steps = np.unique(np.r_[median * np.geomspace(.125, 64, 49), actual])
    saturation = 2 * np.sort(variance)[:-BUDGET].sum() / len(variance)
    rows = []
    for period in steps:
        m_rr = float(cost(np.asarray(rr) * period, variance, tau).mean())
        m_wfix = np.mean([
            counts @ cost(np.arange(len(counts)) * period, var, scale) / COUNT
            for counts, var, scale in zip(wfix, variance, tau)
        ])
        m_whittle, cycle, unvisited = whittle_expected(variance, tau, period)
        rows.append(dict(period_s=period, period_over_median_tau=period / median,
                         median_tau_s=median, archive_period=period in actual,
                         m1_rr_ppm2=m_rr, m1_wfix_ppm2=m_wfix, m1_whittle_ppm2=m_whittle,
                         wfix_vs_rr_pct=100 * (1 - m_wfix / m_rr),
                         whittle_vs_rr_pct=100 * (1 - m_whittle / m_rr),
                         whittle_vs_wfix_pct=100 * (1 - m_whittle / m_wfix),
                         saturated_optimum_m1_ppm2=saturation,
                         whittle_cycle_steps=cycle, whittle_cycle_unvisited_paths=unvisited,
                         evidence_scope='model with exploratory development inputs; all paths available'))
    path = OUT / 'regime_theory.csv'
    table = pd.DataFrame(rows)
    if verify_existing:
        saved = pd.read_csv(path, float_precision='round_trip')
        pd.testing.assert_frame_equal(table, saved, check_exact=True, check_dtype=False)
        print('PASS theoretical CSV reproduced exactly')
    else:
        with path.open('x', encoding='utf-8', newline='') as file:
            table.to_csv(file, index=False)
    print(f'{len(rows)} model points; median tau={median:.6f} s; saturation optimum={saturation:.12g} ppm²')
    print(pd.DataFrame(rows).loc[lambda r: r.archive_period |
          r.period_over_median_tau.eq(r.period_over_median_tau.max()),
          ['period_s', 'period_over_median_tau', 'wfix_vs_rr_pct', 'whittle_vs_rr_pct',
           'whittle_vs_wfix_pct', 'whittle_cycle_unvisited_paths']].to_string(index=False))


def figure(replace_figure):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.font_manager import FontProperties
    from matplotlib.lines import Line2D

    curve = pd.read_csv(OUT / 'regime_theory.csv')
    median = curve.median_tau_s.iloc[0]
    fig, ax = plt.subplots(figsize=(11.2, 6.6))
    fig.subplots_adjust(left=.10, right=.97, top=.83, bottom=.32)
    ax.axhline(0, lw=1.1, ls='--', color=RR_COLOR, zorder=1)
    ax.plot(curve.period_over_median_tau, curve.wfix_vs_rr_pct,
            color=WFIX_COLOR, lw=2.2, zorder=2)
    ax.plot(curve.period_over_median_tau, curve.whittle_vs_rr_pct,
            color=WHITTLE_COLOR, lw=2.2, zorder=2)
    markers = {'dev': ('o', .98), 'val': ('s', 1.02)}
    for phase, (mark, offset) in markers.items():
        table = pd.read_csv(OUT / f'm1_results_{phase}.csv').query('drop_retro4 == 0')
        for policy, color in [('WFIX', WFIX_COLOR), ('W-whittle', WHITTLE_COLOR)]:
            values = table.loc[table.policy.eq(policy)].sort_values('period_s')
            pos = values.period_s / median * offset
            low, high = values.vs_rr_ci_low, values.vs_rr_ci_high
            ax.vlines(pos, low, high, color=color, lw=1.3, alpha=.9, zorder=3)
            ax.plot(pos, values.vs_rr_pct, linestyle='none', marker=mark, color=color,
                    markerfacecolor=color if phase == 'val' else 'white', markersize=6.2, zorder=4)
    handles = [
        Line2D([], [], color=RR_COLOR, ls='--', label='RR reference'),
        Line2D([], [], color=WFIX_COLOR, lw=2.2, label='WFIX model / replay'),
        Line2D([], [], color=WHITTLE_COLOR, lw=2.2, label='W-whittle model / replay'),
        Line2D([], [], color='#333333', marker='o', markerfacecolor='white', ls='none',
               label='MIRICO development'),
        Line2D([], [], color='#333333', marker='s', ls='none', label='MIRICO validation'),
    ]
    chil_path = OUT / 'chilbolton_m1.csv'
    caption = 'Exploratory, path averaged; sites differ. Vertical bars show paired 95% intervals.'
    if chil_path.exists():
        ch = pd.read_csv(chil_path).query('policy == "W-greedy"')
        pos = ch.period_s / ch.median_fold_tau_s
        ax.vlines(pos, -ch.delta_pct_hi, -ch.delta_pct_lo, color='#32383F', lw=1.4, zorder=3)
        ax.plot(pos, -ch.delta_pct, color='#32383F', marker='D', markerfacecolor='white',
                linestyle='none', markersize=7, zorder=4)
        handles.append(Line2D([], [], color='#32383F', marker='D', markerfacecolor='white',
                              ls='none', label='Chilbolton W-greedy'))
        caption += '\nChilbolton uses full-scan period and time-integrated MSE relative to P-fixed.'
    caption += '\nMIRICO uses the decision period; individual revisit gaps depend on the schedule.'
    ax.set_xscale('log')
    ax.set_xlabel('Nominal period (s) / median model time scale τ (s)', labelpad=9)
    ax.set_ylabel('Error reduction relative to the site baseline (%)')
    ax.grid(axis='y', color='#E5E8EA', lw=.8)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    fig.text(.10, .94, 'When does measurement age change the schedule?',
             fontsize=18, weight='bold', color='#172830')
    fig.text(.10, .89, 'OU model and archived methane-path replay', fontsize=11, color='#414E56')
    fig.legend(handles=handles, ncol=3, loc='upper left', bbox_to_anchor=(.096, .205),
               frameon=False, columnspacing=1.6, fontsize=8.9)
    chinese_font = Path('C:/Windows/Fonts/msyh.ttc')
    if chinese_font.exists():
        fig.text(.10, .103, '探索性，路径平均，两站不同',
                 fontproperties=FontProperties(fname=chinese_font), fontsize=8.5, color='#414E56')
        caption = caption.replace('Exploratory, path averaged; sites differ. ', '')
    fig.text(.10, .022, caption, fontsize=8.5, color='#414E56', linespacing=1.35)
    target = OUT / 'fig_regime.png'
    pending = OUT / 'fig_regime.tmp' if replace_figure else target
    with pending.open('xb') as image:
        fig.savefig(image, format='png', dpi=180, facecolor='white')
    if replace_figure:
        pending.replace(target)
    plt.close(fig)
    assert target.read_bytes().startswith(b'\x89PNG\r\n\x1a\n')
    print(f'PASS PNG signature, {target.stat().st_size} bytes; Chilbolton included={chil_path.exists()}; '
          f'matplotlib={matplotlib.__version__}')


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('stage', choices=('theory', 'figure'))
    cli.add_argument('--verify-existing', action='store_true')
    cli.add_argument('--replace-figure', action='store_true')
    args = cli.parse_args()
    stage = args.stage
    if stage == 'theory':
        theory(args.verify_existing)
    else:
        figure(args.replace_figure)
    names = [Path(__file__), Path(__file__).with_name('ou_age.py'), OUT / 'PROTOCOL_M1_W1.md',
             OUT / 'beam_params_dev.csv']
    if stage == 'figure':
        names.extend(OUT / f for f in ('regime_theory.csv', 'm1_results_dev.csv', 'm1_results_val.csv',
                                        'chilbolton_m1.csv') if (OUT / f).is_file())
    print(json.dumps(dict(command=[sys.executable, '-B', *sys.argv], seed=None,
                          python=platform.python_version(), pandas=pd.__version__, numpy=np.__version__,
                          scipy=scipy.__version__, hashes={f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                                                         for f in names}), ensure_ascii=False))


if __name__ == '__main__':
    main()
