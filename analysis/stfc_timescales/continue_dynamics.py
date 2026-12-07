"""Frozen-input diagnostics on Chilbolton transport and age of information."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import platform
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from analyze import block_counts, read_windows, select_time, spectral_quality, weighted_medians, wind_series
from chilbolton import beam_frames


SEED = 271828
GOLD = '#B29409'
GREY = '#777777'


def write(table, out, name):
    table.to_csv(out / f'{name}.csv', index=False, float_format='%.12g')


def confidence(draws):
    finite = draws[np.isfinite(draws)]
    return np.percentile(finite, [2.5, 97.5]) if len(finite) else (np.nan, np.nan)


def theil_sen(data, predictor, draws=None):
    x = data[predictor].to_numpy()
    y = data.tau_mid_s.to_numpy()
    i, j = np.triu_indices(len(data), 1)
    different = np.abs(x[i] - x[j]) > 1e-10
    i, j = i[different], j[different]
    if not len(i):
        return np.nan, np.nan, np.nan, np.nan
    slopes = (y[i] - y[j]) / (x[i] - x[j])
    slope = np.median(slopes)
    boot = []
    if draws is not None:
        for start in range(0, len(draws), 128):
            counts = draws[start:start + 128]
            boot.extend(weighted_medians(slopes, counts[:, i] * counts[:, j]))
    lo, hi = confidence(np.asarray(boot))
    return slope, np.median(y - slope * x), lo, hi


def prepare_transport(raw, windows, tau):
    wind_input = {}
    rays = {}
    lengths = []
    windows_by_key = windows.set_index('event')
    valid_keys = set(zip(tau.event, tau.path))
    analyzed_events = set(tau.event)
    for filename, path, angle, length, frame in beam_frames(raw):
        event = filename.parent.name
        if event not in analyzed_events:
            continue
        window = windows_by_key.loc[event]
        wind_input.setdefault(event, []).append(select_time(frame, window.core_start, window.core_end))
        data = spectral_quality(frame).groupby('time', as_index=False).ch4_ppmv.median()
        core = select_time(data, window.core_start, window.core_end)
        x = (core.time - window.core_start).dt.total_seconds().to_numpy()
        if len(core) >= 2:
            rays.setdefault(event, {})[path] = (x, core.ch4_ppmv.to_numpy())
        if (event, path) in valid_keys:
            lengths.append(dict(event=event, path=path, length_m=length, beam_angle_relative_deg=angle))
    wind_stats = []
    for event, items in wind_input.items():
        series, _, speed = wind_series(pd.concat(items, ignore_index=True), False, True)
        x, y = series.wind_x_ms.mean(), series.wind_y_ms.mean()
        wind_stats.append(dict(event=event, wind_speed_median_ms=np.median(speed),
                               wind_angle_vector_deg=np.rad2deg(np.arctan2(y, x)) % 360,
                               wind_clock_count=len(speed)))
    joined = tau.merge(pd.DataFrame(lengths), on=['event', 'path'], validate='one_to_one')
    joined = joined.merge(pd.DataFrame(wind_stats), on='event', validate='many_to_one')
    joined['tau_mid_s'] = (joined.lo_s + joined.hi_s) / 2
    joined['inverse_u_s_per_m'] = 1 / joined.wind_speed_median_ms
    joined['l_over_u_s'] = joined.length_m * joined.inverse_u_s_per_m
    joined['tau_times_u_m'] = joined.tau_mid_s * joined.wind_speed_median_ms
    return joined, rays


def transport_fits(joined):
    result = []
    cases = [('all_midpoint', joined), ('omit_left_censored', joined.loc[joined.lo_s > 0]),
             ('high_signal', joined.loc[joined.high_signal])]
    for day in joined.date.unique():
        cases.append((f'omit_{day}', joined.loc[joined.date != day]))
    for name, subset in cases:
        events = pd.Index(subset.event.unique())
        draws = block_counts(list(events))[:, events.get_indexer(subset.event)]
        for predictor in ('inverse_u_s_per_m', 'l_over_u_s'):
            slope, intercept, lower, upper = theil_sen(subset, predictor, draws)
            result.append(dict(subset=name, predictor=predictor, n_rows=len(subset),
                               n_events=len(events), slope=slope, slope_lo=lower,
                               slope_hi=upper, intercept_s=intercept))
    return pd.DataFrame(result)


def length_scale(joined):
    result = []
    cases = [('all_midpoint', joined), ('omit_left_censored', joined.loc[joined.lo_s > 0]),
             ('high_signal', joined.loc[joined.high_signal])]
    for name, subset in cases:
        cases_events = pd.Index(subset.event.unique())
        draws = block_counts(list(cases_events))[:, cases_events.get_indexer(subset.event)]
        values = subset.tau_times_u_m.to_numpy()
        lo, hi = confidence(weighted_medians(values, draws))
        p25, med, p75 = np.quantile(values, [.25, .5, .75])
        event_medians = subset.groupby('event').tau_times_u_m.median()
        censor_lo = np.median(subset.lo_s * subset.wind_speed_median_ms)
        censor_hi = np.median(subset.hi_s * subset.wind_speed_median_ms)
        result.append(dict(subset=name, n_events=len(event_medians), n_rows=len(values), median_m=med,
                           p25_m=p25, p75_m=p75, median_lo_m=lo, median_hi_m=hi,
                           resolution_median_lo_m=censor_lo, resolution_median_hi_m=censor_hi,
                           event_median_min_m=event_medians.min(), event_median_max_m=event_medians.max(),
                           event_median_max_min_ratio=event_medians.max() / event_medians.min()))
    return pd.DataFrame(result)


def grid_series(t, values, grid):
    previous = np.searchsorted(t, grid, side='right') - 1
    raw_index = np.clip(previous, 0, len(t) - 2)
    gap = t[raw_index + 1] - t[raw_index]
    valid = (previous >= 0) & (previous < len(t) - 1) & (gap <= 3 * np.median(np.diff(t)))
    return np.where(valid, np.interp(grid, t, values), np.nan)


def lagged_pairs(rays, joined):
    context = joined.drop_duplicates('event').set_index('event')
    output = []
    for event, data in rays.items():
        horizon = max(series[0][-1] for series in data.values())
        grid = np.arange(0, horizon, 1.)
        signals = {path: grid_series(*series, grid) for path, series in data.items()}
        for ray_a, ray_b in itertools.combinations(sorted(signals), 2):
            a, b = signals[ray_a], signals[ray_b]
            candidates = []
            for lag in range(-120, 121, 5):
                if abs(lag) >= len(a):
                    continue
                start_a, start_b = max(-lag, 0), max(lag, 0)
                length = len(a) - abs(lag)
                x, y = a[start_a:start_a + length], b[start_b:start_b + length]
                valid = np.isfinite(x) & np.isfinite(y)
                if int(valid.sum()) >= 60 and x[valid].std() > 0 and y[valid].std() > 0:
                    r = np.corrcoef(x[valid], y[valid])[0, 1]
                    candidates.append((float(r), -abs(lag), -lag, int(valid.sum())))
            if not candidates:
                continue
            r, _, neg_lag, n = max(candidates)
            c = context.loc[event]
            output.append(dict(event=event, date=c.date, ray_a=ray_a, ray_b=ray_b,
                               wind_speed_median_ms=c.wind_speed_median_ms, wind_angle_vector_deg=c.wind_angle_vector_deg,
                               lag_b_after_a_s=-neg_lag, pair_count=n, peak_r=r, at_edge=abs(neg_lag) == 120))
    return pd.DataFrame(output)


def lag_association(pairs):
    events = pairs.assign(abs_lag_s=pairs.lag_b_after_a_s.abs()).groupby(['event', 'date'], as_index=False).agg(
        signed_mean_lag_s=('lag_b_after_a_s', 'mean'), abs_median_lag_s=('abs_lag_s', 'median'),
        median_peak_r=('peak_r', 'median'), edge_share=('at_edge', 'mean'),
        wind_speed_median_ms=('wind_speed_median_ms', 'first'), wind_angle_vector_deg=('wind_angle_vector_deg', 'first'))
    summaries = []
    for date in [None] + list(events.date.unique()):
        cases = events if date is None else events.loc[events.date != date]
        rho = spearmanr(cases.abs_median_lag_s, cases.wind_speed_median_ms).statistic if cases.abs_median_lag_s.nunique() > 1 else np.nan
        theta = np.deg2rad(cases.wind_angle_vector_deg.to_numpy())
        y = cases.signed_mean_lag_s.to_numpy()
        x = np.column_stack([np.ones(len(y)), np.cos(theta), np.sin(theta)])
        coefficient = np.linalg.lstsq(x, y, rcond=None)[0]
        direction_r2 = 1 - np.sum((y - x @ coefficient)**2) / np.sum((y - y.mean())**2) if y.var() else np.nan
        summaries.append(dict(omit_day=date or 'none', n_events=len(cases), speed_spearman=rho,
                              signed_wind_harmonic_r2=direction_r2))
    return events, pd.DataFrame(summaries)


def q4(inputs, out):
    tau = pd.read_csv(inputs / 'chilbolton/tau_by_event_path.csv')
    tau = tau.loc[(tau.threshold == '1e') & np.isfinite(tau.hi_s)]
    joined, rays = prepare_transport(inputs / 'chilbolton_extracted', read_windows(inputs / 'chilbolton_release_windows.csv'), tau)
    fits = transport_fits(joined)
    lengths = length_scale(joined)
    pairs = lagged_pairs(rays, joined)
    events, lag_fit = lag_association(pairs)
    extrapolate = pd.DataFrame(dict(footprint_m=[1, 5, 10], reference_wind_ms=2.7))
    extrapolate['kinematic_seconds'] = extrapolate.footprint_m / extrapolate.reference_wind_ms
    extrapolate['status'] = 'conditional geometric extrapolation; no hardware validation'
    for name, frame in dict(tau_wind_rows=joined, transport_fits=fits, tau_u_length=lengths,
                            cross_correlation_peaks=pairs, cross_correlation_by_event=events,
                            cross_correlation_wind=lag_fit, conditional_footprint=extrapolate).items():
        write(frame, out, name)


def integrate_age(lags, rho, horizon):
    x = np.r_[0., lags]
    # Finite empirical ACF bins can exceed one in magnitude; the increment variance cannot.
    err = 2 * (1 - np.clip(np.r_[1., rho], -1, 1))
    last = min(horizon, x[-1])
    grid = np.r_[x[x < last], last]
    observed = np.trapezoid(np.interp(grid, x, err), grid)
    tail = max(0., horizon - last)
    return np.asarray([observed, observed + 2 * tail, observed + 4 * tail]) / horizon


def q5(inputs, out):
    acfs = pd.read_csv(inputs / 'chilbolton/acf_by_event_path.csv')
    horizon = sorted(set(range(5, 601, 5)) | {7.67, 50., 60., 480.})
    cases = [(key, rows.sort_values('lag_s')) for key, rows in acfs.groupby(['event', 'path'])]
    ordered = pd.Index(acfs.event.unique())
    draws = block_counts(list(ordered))[:, ordered.get_indexer([key[0] for key, _ in cases])]
    output, group_outputs = [], []
    for sweep in horizon:
        values = []
        for (event, path), group in cases:
            floor, center, ceiling = integrate_age(group.lag_s.to_numpy(), group.acf.to_numpy(), sweep)
            values.append([floor, center, ceiling])
            group_outputs.append(dict(event=event, path=path, period_s=sweep, tail_lo=floor,
                                      estimate=center, tail_hi=ceiling, last_lag_s=group.lag_s.max()))
        floor, center, ceiling = np.asarray(values).T
        lo, hi = confidence(weighted_medians(center, draws))
        low_bound = confidence(weighted_medians(floor, draws))[0]
        high_bound = confidence(weighted_medians(ceiling, draws))[1]
        output.append(dict(period_s=sweep, median=float(np.median(center)), boot_lo=lo, boot_hi=hi,
                           tail_lo=float(np.median(floor)), tail_hi=float(np.median(ceiling)),
                           joint_lo=low_bound, joint_hi=high_bound, n_groups=len(cases), n_events=len(ordered)))
    summary = pd.DataFrame(output)
    write(summary, out, 'staleness_curve')
    write(pd.DataFrame(group_outputs), out, 'staleness_by_path_event')
    fig, axis = plt.subplots(figsize=(8.5, 4.5), layout='constrained')
    axis.fill_between(summary.period_s, summary.joint_lo, summary.joint_hi, color=GREY, alpha=.13,
                      label='Release resampling + unobserved tail bounds')
    axis.fill_between(summary.period_s, summary.boot_lo, summary.boot_hi, color=GOLD, alpha=.23,
                      label='95% release resampling, ACF tail set to 0')
    axis.plot(summary.period_s, summary['median'], color=GOLD, lw=2, label='Median of event × path curves')
    for period in (7.67, 50, 60, 480):
        axis.axvline(period, ls=':', lw=1, color=GREY)
        row = summary.loc[summary.period_s == period].iloc[0]
        axis.plot(period, row['median'], 'o', color=GOLD, ms=4)
    axis.set(xscale='log', xticks=[5, 7.67, 20, 50, 60, 120, 300, 480, 600],
             xticklabels=['5', '7.67', '20', '50', '60', '120', '300', '480', '600'],
             xlabel='Full sweep time (s)', ylabel='Expected stale-reading error / signal variance')
    axis.tick_params(axis='x', labelrotation=35)
    axis.legend(frameon=False, fontsize=8)
    fig.savefig(out / 'staleness_curve.png', dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('item', choices=['q4', 'q5'])
    parser.add_argument('input', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    (q4 if args.item == 'q4' else q5)(args.input, args.output)
    bases = [Path(__file__), args.input / 'chilbolton/tau_by_event_path.csv',
             args.input / 'chilbolton/acf_by_event_path.csv', args.input / 'chilbolton_release_windows.csv',
             Path('data/raw/stfc_chilbolton_2017/compressed_data_file.zip')]
    import scipy
    meta = dict(command=sys.argv, python=platform.python_version(), numpy=np.__version__,
                pandas=pd.__version__, scipy=scipy.__version__, matplotlib=matplotlib.__version__,
                seed=SEED, draws=10_000, sha256={str(f): hashlib.sha256(f.read_bytes()).hexdigest() for f in bases})
    (args.output / 'RUN.json').write_text(json.dumps(meta, indent=2), encoding='utf-8')


if __name__ == '__main__':
    main()
