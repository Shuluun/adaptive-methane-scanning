"""Estimate STFC methane and wind timescales from the archived observations."""

import argparse
import hashlib
import json
from pathlib import Path
import platform
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from chilbolton import beam_frames, mass_frames


HORIZONS = (7.67, 50, 60, 120, 300, 480, 600)
HARDWARE = {7.67: 'Simulated default', 50: 'Oct 28 proposal', 60: 'Target', 480: 'Current'}
THRESHOLDS = {'1e': 1 / np.e, 'half': .5}
SEED = 271828
N_BOOT = 10_000
GOLD = '#B29409'
GREY = '#777777'


def load_chilbolton(root):
    records = []
    for file, path, _, _, frame in beam_frames(root):
        records.append(frame.assign(event=file.parent.name, path=path))
    return pd.concat(records, ignore_index=True)


def read_windows(path):
    records = pd.read_csv(path, keep_default_na=False)
    clocks = ['core_start', 'core_end', 'background_start', 'background_end']
    for name in clocks:
        if records[name].str.endswith('Z').any():
            records[name] = pd.to_datetime(records[name].replace('', None), utc=True).dt.tz_localize(None)
        else:
            records[name] = pd.to_datetime(
                (records.date + ' ' + records[name]).where(records[name] != ''),
                format='%Y-%m-%d %H:%M:%S',
            )
    return records


def block_counts(blocks):
    return np.random.default_rng(SEED).multinomial(
        len(blocks), np.repeat(1 / len(blocks), len(blocks)), size=N_BOOT,
    )


def spread_seconds(series):
    return (series - series.iloc[0]).dt.total_seconds().to_numpy()


def select_time(frame, left, right):
    return frame.loc[(frame.time >= left) & (frame.time < right)]


def spectral_quality(frame):
    value, error = frame.ch4_ppmv, frame.error_ppmv
    return frame.loc[np.isfinite(value) & np.isfinite(error) & (value > 0)
                     & (error > 0) & (error <= np.maximum(.1, .2 * value))]


def acf_bins(t, y, errors, cadence, max_lag, min_pairs):
    """Accumulate products on native lag bins using observed time differences."""
    center = y - y.mean()
    variance = np.mean(center ** 2)
    if variance <= 0:
        return []
    size = int(np.ceil(max_lag / cadence)) + 1
    counts = np.zeros(size, dtype=np.int64)
    products = np.zeros(size)
    durations = np.zeros(size)
    for offset in range(1, len(t)):
        lag = t[offset:] - t[:-offset]
        if lag.min() > max_lag:
            break
        valid = (lag >= cadence / 2) & (lag <= max_lag)
        which = np.floor(lag[valid] / cadence + .5).astype(int)
        counts += np.bincount(which, minlength=size)
        products += np.bincount(which, weights=(center[:-offset] * center[offset:])[valid], minlength=size)
        durations += np.bincount(which, weights=lag[valid], minlength=size)
    return [dict(lag_bin=k, lag_s=durations[k] / counts[k], n_pairs=counts[k],
                 acf=products[k] / counts[k] / variance,
                 noise_variance_fraction=np.mean(errors ** 2) / variance)
            for k in range(1, size) if counts[k] >= min_pairs]


def crossing(lags, curve, level):
    """Return the measurement bracket and an interpolation only between positive lags."""
    lags, curve = np.asarray(lags), np.asarray(curve)
    hits = np.flatnonzero(curve <= level)
    if not len(hits):
        return (lags[-1], np.inf, np.nan)
    edge = int(hits[0])
    if not edge:
        return (0., lags[0], np.nan)
    low, high = lags[edge - 1:edge + 1]
    y0, y1 = curve[edge - 1:edge + 1]
    return (low, high, low + (high - low) * (y0 - level) / (y0 - y1))


def make_acf(observations, windows, mirico):
    results, eligibility = [], []
    min_core, min_background, min_pairs, max_lag = (10, 5, 5, 600) if mirico else (60, 15, 30, 300)
    for window in windows.itertuples(index=False):
        if pd.isna(window.background_start):
            continue
        event_data = (observations if mirico else observations.loc[observations.event == window.event])
        groups = select_time(event_data, window.background_start, window.core_end).groupby('path')
        for path, rows in groups:
            rows = spectral_quality(rows).groupby('time', as_index=False).median(numeric_only=True)
            core = select_time(rows, window.core_start, window.core_end)
            background = select_time(rows, window.background_start, window.background_end)
            info = dict(event=window.event, date=window.date, path=path,
                        n_core=len(core), n_background=len(background))
            eligibility.append(info)
            if len(core) < min_core or len(background) < min_background:
                continue
            base = background.ch4_ppmv.median()
            y = core.ch4_ppmv.to_numpy() - base
            errors = core.error_ppmv.to_numpy()
            t = spread_seconds(core.time)
            cadence = 120 if mirico else int(np.rint(np.median(np.diff(t))))
            if cadence <= 0:
                continue
            strong = bool(np.quantile(y, .9) >= max(.1, 3 * np.median(errors)))
            info.update(background_ppmv=base, core_p90_enhancement_ppmv=np.quantile(y, .9),
                        median_error_ppmv=np.median(errors), actual_cadence_s=np.median(np.diff(t)),
                        high_signal=strong, cadence_group=cadence)
            for result in acf_bins(t, y, errors, cadence, max_lag, min_pairs):
                results.append(info | result)
    return pd.DataFrame(results), pd.DataFrame(eligibility)


def crossing_table(acfs):
    rows = []
    for (event, path), subset in acfs.groupby(['event', 'path']):
        subset = subset.sort_values('lag_bin')
        for threshold, level in THRESHOLDS.items():
            low, high, interp = crossing(subset.lag_s, subset.acf, level)
            rows.append(dict(event=event, date=subset.date.iloc[0], path=path,
                             threshold=threshold, lo_s=low, hi_s=high, interp_s=interp,
                             high_signal=subset.high_signal.iloc[0],
                             first_lag_s=subset.lag_s.iloc[0],
                             last_lag_s=subset.lag_s.iloc[-1]))
    return pd.DataFrame(rows)


def weighted_medians(values, weights):
    order = np.argsort(values)
    values = values[order]
    accumulated = np.cumsum(weights[:, order], axis=1)
    total = accumulated[:, -1:]
    left = np.argmax(accumulated >= (total + 1) // 2, axis=1)
    right = np.argmax(accumulated >= (total + 2) // 2, axis=1)
    return np.where(total[:, 0] > 0, (values[left] + values[right]) / 2, np.nan)


def interval_quantile(values, p, upper=False):
    return np.quantile(values[~np.isnan(values)], p, method='higher' if upper else 'lower')


def summarize_crossings(table, blocks):
    output = []
    for selection, data in [('all', table), ('high_signal', table.loc[table.high_signal])]:
        for threshold, subset in data.groupby('threshold', sort=False):
            left, right = subset.lo_s.to_numpy(), subset.hi_s.to_numpy()
            if subset.empty:
                continue
            w = block_counts(blocks)[:, pd.Index(blocks).get_indexer(subset.event)]
            low, high = weighted_medians(left, w), weighted_medians(right, w)
            leave = [[rest.lo_s.median(), rest.hi_s.median()] for day in subset.date.unique()
                     if len(rest := subset.loc[subset.date != day])]
            output.append(dict(selection=selection, threshold=threshold, n_path_events=len(subset),
                               n_paths=subset.path.nunique(), n_events=subset.event.nunique(),
                               left_censored_n=int((left == 0).sum()),
                               right_censored_n=int(np.isinf(right).sum()),
                               tau_lo_s=np.median(left), tau_hi_s=np.median(right),
                               bootstrap_lo_s=interval_quantile(low, .025),
                               bootstrap_hi_s=interval_quantile(high, .975, upper=True),
                               bootstrap_valid_fraction=float(np.isfinite(low).mean()),
                               leave_day_out_lo_s=min(pair[0] for pair in leave) if leave else np.nan,
                               leave_day_out_hi_s=max(pair[1] for pair in leave) if leave else np.nan))
    return pd.DataFrame(output)


def pooled_crossings(acfs, blocks, w):
    """MIRICO exploratory estimator, with stable event support required per lag."""
    paths = np.sort(acfs.path.unique())
    lag_count = acfs.lag_bin.max()
    shape = (len(blocks), len(paths), lag_count)
    size = np.zeros(shape)
    numer = np.zeros(shape)
    lags = np.zeros(shape)
    for row in acfs.itertuples(index=False):
        cell = (blocks.index(row.event), int(np.searchsorted(paths, row.path)), row.lag_bin - 1)
        size[cell] = row.n_pairs
        numer[cell] = row.n_pairs * row.acf
        lags[cell] = row.n_pairs * row.lag_s
    n, avg, times = [np.einsum('ij,jkl->ikl', w, data) for data in (size, numer, lags)]
    support = np.einsum('ij,jkl->ikl', w > 0, (size > 0).astype(int))
    usable = (n >= 30) & (support >= 2)
    with np.errstate(divide='ignore', invalid='ignore'):
        return paths, avg / n, times / n, usable, n


def summarize_pooled(acfs, blocks):
    weights = np.vstack([np.ones((1, len(blocks)), dtype=int), block_counts(blocks)])
    paths, curves, times, usable, counts = pooled_crossings(acfs, blocks, weights)
    path_rows = []
    for j, path in enumerate(paths):
        for k in np.flatnonzero(usable[0, j]):
            path_rows.append(dict(path=path, lag_bin=k + 1, lag_s=times[0, j, k],
                                  n_pairs=int(counts[0, j, k]), acf=curves[0, j, k], cadence_group=120))
    rows = []
    cross_rows = []
    for threshold, level in THRESHOLDS.items():
        supported = usable.any(axis=2)
        crossing_bounds = np.full((len(weights), len(paths), 2), np.nan)
        for draw, path_index in zip(*np.nonzero(supported)):
            mask = usable[draw, path_index]
            lo, hi, interp = crossing(times[draw, path_index, mask], curves[draw, path_index, mask], level)
            crossing_bounds[draw, path_index] = lo, hi
            if draw == 0:
                cross_rows.append(dict(path=paths[path_index], threshold=threshold, lo_s=lo, hi_s=hi, interp_s=interp))
        if not supported[0].any():
            continue
        with np.errstate(invalid='ignore'):
            point = np.nanmedian(crossing_bounds[supported.any(axis=1)], axis=1)
        valid = supported[1:].any(axis=1).mean()
        boot_lo = interval_quantile(point[1:, 0], .025) if valid >= .95 else np.nan
        boot_hi = interval_quantile(point[1:, 1], .975, upper=True) if valid >= .95 else np.nan
        rows.append(dict(selection='exploratory_pooled', threshold=threshold,
                         n_paths=int(supported[0].sum()), n_events=len(blocks),
                         left_censored_n=int((crossing_bounds[0, :, 0] == 0).sum()),
                         right_censored_n=int(np.isinf(crossing_bounds[0, :, 1]).sum()),
                         tau_lo_s=point[0, 0], tau_hi_s=point[0, 1],
                         bootstrap_lo_s=boot_lo, bootstrap_hi_s=boot_hi, bootstrap_valid_fraction=valid))
    return pd.DataFrame(rows), pd.DataFrame(path_rows), pd.DataFrame(cross_rows)


def wind_series(rows, mirico, filtered, spacing_s=None):
    rows = rows[['time', 'wind_x_ms', 'wind_y_ms']].copy()
    values = rows[['wind_x_ms', 'wind_y_ms']].to_numpy()
    speed = np.hypot(*values.T)
    good = np.isfinite(speed) & (speed > 0)
    if filtered:
        good &= (speed >= .2) & (speed <= 20)
    rows = rows.loc[good].copy()
    if not mirico:
        rows['time'] = rows.time.dt.round('s')
    rows = rows.groupby('time', as_index=False).mean()
    x, y = rows.wind_x_ms.to_numpy(), rows.wind_y_ms.to_numpy()
    speed = np.hypot(x, y)
    good = speed >= .2 if filtered else speed > 0
    rows = rows.loc[good].reset_index(drop=True)
    theta, speed = np.arctan2(y[good], x[good]), speed[good]
    if spacing_s is not None:
        keep = ~rows.time.dt.floor(f'{spacing_s}s').duplicated().to_numpy()
        rows, theta, speed = rows.loc[keep].reset_index(drop=True), theta[keep], speed[keep]
    return rows, theta, speed


def wind_windows(t, theta, horizon, window_limit):
    """Return circular statistics on sampling-supported scan windows."""
    gap = np.diff(t)
    if not len(gap):
        return np.array([]), np.array([])
    gap_cap = min(2 * max(1., float(np.quantile(gap, .9))), horizon / 2)
    starts = np.arange(len(t))
    ends = np.searchsorted(t, t + horizon + 1e-7, side='right') - 1
    bad_total = np.r_[0, np.cumsum(gap > gap_cap + 1e-7)]
    valid = ((t + horizon <= window_limit) & (ends - starts >= 2) & (t[ends] - t >= .75 * horizon)
             & (bad_total[ends] == bad_total[starts]))
    starts, ends = starts[valid], ends[valid]
    if not len(starts):
        return np.array([]), np.array([])
    c, s = [np.r_[0., np.cumsum(func(theta))] for func in (np.cos, np.sin)]
    resultants = np.hypot(c[ends + 1] - c[starts], s[ends + 1] - s[starts]) / (ends + 1 - starts)
    std = np.rad2deg(np.sqrt(-2 * np.log(np.clip(resultants, 1e-15, 1))))
    max_angle = np.empty(len(starts))
    for first in range(0, len(starts), 512):
        i, j = starts[first:first + 512], ends[first:first + 512]
        index = i[:, None] + np.arange(int((j - i).max()) + 1)
        delta = theta[np.minimum(index, j[:, None])] - theta[i, None]
        max_angle[first:first + len(i)] = np.rad2deg(np.abs((delta + np.pi) % (2 * np.pi) - np.pi)).max(axis=1)
    return std, max_angle


def wind_statistics(observations, windows, mirico, spacing_s=None):
    events, outputs, coverage, speeds = [], [], [], []
    blocks = list(windows.block.unique())
    population = block_counts(blocks)
    for filtered in (True, False):
        starts = {h: [] for h in HORIZONS}
        for window in windows.itertuples(index=False):
            source = observations if mirico else observations.loc[observations.event == window.event]
            core = select_time(source, window.core_start, window.core_end)
            series, angle, speed = wind_series(core, mirico, filtered, spacing_s)
            if len(series) < 3:
                continue
            speeds.extend(dict(selection='quality_filter' if filtered else 'nonzero_only', event=window.event,
                               speed_ms=value) for value in speed)
            t = spread_seconds(series.time)
            gaps = np.diff(t)
            coverage.append(dict(filtered=filtered, event=window.event, wind_rows=len(series),
                                 source_rows=len(core), cadence_median_s=np.median(gaps),
                                 cadence_p90_s=np.quantile(gaps, .9), max_gap_s=gaps.max(),
                                 equal_one_s_n=int(np.sum(np.isclose(gaps, 1)))))
            for horizon in HORIZONS:
                limit = (window.core_end - series.time.iloc[0]).total_seconds()
                std, maximum = wind_windows(t, angle, horizon, limit)
                if not len(std):
                    continue
                row = dict(event=window.event, block=window.block, date=window.date,
                           filtered=filtered, window_s=horizon, n_windows=len(std),
                           exceed_22p5_n=int((maximum > 22.5 + 1e-9).sum()),
                           exceed_45_n=int((maximum > 45 + 1e-9).sum()),
                           median_circular_sd_deg=np.median(std))
                events.append(row)
                starts[horizon].append((row, std))
        for horizon, samples in starts.items():
            row = dict(filtered=filtered, window_s=horizon, n_windows=0, n_blocks=0,
                       n_days=0, bootstrap_valid_fraction=0.)
            if not samples:
                outputs.append(row)
                continue
            frame = pd.DataFrame([result for result, _ in samples])
            totals = frame.groupby('block').sum(numeric_only=True).reindex(blocks, fill_value=0.)
            n_draw = np.einsum('ij,j->i', population, totals.n_windows.to_numpy())
            row.update(n_windows=int(frame.n_windows.sum()), n_blocks=frame.block.nunique(),
                       n_days=frame.date.nunique(), bootstrap_valid_fraction=float((n_draw > 0).mean()),
                       median_circular_sd_deg=np.median(np.concatenate([std for _, std in samples])))
            for col in ('22p5', '45'):
                exceed = f'exceed_{col}_n'
                numerator = np.einsum('ij,j->i', population, totals[exceed].to_numpy())
                draw = numerator[n_draw > 0] / n_draw[n_draw > 0]
                by_date = frame.groupby('date')[[exceed, 'n_windows']].sum()
                adjusted = (by_date.sum() - by_date)
                sensitivity = (adjusted[exceed] / adjusted.n_windows).dropna()
                ci = np.quantile(draw, [.025, .975]) if row['n_blocks'] >= 2 else [np.nan, np.nan]
                row.update({f'p_gt_{col}': frame[exceed].sum() / row['n_windows'],
                            f'p_gt_{col}_lo': ci[0],
                            f'p_gt_{col}_hi': ci[1],
                            f'p_gt_{col}_leave_day_out_lo': sensitivity.min(),
                            f'p_gt_{col}_leave_day_out_hi': sensitivity.max()})
            outputs.append(row)
    return (pd.DataFrame(outputs), pd.DataFrame(events), pd.DataFrame(coverage),
            pd.DataFrame(speeds).groupby('selection').speed_ms.quantile([.05, .25, .5, .75, .95]).unstack())


def release_rates(windows, raw):
    mass = pd.concat([d for _, d, _ in mass_frames(raw)], ignore_index=True)
    rows = []
    for window in windows.itertuples(index=False):
        core = select_time(mass, window.core_start, window.core_end).sort_values('time')
        gradient = -np.polyfit(spread_seconds(core.time) / 3600, core.mass_kg, deg=1)[0]
        rows.append(dict(event=window.event, n_weight_rows=len(core), estimated_cylinder_loss_kg_h=gradient))
    return pd.DataFrame(rows)


def build_scan_table(tau, wind, mirico):
    primary = tau.loc[tau.threshold == '1e'].iloc[0] if len(tau) else None
    out = wind.loc[wind.filtered & wind.window_s.isin(HARDWARE)].copy()
    out.insert(0, 'scan', out.window_s.map(HARDWARE))
    out.insert(2, 'tau_basis', 'exploratory_pooled' if mirico else 'event_path_median')
    for dst, src in [('r_lo', 'tau_hi_s'), ('r_hi', 'tau_lo_s'),
                     ('r_boot_lo', 'bootstrap_hi_s'), ('r_boot_hi', 'bootstrap_lo_s')]:
        with np.errstate(divide='ignore'):
            out[dst] = out.window_s / float(primary[src]) if primary is not None else np.nan
    return out[['scan', 'window_s', 'tau_basis', 'r_lo', 'r_hi', 'r_boot_lo', 'r_boot_hi',
                'p_gt_22p5', 'p_gt_22p5_lo', 'p_gt_22p5_hi', 'n_windows', 'n_blocks', 'n_days',
                'bootstrap_valid_fraction']]


def plot_acf(acfs, output, mirico):
    if acfs.empty:
        return
    paths = range(11) if mirico else range(1, 8)
    fig, axes = plt.subplots(int(np.ceil(len(paths) / 3)), 3, figsize=(11, 2.4 * np.ceil(len(paths) / 3)),
                             squeeze=False, layout='constrained')
    for i, path in enumerate(paths):
        axis = axes.flat[i]
        rows = acfs.loc[acfs.path == path]
        if rows.empty:
            axis.text(.5, .5, 'Insufficient lag pairs', transform=axis.transAxes, ha='center', color=GREY)
        else:
            axis.plot(0, 1, 'o', color='#333333', ms=3)
        for cadence, g in rows.groupby('cadence_group'):
            curve = g.groupby('lag_bin')[['lag_s', 'acf']].mean().sort_index()
            color = GOLD if cadence <= 3 or cadence == 120 else GREY
            style = ':' if cadence == 10 else '-'
            axis.plot(curve.lag_s, curve.acf, linestyle=style, marker='.', color=color,
                      lw=1, ms=3, label=f'{cadence} s lag grid')
            lo, hi, _ = crossing(curve.lag_s, curve.acf, 1 / np.e)
            if np.isfinite(hi):
                axis.axvspan(lo, hi, color=color, alpha=.14)
        axis.axhline(1 / np.e, lw=.8, color='#999999', ls='--')
        axis.set(title=f'Path {path}', xlabel='Measured lag (s)', ylabel='ACF', ylim=(-.35, 1.15),
                 xlim=(0, 600 if mirico else 300))
        if not mirico:
            axis.set_xscale('symlog', linthresh=10)
            axis.set_xticks([0, 5, 10, 20, 50, 100, 300], labels=['0', '5', '10', '20', '50', '100', '300'])
        if not rows.empty:
            axis.legend(loc='upper right', fontsize=7, frameon=False)
    for j in range(len(paths), axes.size):
        axes.flat[j].axis('off')
    subtitle = 'MIRICO · exploratory event pool' if mirico else 'Chilbolton · path means by revisit interval'
    fig.suptitle(f'Methane autocorrelation | {subtitle}')
    fig.savefig(output, dpi=180)
    plt.close(fig)


def plot_wind(wind, output):
    relevant = wind.loc[wind.filtered].sort_values('window_s')
    fig, axis = plt.subplots(figsize=(8.3, 4.3), layout='constrained')
    x = relevant.window_s.to_numpy()
    for label, key, color in [('>22.5°', '22p5', GOLD), ('>45°', '45', GREY)]:
        axis.plot(x, relevant[f'p_gt_{key}'] * 100, 'o-', label=label, color=color, lw=1.5, ms=4)
        axis.fill_between(x, relevant[f'p_gt_{key}_lo'] * 100,
                          relevant[f'p_gt_{key}_hi'] * 100, alpha=.12, color=color)
    for seconds in HARDWARE:
        axis.axvline(seconds, color='#aaaaaa', lw=.8, ls=':')
    axis.set(xscale='log', xlabel='Observation window (s)', ylabel='Windows with an exceedance (%)',
             xticks=x, xticklabels=[f'{s:g}' for s in x], ylim=(0, 102), yticks=[0, 20, 40, 60, 80, 100])
    axis.tick_params(axis='x', labelrotation=35)
    axis.legend(frameon=False, loc='lower right')
    fig.savefig(output, dpi=180)
    plt.close(fig)


def save_csv(frame, out, name, **kwargs):
    frame.to_csv(out / f'{name}.csv', index=False, float_format='%.9g', **kwargs)


def run(site, raw, windows_file, protocol, out):
    mirico = site == 'mirico'
    if mirico:
        from mirico import load_mirico
        raw_files = sorted(raw.glob('*.nc'))
        observations = load_mirico(raw)
    else:
        raw_files = sorted(path for path in raw.rglob('*') if path.is_file() and path.suffix.lower() in ('.txt', '.csv'))
        observations = load_chilbolton(raw)
    windows = read_windows(windows_file)
    if mirico:
        windows['block'] = windows.event
    out.mkdir(parents=True, exist_ok=True)
    acfs, eligibility = make_acf(observations, windows, mirico)
    if mirico:
        tau, path_acfs, path_crossings = summarize_pooled(acfs, list(windows.event))
        save_csv(path_acfs, out, 'acf_pooled')
    else:
        path_crossings = crossing_table(acfs)
        tau = summarize_crossings(path_crossings, list(path_crossings.event.unique()))
        path_acfs = acfs
        save_csv(release_rates(windows, raw), out, 'release_rates')
    save_csv(eligibility, out, 'acf_eligibility')
    save_csv(acfs, out, 'acf_by_event_path')
    save_csv(path_crossings, out, 'tau_by_path' if mirico else 'tau_by_event_path')
    save_csv(tau, out, 'tau_summary')
    wind, wind_events, coverage, wind_speed = wind_statistics(observations, windows, mirico)
    save_csv(wind, out, 'wind_summary')
    save_csv(wind_events, out, 'wind_by_event')
    save_csv(coverage, out, 'wind_sampling')
    save_csv(wind_speed.reset_index().rename(columns={.05:'p05_ms', .25:'p25_ms', .5:'p50_ms', .75:'p75_ms', .95:'p95_ms'}),
             out, 'wind_speed')
    if mirico:
        primary = build_scan_table(pd.DataFrame(), wind, mirico)
        primary['tau_basis'] = 'primary_not_identified'
        save_csv(primary, out, 'scan_table_primary')
        save_csv(build_scan_table(tau, wind, mirico), out, 'scan_table')
    else:
        save_csv(build_scan_table(tau, wind, mirico), out, 'scan_table')
        coarse, _, coarse_coverage, _ = wind_statistics(observations, windows, mirico, spacing_s=10)
        save_csv(coarse, out, 'wind_sensitivity_10s')
        save_csv(coarse_coverage, out, 'wind_sensitivity_10s_sampling')
    plot_acf(path_acfs, out / 'methane_acf.png', mirico)
    plot_wind(wind, out / 'wind_exceedance.png')
    files = raw_files + [windows_file, protocol] + sorted(Path(__file__).parent.glob('*.py'))
    environment = dict(site=site, seed=SEED, draws=N_BOOT, python=sys.version, os=platform.platform(),
                       numpy=np.__version__, pandas=pd.__version__, matplotlib=matplotlib.__version__,
                       command=sys.argv, working_tree='workspace root has no Git repository',
                       note='No training/split. Controls defined by independently audited windows.',
                       sha256={str(file): hashlib.sha256(file.read_bytes()).hexdigest() for file in files})
    if mirico:
        import scipy
        environment['scipy'] = scipy.__version__
    (out / 'run_metadata.json').write_text(json.dumps(environment, indent=2) + '\n', encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('site', choices=['chilbolton', 'mirico'])
    parser.add_argument('raw', type=Path)
    parser.add_argument('windows', type=Path)
    parser.add_argument('protocol', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    run(args.site, args.raw, args.windows, args.protocol, args.output)


if __name__ == '__main__':
    main()
