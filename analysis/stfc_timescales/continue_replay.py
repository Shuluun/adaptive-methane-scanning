"""Causal equal-visit replay on Chilbolton archive tracks."""

import argparse
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import platform
import sys

import numpy as np
import pandas as pd

from analyze import read_windows, select_time, spectral_quality
from chilbolton import beam_frames
from continue_predict import load_chilbolton_events, fit_wind_response, wind_path_scores


PERIODS = (7.67, 50., 60., 480.)
POLICIES = ('P-fixed', 'P-last', 'P-wind', 'P-age')
REPEATS = 8
SEED = 271828


@dataclass(frozen=True)
class Ray:
    path: int
    sample_s: np.ndarray
    sample_ppmv: np.ndarray
    truth_s: np.ndarray
    truth_ppmv: np.ndarray
    native_s: float


def prepare_rays(extracted, windows):
    lookup = windows.set_index('event')
    rays = {event: [] for event in windows.event}
    for file, path, _, _, frame in beam_frames(extracted):
        event = file.parent.name
        if event not in lookup.index:
            continue
        window = lookup.loc[event]
        if pd.isna(window.background_start):
            continue
        rows = spectral_quality(frame).groupby('time', as_index=False).ch4_ppmv.median()
        background = select_time(rows, window.background_start, window.background_end)
        past = rows.loc[rows.time < window.core_end]
        core = select_time(past, window.core_start, window.core_end)
        if len(core) < 2 or len(background) < 15:
            continue
        base = background.ch4_ppmv.median()
        sample_s = (past.time - window.core_start).dt.total_seconds().to_numpy()
        truth_s = (core.time - window.core_start).dt.total_seconds().to_numpy()
        rays[event].append(Ray(path, sample_s, past.ch4_ppmv.to_numpy() - base,
                               truth_s, core.ch4_ppmv.to_numpy() - base,
                               float(np.median(np.diff(truth_s)))))
    return {event: sorted(items, key=lambda ray: ray.path) for event, items in rays.items() if len(items) >= 6}


def time_mean_square(ray, delivery_s, estimates, start, end):
    knot = np.unique(np.r_[start, end, ray.truth_s, delivery_s])
    knot = knot[(knot >= start) & (knot <= end)]
    left, right = knot[:-1], knot[1:]
    i = np.searchsorted(ray.truth_s, left, side='right') - 1
    j = np.searchsorted(delivery_s, left, side='right') - 1
    valid = (i >= 0) & (i < len(ray.truth_s) - 1) & (j >= 0)
    i, j, left, right = i[valid], j[valid], left[valid], right[valid]
    gaps = ray.truth_s[i + 1] - ray.truth_s[i]
    valid_gap = gaps <= 3 * ray.native_s
    i, j, left, right = i[valid_gap], j[valid_gap], left[valid_gap], right[valid_gap]
    if not len(i):
        return np.nan, 0.
    slope = (ray.truth_ppmv[i + 1] - ray.truth_ppmv[i]) / (ray.truth_s[i + 1] - ray.truth_s[i])
    error_0 = estimates[j] - ray.truth_ppmv[i] - slope * (left - ray.truth_s[i])
    error_1 = estimates[j] - ray.truth_ppmv[i] - slope * (right - ray.truth_s[i])
    dt = right - left
    return np.dot(dt, (error_0**2 + error_0 * error_1 + error_1**2) / 3) / dt.sum(), dt.sum()


def peak_target(rays, start):
    candidates = []
    for i, ray in enumerate(rays):
        gaps = np.diff(ray.truth_s) <= 3 * ray.native_s
        joined = np.r_[False, gaps] | np.r_[gaps, False]
        for k in np.flatnonzero(joined & (ray.truth_s >= start) & (ray.truth_ppmv > 0)):
            candidates.append((-ray.truth_ppmv[k], ray.truth_s[k], i, k))
    if not candidates:
        return None
    negative_peak, _, index, peak_k = min(candidates)
    ray = rays[index]
    x, y = ray.truth_s, ray.truth_ppmv
    level = -.9 * negative_peak
    left = right = peak_k
    while left and x[left] - x[left - 1] <= 3 * ray.native_s and y[left - 1] >= level:
        left -= 1
    while right + 1 < len(x) and x[right + 1] - x[right] <= 3 * ray.native_s and y[right + 1] >= level:
        right += 1
    onset = x[left]
    if left and x[left] - x[left - 1] <= 3 * ray.native_s and y[left - 1] < level:
        onset = x[left - 1] + (x[left] - x[left - 1]) * (level - y[left - 1]) / (y[left] - y[left - 1])
    return index, max(start, onset), x[right], level


def simulate(rays, end, period, policy, uniforms, forecasts, peak):
    n = len(rays)
    step = period / n
    times = np.arange(1, len(uniforms) + 1) * step
    cap_trigger = 2 * period - (n - 1) * step
    estimates = np.zeros(n)
    last_visit = np.full(n, -np.inf)
    last_source = np.full(n, -np.inf)
    visits = np.empty(len(times), dtype=int)
    sample = np.empty(len(times))
    enhancement = np.empty(len(times))
    repeated = 0
    maximum_gap = 0.
    for k, delivery in enumerate(times):
        age = delivery - last_visit
        if k < n or policy == 'P-fixed':
            path = k % n
        elif age.max() >= cap_trigger - 1e-9:
            path = int(age.argmax())
        else:
            scores = forecasts[k] if policy == 'P-wind' else estimates
            weights = .02 + np.maximum(0, scores)
            if policy == 'P-age':
                weights *= np.maximum(age - step, step)
            cdf = np.cumsum(weights)
            path = int(np.searchsorted(cdf, uniforms[k] * cdf[-1], side='right'))
        ray = rays[path]
        position = np.searchsorted(ray.sample_s, delivery, side='left') - 1
        if position < 0:
            raise ValueError(f'No pre-delivery origin for path {ray.path}')
        source_t = ray.sample_s[position]
        value = ray.sample_ppmv[position]
        if not source_t < delivery:
            raise AssertionError('future source used')
        repeated += source_t == last_source[path]
        if np.isfinite(last_visit[path]):
            maximum_gap = max(maximum_gap, age[path])
        estimates[path], last_visit[path], last_source[path] = value, delivery, source_t
        visits[k], sample[k], enhancement[k] = path, source_t, value
    if maximum_gap > 2 * period + 1e-6:
        raise AssertionError(f'maximum visit interval drifted {maximum_gap} vs {2 * period}')

    errors, coverage = [], []
    for path, ray in enumerate(rays):
        is_path = visits == path
        error, seconds = time_mean_square(ray, times[is_path], enhancement[is_path], period, end)
        errors.append(error)
        coverage.append(seconds)
    allocation = np.bincount(visits, minlength=n) / len(times)
    result = dict(mse=float(np.mean(errors)), min_valid_path_s=min(coverage),
                  mean_valid_path_s=np.mean(coverage), n_visits=len(times),
                  max_path_share=np.max(allocation), hhi=np.sum(allocation**2),
                  max_revisit_s=maximum_gap, repeat_source_fraction=repeated / len(times),
                  peak_hit=np.nan, peak_delay_restricted_s=np.nan, peak_wait_limit_s=np.nan)
    if peak is not None:
        path, onset, final_source, level = peak
        detected = ((visits == path) & (sample >= onset) & (sample <= final_source)
                    & (enhancement >= level) & (times >= onset) & (times <= end))
        result['peak_hit'] = int(detected.any())
        result['peak_delay_restricted_s'] = times[detected][0] - onset if detected.any() else end - onset
        result['peak_wait_limit_s'] = end - onset
    return result, (times, visits, sample, enhancement)


def aggregate(table):
    table = table.groupby(['event', 'date', 'period_s', 'policy'], as_index=False).mean(numeric_only=True)
    fixed = table.loc[table.policy == 'P-fixed', ['event', 'period_s', 'mse']]
    table = table.merge(fixed.rename(columns={'mse': 'fixed_mse'}), on=['event', 'period_s'], validate='many_to_one')
    table['relative_j_over_t'] = table.mse / table.fixed_mse.where(table.fixed_mse > 0)
    table['delta_pct'] = 100 * (table.relative_j_over_t - 1)
    rows = []
    for (period, policy), group in table.groupby(['period_s', 'policy'], sort=False):
        candidates = group.loc[np.isfinite(group.delta_pct)]
        row = dict(period_s=period, policy=policy, primary=period >= 50,
                   eligible_releases=len(candidates), eligible_dates=candidates.date.nunique())
        rng = np.random.default_rng(SEED)
        draws = rng.integers(0, len(candidates), size=(10_000, len(candidates)))
        metrics = ('relative_j_over_t', 'delta_pct', 'max_path_share', 'hhi', 'peak_hit',
                   'peak_delay_restricted_s', 'repeat_source_fraction')
        for field in metrics:
            values = candidates[field].to_numpy()
            if np.isfinite(values).any():
                selected = values[draws]
                counts = np.sum(np.isfinite(selected), axis=1)
                sums = np.nansum(selected, axis=1)
                row[field] = np.nanmean(values)
                row[field + '_lo'], row[field + '_hi'] = np.percentile(sums[counts > 0] / counts[counts > 0], [2.5, 97.5])
        if policy == 'P-fixed':
            row['classification'] = 'baseline'
        elif not len(candidates):
            row['classification'] = 'insufficient'
        elif period < 50:
            row['classification'] = 'resolution diagnostic'
        elif row['delta_pct_hi'] < -1:
            row['classification'] = 'improved'
        elif row['delta_pct_lo'] > 1:
            row['classification'] = 'worse'
        else:
            row['classification'] = 'unresolved'
        rows.append(row)
    return table, pd.DataFrame(rows)


def run(extracted, windows_file, protocol, out):
    windows = read_windows(windows_file)
    events, _ = load_chilbolton_events(extracted, windows_file, min_core=2)
    releases = prepare_rays(extracted, windows)
    rows, timing = [], []
    for window in windows.itertuples(index=False):
        if window.event not in releases or window.event not in events:
            continue
        held = events[window.event]
        training = [value for key, value in events.items() if key != window.event]
        model = fit_wind_response(training, lead_s=0)
        rays = releases[window.event]
        path_indices = [held.paths.index(ray.path) for ray in rays]
        end = (window.core_end - window.core_start).total_seconds()
        for period_index, period in enumerate(PERIODS):
            step = period / len(rays)
            count = int(np.floor(end / step + 1e-9))
            if count <= len(rays):
                continue
            rng = np.random.default_rng(np.random.SeedSequence([SEED, int(window.event[3:]), period_index]))
            draws = rng.random((REPEATS, count))
            forecast = wind_path_scores(model, held, np.arange(count) * step)[:, path_indices]
            target = peak_target(rays, period)
            for ray in rays:
                timing.append(dict(event=window.event, period_s=period, path=ray.path, d_s=step,
                                   native_revisit_s=ray.native_s, reads_faster_than_source=step < ray.native_s))
            for policy in POLICIES:
                number = 1 if policy == 'P-fixed' else REPEATS
                for repetition in range(number):
                    scores, _ = simulate(rays, end, period, policy, draws[repetition], forecast, target)
                    rows.append(dict(event=window.event, date=window.date, period_s=period,
                                     policy=policy, repetition=repetition, n_paths=len(rays), **scores))
    records = pd.DataFrame(rows)
    if records.empty:
        raise ValueError('no eligible events')
    budget = records.groupby(['event', 'period_s']).n_visits.nunique()
    if not (budget == 1).all():
        raise AssertionError('unequal visit budgets')
    coverage = records.groupby(['event', 'period_s']).mean_valid_path_s.agg(np.ptp)
    if not np.all(coverage < 1e-6):
        raise AssertionError('unequal scoring support')
    by_event, summary = aggregate(records)
    out.mkdir(parents=True, exist_ok=True)
    for name, data in [('repetitions', records), ('by_event', by_event), ('summary', summary), ('native_timing', pd.DataFrame(timing))]:
        data.to_csv(out / f'{name}.csv', index=False, float_format='%.12g')
    zip_path = Path('data/raw/stfc_chilbolton_2017/compressed_data_file.zip')
    dependencies = [zip_path, windows_file, protocol, Path(__file__)]
    dependencies.extend(Path(__file__).with_name(name) for name in ('analyze.py', 'chilbolton.py', 'continue_predict.py', 'continue_wind.py'))
    metadata = dict(command=sys.argv, python=platform.python_version(), python_executable=sys.executable,
                    numpy=np.__version__, pandas=pd.__version__, platform=platform.platform(),
                    seed=SEED, random_repeats=REPEATS, bootstrap_repeats=10_000,
                    split='leave one release out', hash_sha256={str(file): hashlib.sha256(file.read_bytes()).hexdigest() for file in dependencies})
    (out / 'RUN.json').write_text(json.dumps(metadata, indent=2), encoding='utf-8')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('extracted', type=Path)
    cli.add_argument('windows', type=Path)
    cli.add_argument('protocol', type=Path)
    cli.add_argument('output', type=Path)
    args = cli.parse_args()
    run(args.extracted, args.windows, args.protocol, args.output)
