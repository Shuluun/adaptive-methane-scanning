"""Chilbolton M1 extension copied from analysis/stfc_timescales/continue_replay.py."""

import argparse
from dataclasses import dataclass
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import sys

import numpy as np
import pandas as pd

from ou_age import cost

SOURCE_DIR = Path(__file__).resolve().parents[1] / 'stfc_timescales'
sys.path.append(str(SOURCE_DIR))
from analyze import read_windows, select_time, spectral_quality
from chilbolton import beam_frames
from continue_predict import load_chilbolton_events


PERIODS = (7.67, 50., 60., 480.)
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


def simulate(rays, end, period, policy, uniforms, peak, ou=None):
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
        elif policy == 'W-greedy':
            variance, tau = ou
            path = int(cost(np.maximum(age - step, 0), variance, tau).argmax())
        else:
            weights = .02 + np.maximum(0, estimates)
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


def training_parameters(train_rays):
    """Pooled within-release variance and observed-lag bin ACF."""
    pairs = np.zeros(24, dtype=np.int64)
    lag_sum = np.zeros(24)
    product_sum = np.zeros(24)
    squared_sum = 0.
    degrees = 0
    for ray in train_rays:
        data = ray.truth_ppmv - ray.truth_ppmv.mean()
        seconds = ray.truth_s
        sum_sq = float(data @ data)
        if not sum_sq > 0:
            continue
        squared_sum += sum_sq
        degrees += len(data) - 1
        normalized = data / math.sqrt(sum_sq / len(data))
        for offset in range(1, len(data)):
            gaps = seconds[offset:] - seconds[:-offset]
            valid = (gaps > 0) & (gaps <= 120)
            if not valid.any() and np.min(gaps) > 120:
                break
            g = gaps[valid]
            bins = np.minimum((g / 5).astype(int), len(pairs) - 1)
            products = (normalized[offset:] * normalized[:-offset])[valid]
            pairs += np.bincount(bins, minlength=len(pairs))
            lag_sum += np.bincount(bins, weights=g, minlength=len(pairs))
            product_sum += np.bincount(bins, weights=products, minlength=len(pairs))
    support = pairs >= 30
    if not support.any() or degrees == 0:
        raise ValueError('Insufficient release-held-out OU training support')
    lags = np.r_[0., lag_sum[support] / pairs[support]]
    acf = np.r_[1., product_sum[support] / pairs[support]]
    threshold = math.exp(-1)
    crossed = np.flatnonzero(acf <= threshold)
    if len(crossed):
        i = crossed[0]
        tau = lags[i - 1] + (lags[i] - lags[i - 1]) * (acf[i - 1] - threshold) / (acf[i - 1] - acf[i])
        status = 'resolved'
    else:
        tau, status = lags[-1], 'right_censored'
    return dict(sigma2_ppmv2=squared_sum / degrees, tau_s=tau, tau_status=status,
                train_releases=len(train_rays), train_degrees=degrees,
                supported_bins=int(support.sum()), first_supported_lag_s=lags[1])


def validate_baseline(computed_event, computed_summary, reference):
    original_event = pd.read_csv(reference / 'by_event.csv')
    original_summary = pd.read_csv(reference / 'summary.csv')
    key = ['event', 'period_s', 'policy']
    baseline = lambda table: table.loc[table.period_s.ge(50) & table.policy.isin(('P-fixed', 'P-last'))]
    left = computed_event.set_index(key).sort_index()
    right = baseline(original_event).set_index(key).sort_index()
    assert left.index.equals(right.index), 'Frozen event set did not reproduce'
    for col in ('n_visits', 'n_paths'):
        np.testing.assert_array_equal(left[col], right[col], err_msg=col)
    np.testing.assert_allclose(left.mse, right.mse, atol=1e-12, rtol=1e-10)
    np.testing.assert_allclose(left.delta_pct, right.delta_pct, atol=1e-8, rtol=0)
    key = ['period_s', 'policy']
    left = computed_summary.set_index(key).sort_index()
    right = baseline(original_summary).set_index(key).sort_index()
    assert left.index.equals(right.index), 'Frozen summary cells did not reproduce'
    np.testing.assert_array_equal(left.eligible_releases, right.eligible_releases)
    percent = ['delta_pct', 'delta_pct_lo', 'delta_pct_hi']
    np.testing.assert_allclose(left[percent], right[percent], atol=1e-8, rtol=0)
    last = float(left.loc[(50., 'P-last'), 'delta_pct'])
    if round(last, 2) != -6.34:
        raise AssertionError(f'Expected P-last at 50 s to round to -6.34%, got {last}')
    print(f'PASS original P-fixed and P-last: {len(computed_event)} event cells; 50 s P-last={last:.8f}%',
          flush=True)


def verify_budget(table):
    grouped = table.groupby(['event', 'period_s'])
    assert (grouped.n_visits.nunique() == 1).all(), 'Unequal visit budgets'
    for column in ('mean_valid_path_s', 'min_valid_path_s'):
        assert np.all(grouped[column].agg(np.ptp) < 1e-6), f'Unequal scoring support: {column}'


def run(extracted, windows_file, protocol, reference, out):
    targets = ('chilbolton_m1.csv', 'chilbolton_by_event.csv', 'chilbolton_params_loo.csv', 'CHILBOLTON_RUN.json')
    for name in targets:
        if (out / name).exists():
            raise FileExistsError(out / name)
    windows = read_windows(windows_file)
    events, _ = load_chilbolton_events(extracted, windows_file, min_core=2)
    releases = {event: rays for event, rays in prepare_rays(extracted, windows).items() if event in events}
    rows, jobs = [], []
    for window in windows.itertuples(index=False):
        if window.event not in releases:
            continue
        event_rays = releases[window.event]
        end = (window.core_end - window.core_start).total_seconds()
        for period_index, period in enumerate(PERIODS):
            if period < 50:
                continue
            step = period / len(event_rays)
            count = int(np.floor(end / step + 1e-9))
            if count <= len(event_rays):
                continue
            rng = np.random.default_rng(np.random.SeedSequence([SEED, int(window.event[3:]), period_index]))
            uniforms = rng.random((REPEATS, count))
            target = peak_target(event_rays, period)
            common = dict(event=window.event, date=window.date, period_s=period, n_paths=len(event_rays))
            jobs.append((common, event_rays, end, period, uniforms[0], target))
            for policy, uniforms_set in [('P-fixed', uniforms[:1]), ('P-last', uniforms)]:
                for repetition, draws in enumerate(uniforms_set):
                    result, _ = simulate(event_rays, end, period, policy, draws, target)
                    rows.append(dict(**common, policy=policy, repetition=repetition, **result))
    baseline_records = pd.DataFrame(rows)
    verify_budget(baseline_records)
    baseline_event, baseline_summary = aggregate(baseline_records)
    validate_baseline(baseline_event, baseline_summary, reference)

    param_rows, by_event_params = [], {}
    for held, held_rays in releases.items():
        parameters = []
        for ray in held_rays:
            train = [r for event, rays in releases.items() if event != held for r in rays if r.path == ray.path]
            params = training_parameters(train)
            row = dict(held_release=held, path=ray.path, **params, evidence_scope='exploratory')
            param_rows.append(row)
            parameters.append(params)
        by_event_params[held] = tuple(np.array([p[key] for p in parameters])
                                      for key in ('sigma2_ppmv2', 'tau_s'))

    for common, rays, end, period, uniforms, target in jobs:
        ou = by_event_params[common['event']]
        result, _ = simulate(rays, end, period, 'W-greedy', uniforms, target, ou)
        rows.append(dict(**common, policy='W-greedy', repetition=0, **result))
    records = pd.DataFrame(rows)
    verify_budget(records)
    by_event, summary = aggregate(records)
    for table in (by_event, summary):
        table['evidence_scope'] = 'exploratory'
    params = pd.DataFrame(param_rows)
    summary['median_fold_tau_s'] = params.tau_s.median()
    print(summary[['period_s', 'policy', 'eligible_releases', 'delta_pct', 'delta_pct_lo',
                   'delta_pct_hi', 'median_fold_tau_s']].to_string(index=False))
    print(f'PASS budgets, coverage, source precedence and revisit protection; '
          f'fold/beam tau range [{params.tau_s.min():.6g}, {params.tau_s.max():.6g}] s; '
          f'right-censored={int(params.tau_status.eq("right_censored").sum())}')
    for name, table in zip(targets, (summary, by_event, params)):
        with (out / name).open('x', encoding='utf-8', newline='') as handle:
            table.to_csv(handle, index=False)

    zip_path = Path('data/raw/stfc_chilbolton_2017/compressed_data_file.zip')
    dependencies = [zip_path, windows_file, protocol, Path(__file__),
                    Path(__file__).with_name('ou_age.py'), out / 'PROTOCOL_M1_W1.md',
                    reference / 'by_event.csv', reference / 'summary.csv']
    dependencies.extend(SOURCE_DIR / name for name in ('continue_replay.py', 'analyze.py', 'chilbolton.py',
                                                        'continue_predict.py', 'continue_wind.py'))
    dependencies.extend(sorted(extracted.glob('*/rel*/POS*_processed*.txt')))
    run = dict(command=[sys.executable, '-B', *sys.argv], python=platform.python_version(),
               numpy=np.__version__, pandas=pd.__version__, seed=SEED, random_repeats=REPEATS,
               bootstrap_repeats=10_000, split='leave one eligible release out',
               baseline_gate='P-fixed and P-last passed before fitting any W-greedy parameters',
               threads={name: os.environ[name] for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')},
               hash_sha256={os.path.relpath(f): hashlib.sha256(f.read_bytes()).hexdigest() for f in dependencies})
    with (out / targets[-1]).open('x', encoding='utf-8') as handle:
        json.dump(run, handle, indent=2)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('extracted', type=Path)
    cli.add_argument('windows', type=Path)
    cli.add_argument('protocol', type=Path)
    cli.add_argument('reference', type=Path)
    cli.add_argument('output', type=Path)
    args = cli.parse_args()
    run(args.extracted, args.windows, args.protocol, args.reference, args.output)
