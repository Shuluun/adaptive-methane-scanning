"""Causal Chilbolton path forecasts and the wind response shared by Q3."""

import argparse
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import platform
import sys

import numpy as np
import pandas as pd

from analyze import N_BOOT, SEED, read_windows, select_time, spectral_quality, wind_series
from chilbolton import beam_frames
from continue_wind import causal_wind_blocks


PATHS = tuple(range(1, 8))
HORIZONS = (5, 10, 30, 60)
LAGS = (0, 5, 10, 30, 60)
SMOOTH_S = 10
BIN_DEG = 15
MIN_BIN_ROWS = 20
MAX_SAMPLE_AGE_S = 6


@dataclass(frozen=True)
class CoreEvent:
    event: str
    block: str
    date: str
    start: pd.Timestamp
    duration_s: float
    paths: tuple
    sample_times_s: tuple
    enhancements_ppmv: tuple
    wind_times_s: np.ndarray
    wind_directions_deg: np.ndarray


@dataclass(frozen=True)
class WindResponse:
    paths: tuple
    fallback_ppmv: np.ndarray
    by_bin_ppmv: np.ndarray
    bin_supported: np.ndarray
    bin_counts: np.ndarray
    distinct_releases: np.ndarray


def load_chilbolton_events(raw_root, windows_path, *, min_core=60):
    """Return complete quality-controlled seven-path cores and reasons for omissions."""
    windows = read_windows(windows_path)
    allowed = set(windows.event)
    by_event = {event: [] for event in allowed}
    for file, path, angle, length, frame in beam_frames(Path(raw_root)):
        event = file.parent.name
        if event in by_event:
            by_event[event].append(frame.assign(path=path, header_angle_deg=angle, path_length_m=length))

    events, eligibility = {}, []
    for window in windows.itertuples(index=False):
        frames = by_event[window.event]
        if not frames:
            eligibility.append(dict(event=window.event, path=None, eligible_event=False, reason='no_archive_rows'))
            continue
        source = pd.concat(frames, ignore_index=True)
        background = select_time(source, window.background_start, window.background_end)
        core = select_time(source, window.core_start, window.core_end)
        qualified = []
        times, values = [], []
        for path in PATHS:
            native = source.loc[source.path == path]
            pre = spectral_quality(background.loc[background.path == path]).groupby('time').ch4_ppmv.median()
            released = spectral_quality(core.loc[core.path == path]).groupby('time').ch4_ppmv.median()
            baseline = float(pre.median())
            reason = 'eligible_path'
            if len(pre) < 15:
                reason = 'no_audited_background_window' if pd.isna(window.background_start) else 'fewer_than_15_background'
            elif len(released) < min_core:
                reason = f'fewer_than_{min_core}_core'
            qualified.append(dict(event=window.event, block=window.block, date=window.date, path=path,
                                  n_background=len(pre), n_core=len(released), baseline_ppmv=baseline,
                                  header_angle_deg=native.header_angle_deg.median(), path_length_m=native.path_length_m.median(),
                                  reason=reason))
            times.append((released.index - window.core_start).total_seconds().to_numpy(dtype=float))
            values.append(released.to_numpy(dtype=float) - baseline)
        complete = all(row['reason'] == 'eligible_path' for row in qualified)
        eligibility.extend(row | {'eligible_event': complete} for row in qualified)
        if not complete:
            continue

        filtered, _, _ = wind_series(core, mirico=False, filtered=True)
        smoothed = causal_wind_blocks(filtered, SMOOTH_S, start=window.core_start, through=window.core_end)
        wind_times = (smoothed.time - window.core_start).dt.total_seconds().to_numpy(dtype=float)
        events[window.event] = CoreEvent(
            event=window.event, block=window.block, date=window.date, start=window.core_start,
            duration_s=(window.core_end - window.core_start).total_seconds(), paths=PATHS,
            sample_times_s=tuple(times), enhancements_ppmv=tuple(values),
            wind_times_s=wind_times, wind_directions_deg=smoothed.direction_deg.to_numpy(dtype=float),
        )
    if len(events) < 3:
        raise ValueError('Q2 requires at least three full seven-path releases for nested leave-one-release-out.')
    return events, pd.DataFrame(eligibility)


def asof(times, observations, query, max_age_s, *, strict_max=False):
    """Return the last available sample and its age, without crossing a missing block."""
    query = np.asarray(query, dtype=float)
    if not len(times):
        return np.full(query.shape, np.nan), np.full(query.shape, np.nan)
    index = np.searchsorted(times, query, side='right') - 1
    safe = np.maximum(index, 0)
    age = query - times[safe]
    fresh = age < max_age_s if strict_max else age <= max_age_s
    valid = (index >= 0) & fresh & np.isfinite(query)
    return np.where(valid, observations[safe], np.nan), np.where(valid, age, np.nan)


def wind_asof(event, query_time_s):
    return asof(event.wind_times_s, event.wind_directions_deg, query_time_s, SMOOTH_S, strict_max=True)


def direction_bin(direction):
    direction = np.asarray(direction, dtype=float)
    cleaned = np.where(np.isfinite(direction), direction, 0)
    indices = np.floor(np.mod(cleaned, 360) / BIN_DEG).astype(int)
    return np.where(np.isfinite(direction), indices, -1)


def training_samples(event, lead_s):
    assigned = tuple(direction_bin(wind_asof(event, times - lead_s)[0]) for times in event.sample_times_s)
    return assigned, event.enhancements_ppmv


def response_from_samples(paths, samples):
    n_bins = 360 // BIN_DEG
    n_paths = len(paths)
    fallback = np.empty(n_paths)
    curve = np.empty((n_bins, n_paths))
    eligible = np.zeros((n_bins, n_paths), dtype=bool)
    counts = np.zeros((n_bins, n_paths), dtype=int)
    distinct = np.zeros((n_bins, n_paths), dtype=int)
    for j in range(n_paths):
        angles = np.concatenate([directions[j] for directions, _ in samples])
        enhancements = np.concatenate([values[j] for _, values in samples])
        release = np.repeat(np.arange(len(samples)), [len(values[j]) for _, values in samples])
        fallback[j] = np.median(enhancements)
        curve[:, j] = fallback[j]
        for sector in range(n_bins):
            matched = angles == sector
            counts[sector, j] = matched.sum()
            distinct[sector, j] = len(np.unique(release[matched]))
            if counts[sector, j] >= MIN_BIN_ROWS and distinct[sector, j] >= 2:
                eligible[sector, j] = True
                curve[sector, j] = np.median(enhancements[matched])
    return WindResponse(paths, fallback, curve, eligible, counts, distinct)


def fit_wind_response(training_events, lead_s=0):
    """Fit the direction-bin response from caller-provided training releases only."""
    events = tuple(training_events)
    if len(events) < 2 or len({event.block for event in events}) != len(events):
        raise ValueError('Supply at least two distinct training-release blocks.')
    if any(event.paths != events[0].paths for event in events):
        raise ValueError('Training releases must contain the same ordered paths.')
    return response_from_samples(events[0].paths, [training_samples(event, lead_s) for event in events])


def response_at_direction(model, direction):
    sectors = direction_bin(direction)
    curve = model.by_bin_ppmv[np.maximum(sectors, 0)]
    return np.where(np.expand_dims(sectors >= 0, axis=-1), curve, model.fallback_ppmv)


def wind_path_scores(model, event, query_time_s):
    """Predict path enhancement from the most recent completed wind block at query time."""
    if event.paths != model.paths:
        raise ValueError('Evaluation path order does not match the training paths.')
    direction, _ = wind_asof(event, query_time_s)
    return response_at_direction(model, direction)


def make_scoring_set(event, horizon):
    issue = np.arange(0, event.duration_s - horizon, dtype=float)
    target = issue + horizon
    current, future, target_age = [], [], []
    for times, values in zip(event.sample_times_s, event.enhancements_ppmv):
        observed, _ = asof(times, values, issue, MAX_SAMPLE_AGE_S)
        proxy, age = asof(times, values, target, MAX_SAMPLE_AGE_S)
        current.append(observed)
        future.append(np.where(age < horizon, proxy, np.nan))
        target_age.append(age)
    current, future, target_age = [np.stack(matrix, axis=1) for matrix in (current, future, target_age)]
    direction_and_age = [wind_asof(event, issue - lag) for lag in LAGS]
    wind_direction, wind_age = [np.stack(matrix, axis=1) for matrix in zip(*direction_and_age)]
    have_methane = np.isfinite(current).all(axis=1) & np.isfinite(future).all(axis=1)
    usable = have_methane & np.isfinite(wind_direction).all(axis=1)
    current, future, target_age, wind_direction, wind_age = [
        values[usable] for values in (current, future, target_age, wind_direction, wind_age)
    ]
    winner = np.argmax(future, axis=1)
    chosen = dict(issued_s=issue[usable], target_index=winner,
                  persistence_index=np.argmax(current, axis=1), weight_ppmv=np.maximum(future.max(axis=1), 0),
                  max_target_age_s=target_age.max(axis=1), winner_target_age_s=target_age[np.arange(len(winner)), winner],
                  directions=wind_direction, input_wind_age_s=wind_age)
    coverage = dict(event=event.event, block=event.block, horizon_s=horizon, issued_grid_n=len(issue),
                    methane_eligible_n=int(have_methane.sum()), common_scored_n=int(usable.sum()))
    return chosen, coverage


def cross_validate(events, horizon):
    keys = sorted(events)
    prepared = {key: make_scoring_set(events[key], horizon) for key in keys}
    scoring = {key: values[0] for key, values in prepared.items()}
    if sum(len(row['issued_s']) > 0 for row in scoring.values()) < 3:
        raise ValueError(f'Fewer than three releases support scoring at horizon {horizon} s.')
    samples = {lag: {key: training_samples(events[key], horizon + lag) for key in keys} for lag in LAGS}
    fitted = {}

    def fit(excluded, lag):
        cache_key = tuple(sorted(excluded)), lag
        if cache_key not in fitted:
            train = [samples[lag][key] for key in keys if events[key].block not in excluded]
            fitted[cache_key] = response_from_samples(PATHS, train)
        return fitted[cache_key]

    predictions, folds, responses = [], [], []
    for test_key in keys:
        test = events[test_key]
        target = scoring[test_key]
        if not len(target['issued_s']):
            continue
        train_keys = [key for key in keys if events[key].block != test.block]
        prevalence = np.bincount(np.concatenate([scoring[key]['target_index'] for key in train_keys]), minlength=len(PATHS))
        climatology = int(np.argmax(prevalence))
        inner_hits = np.zeros(len(LAGS), dtype=int)
        inner_n = 0
        for val_key in train_keys:
            val = scoring[val_key]
            if not len(val['issued_s']):
                continue
            inner_n += len(val['issued_s'])
            for i, lag in enumerate(LAGS):
                model = fit({test.block, events[val_key].block}, lag)
                idx = np.argmax(response_at_direction(model, val['directions'][:, i]), axis=1)
                inner_hits[i] += np.sum(idx == val['target_index'])
        selected = int(np.argmax(inner_hits))
        accum = dict(event=test_key, block=test.block, date=test.date, horizon_s=horizon, issued_s=target['issued_s'],
                     target_path=np.asarray(PATHS)[target['target_index']], weight_ppmv=target['weight_ppmv'],
                     max_target_age_s=target['max_target_age_s'], winner_target_age_s=target['winner_target_age_s'],
                     persistence=np.asarray(PATHS)[target['persistence_index']],
                     climatology=PATHS[climatology], nested_selected_lag_s=LAGS[selected])
        for i, lag in enumerate(LAGS):
            method = f'wind_lag_{lag}'
            model = fit({test.block}, lag)
            angle = target['directions'][:, i]
            pred = np.argmax(response_at_direction(model, angle), axis=1)
            sectors = direction_bin(angle)
            pred_supported = model.bin_supported[sectors, pred]
            accum[method] = np.asarray(PATHS)[pred]
            accum[f'{method}_winner_bin_supported'] = pred_supported
            accum[f'{method}_observed_lead_s'] = horizon + lag + target['input_wind_age_s'][:, i]
            folds.append(dict(event=test_key, horizon_s=horizon, lag_s=lag, nominal_lead_s=horizon + lag,
                              training_events='|'.join(train_keys), inner_top1=inner_hits[i] / inner_n,
                              selected_inner=(i == selected), test_n=len(pred), winner_bin_supported_n=int(pred_supported.sum())))
            if lag == 0:
                for s in range(360 // BIN_DEG):
                    for j, path in enumerate(PATHS):
                        responses.append(dict(event=test_key, horizon_s=horizon, path=path, direction_bin_low_deg=s * BIN_DEG,
                                              median_ppmv=model.by_bin_ppmv[s, j], n_rows=model.bin_counts[s, j],
                                              n_releases=model.distinct_releases[s, j], bin_supported=model.bin_supported[s, j]))
        accum['wind_nested'] = accum[f'wind_lag_{LAGS[selected]}']
        predictions.append(pd.DataFrame(accum))
    coverage = pd.DataFrame([values[1] for values in prepared.values()])
    return pd.concat(predictions, ignore_index=True), coverage, pd.DataFrame(folds), pd.DataFrame(responses)


def score_predictions(predictions):
    methods = ('persistence', 'climatology', *(f'wind_lag_{lag}' for lag in LAGS), 'wind_nested')
    summaries, per_event = [], []
    for horizon, frame in predictions.groupby('horizon_s', sort=True):
        blocks = sorted(frame.block.unique())
        n = len(blocks)
        draws = np.random.default_rng(SEED).multinomial(n, np.full(n, 1 / n), size=N_BOOT)
        denominator = frame.groupby('block').agg(count=('target_path', 'size'), weight=('weight_ppmv', 'sum')).reindex(blocks)
        boot_den = draws @ denominator.to_numpy(dtype=float)
        ratio_by_method = {}
        for method in methods:
            success = (frame[method] == frame.target_path).astype(int)
            weighted_success = success * frame.weight_ppmv
            outcomes = frame.assign(correct=success, hit_weight=weighted_success)
            numerators = outcomes.groupby('block')[['correct', 'hit_weight']].sum().reindex(blocks)
            with np.errstate(divide='ignore', invalid='ignore'):
                ratio = (draws @ numerators.to_numpy(dtype=float)) / boot_den
            ratio_by_method[method] = ratio
            for event, event_frame in outcomes.groupby('event'):
                per_event.append(dict(event=event, block=event_frame.block.iloc[0], horizon_s=horizon, method=method,
                                      n=len(event_frame), hits=int(event_frame.correct.sum()),
                                      total_weight_ppmv=float(event_frame.weight_ppmv.sum()),
                                      hit_weight_ppmv=float(event_frame.hit_weight.sum())))

        for method in methods:
            event_stats = [row for row in per_event if row['horizon_s'] == horizon and row['method'] == method]
            ratio = ratio_by_method[method]
            head = dict(horizon_s=horizon, method=method, n=len(frame), n_blocks=n,
                        hits=sum(row['hits'] for row in event_stats),
                        total_weight_ppmv=sum(row['total_weight_ppmv'] for row in event_stats),
                        hit_weight_ppmv=sum(row['hit_weight_ppmv'] for row in event_stats))
            head['top1'] = head['hits'] / head['n']
            head['weighted_top1'] = head['hit_weight_ppmv'] / head['total_weight_ppmv'] if head['total_weight_ppmv'] else np.nan
            for j, name in enumerate(('top1', 'weighted_top1')):
                valid = np.isfinite(ratio[:, j])
                left, right = np.quantile(ratio[valid, j], [.025, .975]) if valid.any() else (np.nan, np.nan)
                head.update({f'{name}_lo': left, f'{name}_hi': right, f'{name}_bootstrap_valid_fraction': valid.mean()})
                for baseline in ('persistence', 'climatology'):
                    delta = ratio[:, j] - ratio_by_method[baseline][:, j]
                    finite = np.isfinite(delta)
                    delta_lo, delta_hi = np.quantile(delta[finite], [.025, .975]) if finite.any() else (np.nan, np.nan)
                    head.update({f'{name}_delta_{baseline}_lo': delta_lo, f'{name}_delta_{baseline}_hi': delta_hi})
            if method.startswith('wind_lag_'):
                leads = frame[f'{method}_observed_lead_s']
                head['nominal_lead_s'] = horizon + int(method.split('_')[-1])
                head['median_observed_lead_s'] = leads.median()
                head['median_lead_to_winner_sample_s'] = (leads - frame.winner_target_age_s).median()
                head['winner_bin_supported_fraction'] = frame[f'{method}_winner_bin_supported'].mean()
            summaries.append(head)
    scores = pd.DataFrame(summaries)
    for baseline in ('persistence', 'climatology'):
        basis = scores.loc[scores.method == baseline].set_index('horizon_s')
        for name in ('top1', 'weighted_top1'):
            scores[f'{name}_delta_{baseline}'] = scores[name] - scores.horizon_s.map(basis[name])
    return scores, pd.DataFrame(per_event)


def run(raw, windows, output):
    method = output / 'METHOD.md'
    if not method.is_file():
        raise ValueError('Persist Q2 METHOD.md before computing.')
    events, eligibility = load_chilbolton_events(raw, windows)
    predictions, coverage, folds, curves = [pd.concat(parts, ignore_index=True) for parts in zip(
        *(cross_validate(events, horizon) for horizon in HORIZONS)
    )]
    scores, by_event = score_predictions(predictions)
    outputs = dict(predictions=predictions, coverage=coverage, eligibility=eligibility, fold_choices=folds,
                   wind_response=curves, forecast_scores=scores, forecast_by_event=by_event)
    for name, table in outputs.items():
        table.to_csv(output / f'{name}.csv', index=False, float_format='%.12g')
    fit_sources = [Path(__file__), Path(__file__).with_name('continue_wind.py'), Path(__file__).with_name('analyze.py'),
                   Path(__file__).with_name('chilbolton.py')]
    archives = sorted(raw.glob('*/rel*/POS*_processed*.txt'))
    inputs = [method, windows, *fit_sources, *archives]
    metadata = dict(command=sys.argv, python=sys.version, platform=platform.platform(), numpy=np.__version__,
                    pandas=pd.__version__, rng_seed=SEED, bootstrap_draws=N_BOOT, full_events=list(events),
                    numeric_thread_environment={name: os.environ.get(name) for name in
                                                ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')},
                    workspace_git_status='no Git repository at workspace root',
                    sha256={str(file): hashlib.sha256(file.read_bytes()).hexdigest() for file in inputs})
    (output / 'run_metadata.json').write_text(json.dumps(metadata, indent=2) + '\n', encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('raw', type=Path)
    parser.add_argument('windows', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    run(args.raw, args.windows, args.output)


if __name__ == '__main__':
    main()
