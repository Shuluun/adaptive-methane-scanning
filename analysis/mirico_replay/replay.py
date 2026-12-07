"""Single-process MIRICO replay of a fixed UTC grid and frozen strategies."""

import argparse
from bisect import bisect_left, insort
from collections import deque
from dataclasses import dataclass
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import platform
import sys


for variable in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
                 'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[variable] = '1'

import numpy as np
import pandas as pd
import scipy
from scipy.io import netcdf_file

from analysis.stfc_timescales.mirico import DATA_COLS, FILES


N = 11
STEP_NS = 121_600_000_000
HISTORY_FRAMES = 3 * 86_400_000_000_000 // STEP_NS
BUDGETS = (2, 3, 5)
STRATEGIES = ('RR', 'RND', 'SV', 'PLAST', 'MIX', 'GREEDY')
ESTIMATORS = ('E0', 'E1')
SEED = 271828
BOOTSTRAPS = 2_000
DEV_END = pd.Timestamp('2021-08-01')
VAL_END = pd.Timestamp('2021-08-21')
DEV_START = pd.Timestamp('2021-06-14')
OUT = Path('outputs/mirico_replay_20261206_001')
RAW = Path('data/raw/stfc_mirico_2021')
AUDIT = Path('outputs/stfc_timescales_20261206_001/mirico')


def read_time_bound_archive(path):
    """Map each file read-only and only index scored-period non-time variables."""
    with netcdf_file(path, mmap=True) as archive:
        utc_julian_end = VAL_END.to_julian_date()
        keep = archive.variables['TIME_STAMP_DAYS'].data < utc_julian_end
        columns = {
            item: archive.variables[original].data[keep].astype(
                np.int64 if item == 'path' else np.float64
            )
            for original, item in DATA_COLS.items()
        }
    return pd.DataFrame(columns)


def file_hash(path):
    with path.open('rb') as stream:
        return sha256(stream.read()).hexdigest()


def build_frames():
    archives, hashes = [], {}
    recorded = {item['file']: item['sha256'] for item in map(
        json.loads, (AUDIT / 'DOWNLOAD_LOG.jsonl').read_text(encoding='utf-8').splitlines()
    )}
    for name in FILES[:3]:
        path = RAW / name
        if path.is_symlink() or path.is_junction():
            raise ValueError(f'Unexpected linked input {path}')
        hashes[name] = file_hash(path)
        if hashes[name] != recorded[name]:
            raise ValueError(f'Archived hash mismatch: {name}')
        archives.append(read_time_bound_archive(path))

    raw_rows = sum(map(len, archives))
    table = pd.concat(archives, ignore_index=True).drop_duplicates()
    keys = ['julian_day', 'path']
    if table.duplicated(keys).any():
        raise ValueError('MIRICO files disagree for a shared (Julian day, path) key')
    table['time'] = pd.to_datetime(table['julian_day'], origin='julian', unit='D')
    table = table.sort_values(['time', 'path'], ignore_index=True)
    timestamps = table['time'].to_numpy(dtype='datetime64[ns]').astype(np.int64)
    if timestamps.min() < DEV_START.value or timestamps.max() >= VAL_END.value:
        raise ValueError('An archive row escaped the UTC date gate')
    if not table['path'].between(0, N - 1).all():
        raise ValueError('Unexpected RETRO_ID')

    origin = int(timestamps[0])
    table['frame'] = (timestamps - origin) // STEP_NS
    time_ns = origin + STEP_NS * np.arange(int(table['frame'].max()) + 1, dtype=np.int64)
    frame_end = time_ns + STEP_NS
    dev = frame_end <= DEV_END.value
    val = (time_ns >= DEV_END.value) & (frame_end <= VAL_END.value)
    split = np.select([dev, val], ['dev', 'val'], default='')
    usable_rows = table.loc[split[table['frame'].to_numpy()] != '']
    counts = usable_rows.groupby(['frame', 'path'], sort=False).size()
    excess = len(usable_rows) - len(counts)
    repeated_cells = int((counts > 1).sum())
    first = usable_rows.drop_duplicates(['frame', 'path'], keep='first')
    where = (first['frame'].to_numpy(), first['path'].to_numpy())
    frames = {'time_ns': time_ns, 'split': split}
    for field, column in (('ch4', 'ch4_ppmv'), ('wind_deg', 'wind_direction_deg'),
                          ('wind_speed', 'wind_speed_ms')):
        values = np.full((len(time_ns), N), np.nan)
        values[where] = first[column].to_numpy()
        frames[field] = values
    available_counts = np.isfinite(frames['ch4']).sum(axis=1)
    metadata = {
        'archive_file_sha256': hashes,
        'raw_rows_before_holdout': raw_rows,
        'rows_after_exact_deduplication': len(table),
        'exact_duplicate_rows_removed': raw_rows - len(table),
        'rows_in_complete_dev_val_frames': len(usable_rows),
        'rows_discarded_with_boundary_straddling_frames': len(table) - len(usable_rows),
        'first_frame_start_utc': pd.Timestamp(origin).isoformat() + 'Z',
        'step_seconds': STEP_NS / 1e9,
        'frame_path_cells_with_observations': len(counts),
        'extra_rows_in_same_frame_path': excess,
        'fraction_rows_extra_in_same_frame_path': excess / len(usable_rows),
        'frame_path_cells_with_repeats': repeated_cells,
        'fraction_occupied_frame_path_cells_repeated': repeated_cells / len(counts),
        'segments': {
            label: {'all_full_frames': int((split == label).sum()),
                    'eligible_frames': int(((split == label) & (available_counts >= 9)).sum()),
                    'availability_histogram': np.bincount(
                        available_counts[split == label], minlength=N + 1).tolist()}
            for label in ('dev', 'val')
        },
    }
    return frames, metadata


class History:
    """Maintain a sorted window and timestamp order for the selected readings."""

    def __init__(self):
        self.by_time = deque()
        self.sorted_values = []

    def add(self, frame, value):
        while self.by_time and self.by_time[0][0] < frame - HISTORY_FRAMES:
            _, expired = self.by_time.popleft()
            index = bisect_left(self.sorted_values, expired)
            self.sorted_values.pop(index)
        count = len(self.sorted_values)
        middle = count // 2
        if count == 0:
            baseline = math.nan
        elif count % 2:
            baseline = self.sorted_values[middle]
        else:
            baseline = (self.sorted_values[middle - 1] + self.sorted_values[middle]) / 2
        self.by_time.append((frame, value))
        insort(self.sorted_values, value)
        return value - baseline


@dataclass
class Trajectory:
    choices: np.ndarray
    scores: np.ndarray
    hits: np.ndarray


def round_robin(available, k, pointer):
    selected = []
    present = set(available)
    while len(selected) < k:
        if pointer in present:
            selected.append(pointer)
        pointer = (pointer + 1) % N
    return selected, pointer


def choose_plast(available, k, frame, slots, enhancement, uniforms):
    remaining = list(available)
    selected = []
    # Time is measured in slots of width T/N. This is 2T-(N−1)d in slot units.
    cap_slots = 2 * N - (N - 1)
    for slot_idx in range(k):
        delivery = frame * N + slot_idx + 1
        oldest = min(remaining, key=lambda path: (slots[path], path))
        if delivery - slots[oldest] >= cap_slots:
            chosen = oldest
        else:
            weights = [0.02 + max(enhancement[path], 0.0) for path in remaining]
            threshold = uniforms[slot_idx] * sum(weights)
            cumulative = 0.0
            chosen = remaining[-1]
            for path, weight in zip(remaining, weights):
                cumulative += weight
                if threshold < cumulative:
                    chosen = path
                    break
        selected.append(chosen)
        remaining.remove(chosen)
    return selected


def simulate(values, available, hotspots, variance, k, strategy, *, seed=SEED, repeat=0):
    choices = np.full((len(values), k), -1, dtype=np.int8)
    scores = np.full((len(values), 2), np.nan)
    hits = np.zeros(len(values), dtype=np.uint8)
    last_readings = [math.nan] * N
    last_frames = [-1] * N
    last_slots = [-1] * N
    last_enhancement = [0.0] * N
    last_common = [math.nan] * N
    histories = [History() for _ in range(N)]
    pointer = 0
    warm = True
    rnd = np.random.default_rng(seed) if strategy == 'RND' else None
    if strategy == 'PLAST':
        budget_index = BUDGETS.index(k) if k in BUDGETS else len(BUDGETS)
        plast_random = np.random.default_rng(np.random.SeedSequence([seed, 1, budget_index]))
        uniforms = plast_random.random((8, len(values), k))[repeat]

    for frame, paths in enumerate(available):
        if len(paths) < max(9, k):
            continue
        if warm or strategy == 'RR':
            selected, pointer = round_robin(paths, k, pointer)
        elif strategy == 'RND':
            selected = rnd.choice(paths, size=k, replace=False).tolist()
        elif strategy == 'SV':
            selected = sorted(paths, key=lambda path: (-(frame - last_frames[path]) * variance[path], path))[:k]
        elif strategy == 'PLAST':
            selected = choose_plast(paths, k, frame, last_slots, last_enhancement, uniforms[frame])
        elif strategy in ('MIX', 'GREEDY'):
            n_high = k // 2 if strategy == 'MIX' else k
            selected = sorted(paths, key=lambda path: (-last_enhancement[path], path))[:n_high]
            remainder = [path for path in paths if path not in selected]
            selected.extend(sorted(remainder, key=lambda path: (last_frames[path], path))[:k - n_high])
        else:
            raise ValueError(f'Unknown strategy {strategy}')

        choices[frame] = selected
        readings = values[frame].tolist()
        deviations = [histories[path].add(frame, readings[path]) for path in selected]
        finite_deviations = sorted(dev for dev in deviations if math.isfinite(dev))
        n_devs = len(finite_deviations)
        if n_devs:
            current_common = (finite_deviations[(n_devs - 1) // 2] + finite_deviations[n_devs // 2]) / 2
        else:
            current_common = math.nan

        if not warm:
            errors_e0, errors_e1 = [], []
            for path in paths:
                if path in selected:
                    continue
                difference = last_readings[path] - readings[path]
                correction = current_common - last_common[path]
                errors_e0.append(difference * difference)
                shifted = difference + correction if math.isfinite(correction) else difference
                errors_e1.append(shifted * shifted)
            scores[frame, 0] = math.fsum(errors_e0) / len(paths)
            scores[frame, 1] = math.fsum(errors_e1) / len(paths)
            hits[frame] = sum(bool(hotspots[frame, path]) for path in selected)

        for slot, (path, deviation) in enumerate(zip(selected, deviations), start=1):
            last_readings[path] = readings[path]
            last_frames[path] = frame
            last_slots[path] = frame * N + slot
            last_common[path] = current_common
            last_enhancement[path] = deviation if math.isfinite(deviation) else 0.0
        warm = warm and -1 in last_frames

    return Trajectory(choices, scores, hits)


def run_tests():
    fixture = np.random.default_rng(47).normal(size=(32, N)) + 2.0
    fixture[13, :3] = np.nan
    available = [tuple(np.flatnonzero(np.isfinite(row)).tolist()) for row in fixture]
    hotspots = fixture > 3.0
    variance = np.ones(N)

    for strategy in STRATEGIES:
        full = simulate(fixture, available, hotspots, variance, N, strategy)
        assert np.isfinite(full.scores).any(), strategy
        assert np.all(full.scores[np.isfinite(full.scores)] == 0.0), strategy
    print('PASS full available budget yields M1 exactly zero for E0/E1 in every strategy')

    for strategy in STRATEGIES:
        original = simulate(fixture, available, hotspots, variance, 3, strategy)
        assert np.all(original.choices[13] == -1)
        for target in (6, 12, 14, 27):
            perturbed = fixture.copy()
            unselected = sorted(set(available[target]) - set(original.choices[target]))
            perturbed[target, unselected] = perturbed[target, unselected[::-1]] + 10_000
            changed = simulate(perturbed, available, hotspots, variance, 3, strategy)
            assert changed.choices.tobytes() == original.choices.tobytes(), (strategy, target)
    print('PASS perturbing unselected readings preserves choices for every strategy')

    for strategy in ('RND', 'PLAST'):
        original = simulate(fixture, available, hotspots, variance, 3, strategy, seed=SEED)
        repeated = simulate(fixture, available, hotspots, variance, 3, strategy, seed=SEED)
        for field in ('choices', 'scores', 'hits'):
            assert getattr(original, field).tobytes() == getattr(repeated, field).tobytes(), (strategy, field)
    print('PASS same seed reproduces RND and PLAST choices and scores bit for bit')


def paired_day_bootstrap(scores, reference, days):
    _, day_idx = np.unique(days, return_inverse=True)
    totals = np.bincount(day_idx, weights=scores)
    rr_totals = np.bincount(day_idx, weights=reference)
    rng = np.random.default_rng(SEED)
    draws = rng.integers(0, len(totals), size=(BOOTSTRAPS, len(totals)))
    sampled_rr = rr_totals[draws].sum(axis=1)
    if reference.sum() <= 0 or np.any(sampled_rr <= 0):
        raise ValueError('Paired relative MSE is undefined for zero reference error')
    sampled_pct = 100 * (totals[draws].sum(axis=1) / sampled_rr - 1)
    point = 100 * (scores.sum() / reference.sum() - 1)
    low, high = np.quantile(sampled_pct, [0.025, 0.975])
    return float(point), float(low), float(high)


def evaluate(frames):
    values = frames['ch4']
    available = [tuple(np.flatnonzero(np.isfinite(row)).tolist()) for row in values]
    eligible = np.array([len(paths) >= 9 for paths in available])
    dev_eligible = eligible & (frames['split'] == 'dev')
    variance = np.nanvar(values[dev_eligible], axis=0, ddof=1)
    centered = np.full_like(values, np.nan)
    centered[eligible] = values[eligible] - np.nanmedian(values[eligible], axis=1)[:, None]
    hotspot_thresholds = np.nanquantile(centered[dev_eligible], 0.99, axis=0)
    if not np.isfinite(variance).all() or not np.isfinite(hotspot_thresholds).all():
        raise ValueError('Insufficient development statistics for a path')
    hotspots = centered > hotspot_thresholds
    days = frames['time_ns'].astype('datetime64[ns]').astype('datetime64[D]')
    results = []
    for k in BUDGETS:
        rr = simulate(values, available, hotspots, variance, k, 'RR')
        scoreable = np.isfinite(rr.scores[:, 0])
        for strategy in STRATEGIES:
            n_repeats = 8 if strategy == 'PLAST' else 1
            if strategy == 'RR':
                runs = [rr]
            else:
                runs = [simulate(values, available, hotspots, variance, k, strategy, repeat=i)
                        for i in range(n_repeats)]
            for run in runs:
                if not np.array_equal(scoreable[:, None], np.isfinite(run.scores[:, :1])):
                    raise ValueError('Strategies do not share the same scoreable frames')
                chosen = run.choices[eligible]
                if not (np.all(chosen >= 0) and np.all(np.diff(np.sort(chosen, axis=1), axis=1) > 0)):
                    raise ValueError(f'Invalid measurement budget for {strategy} at k={k}')
                truth_mask = np.isfinite(values[eligible])
                if not np.take_along_axis(truth_mask, chosen, axis=1).all():
                    raise ValueError(f'Unavailable path selected by {strategy} at k={k}')
            for split in ('dev', 'val'):
                scored = (frames['split'] == split) & scoreable
                scores = np.stack([run.scores[scored] for run in runs]).mean(axis=0)
                total_hotspots = int(hotspots[scored].sum())
                hits = float(np.mean([run.hits[scored].sum() for run in runs]))
                for estimator_i, estimator in enumerate(ESTIMATORS):
                    mse = scores[:, estimator_i]
                    point, low, high = paired_day_bootstrap(mse, rr.scores[scored, estimator_i], days[scored])
                    results.append(dict(
                        split=split, k=k, estimator=estimator, strategy=strategy,
                        n_frames=int(scored.sum()), m1_ppm2=float(mse.mean()),
                        m2_hotspot_coverage=hits / total_hotspots if total_hotspots else math.nan,
                        n_hotspots=total_hotspots, n_hotspots_hit=hits,
                        delta_vs_rr_pct=point, ci95_low_pct=low, ci95_high_pct=high,
                        n_utc_days=len(np.unique(days[scored])), n_strategy_repeats=n_repeats,
                    ))
        print(f'Completed both splits at k={k}', flush=True)
    statistics = dict(dev_path_variance_ppm2=variance.tolist(), hotspot_threshold_ppm=hotspot_thresholds.tolist())
    return pd.DataFrame(results), statistics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('test', 'run'))
    args = parser.parse_args()
    run_tests()
    if args.stage == 'test':
        return

    protocol = OUT / 'PROTOCOL_FAST.md'
    recorded_hash = '741c0d4e7e5dc44a8ded448b2fd6b02f07720259c8c56a84c402ca9145fba185'
    protocol_hash = file_hash(protocol)
    if protocol_hash != recorded_hash:
        raise ValueError('Frozen protocol hash did not match the progress log')
    start = pd.Timestamp.now(tz='America/Los_Angeles')
    frames, audit = build_frames()
    np.savez_compressed(OUT / 'frames.npz', **frames)
    all_results, statistics = evaluate(frames)
    dev = all_results.loc[all_results['split'].eq('dev')]
    val = all_results.loc[all_results['split'].eq('val')]
    index = val.set_index(['k', 'estimator', 'strategy'], drop=False)
    primary = index.loc[[(3, 'E0', 'MIX'), (3, 'E0', 'SV')]]
    dev.to_csv(OUT / 'results_dev.csv', index=False)
    val.to_csv(OUT / 'results_val.csv', index=False)
    primary.to_csv(OUT / 'primary_val.csv', index=False)
    audit.update(statistics)
    audit.update({
        'analysis_status': 'exploratory; validation segment previously inspected',
        'command': [sys.executable, '-B', '-m', 'analysis.mirico_replay.replay', args.stage],
        'environment': {'python': platform.python_version(), 'numpy': np.__version__,
                        'pandas': pd.__version__, 'scipy': scipy.__version__, 'numeric_threads': 1},
        'working_source_status': 'Workspace root has no Git metadata; exact file SHA-256 recorded.',
        'code_sha256': file_hash(Path(__file__)),
        'frozen_protocol_sha256': protocol_hash,
        'seeds': {'RND': SEED, 'PLAST_entropy_root': SEED, 'paired_UTC_day_bootstrap': SEED},
        'bootstrap_replicates': BOOTSTRAPS,
        'dev_utc': '[2021-06-14, 2021-08-01)', 'val_utc': '[2021-08-01, 2021-08-21)',
        'sealed_utc': '[2021-08-21, 2021-09-12)',
        'started_at': start.isoformat(),
        'finished_at': pd.Timestamp.now(tz='America/Los_Angeles').isoformat(),
        'output_directory': str(OUT),
    })
    (OUT / 'RUN_AUDIT.json').write_text(json.dumps(audit, indent=2) + '\n', encoding='utf-8')
    print(primary[['k', 'estimator', 'strategy', 'n_frames', 'm1_ppm2',
                   'delta_vs_rr_pct', 'ci95_low_pct', 'ci95_high_pct']].to_string(index=False))


if __name__ == '__main__':
    main()
