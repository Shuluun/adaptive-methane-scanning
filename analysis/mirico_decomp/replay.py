"""Budget-matched causal replay for the frozen MIRICO decomposition."""

import argparse
from bisect import bisect_left, insort
from collections import deque
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import sys
from time import perf_counter

import numpy as np
import pandas as pd
import scipy
from scipy.io import netcdf_file


NS = 1_000_000_000
GRID_NS = 121_600_000_000
DAY_NS = 86_400 * NS
HISTORY_NS = 3 * DAY_NS
START = pd.Timestamp('2021-06-14')
VALIDATION = pd.Timestamp('2021-08-01')
SEAL = pd.Timestamp('2021-08-21')
MONTHS = ('June', 'July', 'August')
FIELDS = ('TIME_STAMP_DAYS', 'RETRO_ID', 'CH4_CONC_PPM', 'CH4_CONC_ERROR_PPM',
          'WIND_MAG_M_S', 'WIND_DIR_DEG', 'PRESS', 'TEMP')
POLICIES = ('RR', 'WFIX', 'MIX', 'MIXW', 'SV', 'ORACLE')
STRIDES = (1, 2, 4, 8)
SEED = 271828
BUDGET = 3


def write_json(path, data):
    with path.open('x', encoding='utf-8') as handle:
        json.dump(data, handle, indent=2, ensure_ascii=False, allow_nan=False)
        handle.write('\n')


def read_approved_rows(raw):
    frames = []
    hashes = {}
    for month in MONTHS:
        filename = f'{month}_2021_dataset.nc'
        digest = hashlib.sha256()
        with netcdf_file(raw / filename, 'r', mmap=True) as dataset:
            jd = dataset.variables[FIELDS[0]].data
            mask = (jd >= START.to_julian_date()) & (jd < SEAL.to_julian_date())
            del jd
            values = {field: np.array(dataset.variables[field].data[mask], dtype=dtype)
                      for field, dtype in zip(FIELDS, ('<f8', '<i2', *('<f8',) * 6))}
        for field, rows in values.items():
            if not np.isfinite(rows).all():
                raise ValueError(f'Nonfinite authorized data in {filename}: {field}')
            digest.update(field.encode('ascii') + b'\0')
            digest.update(rows.tobytes())
        hashes[filename] = {'approved_input_sha256': digest.hexdigest(), 'rows': int(mask.sum())}
        frames.append(pd.DataFrame(values))

    table = pd.concat(frames, ignore_index=True)
    exact = table.drop_duplicates()
    keys = list(FIELDS[:2])
    if exact.duplicated(keys).any():
        raise ValueError('Conflicting concentrations or metadata on a duplicate timestamp-path key')
    table = exact.sort_values(keys, ignore_index=True)
    if not table.RETRO_ID.between(0, 10).all():
        raise ValueError('Unexpected RETRO_ID')
    table['utc_ns'] = pd.to_datetime(table.TIME_STAMP_DAYS, origin='julian', unit='D').array.as_unit('ns').asi8
    if table.utc_ns.min() < START.value or table.utc_ns.max() >= SEAL.value:
        raise ValueError('Admitted UTC timestamp outside authorized rows')
    ingest = {'months': hashes, 'rows_before_exact_dedup': sum(item['rows'] for item in hashes.values()),
              'rows_after_exact_dedup': len(table), 'all_field_conflicting_duplicate_keys': 0,
              'latest_admitted_utc': utc_label(int(table.utc_ns.max())),
              'sha256_encoding': 'Per file, archive row order, ASCII variable names + NUL then masked little-endian column bytes; RETRO_ID=int16, rest=float64.'}
    return table, ingest


def utc_label(ns):
    return pd.Timestamp(ns, unit='ns', tz='UTC').isoformat()


def grid_case(records, full_anchor, drop_retro4):
    subset = records.loc[records.RETRO_ID != 4].copy() if drop_retro4 else records.copy()
    paths = np.array([path for path in range(11) if path != 4 or not drop_retro4])
    min_paths = 8 if drop_retro4 else 9
    subset['slot'] = (subset.utc_ns - full_anchor) // GRID_NS
    subset['grid_utc_ns'] = full_anchor + subset.slot * GRID_NS
    starts = subset.grid_utc_ns
    complete = subset.loc[((starts + GRID_NS <= VALIDATION.value) | (starts >= VALIDATION.value))
                          & (starts + GRID_NS <= SEAL.value)]
    within = {}
    for label, data in [('combined', complete), ('development', complete.loc[complete.grid_utc_ns < VALIDATION.value]),
                        ('validation', complete.loc[complete.grid_utc_ns >= VALIDATION.value])]:
        counts = data.groupby(['slot', 'RETRO_ID'], sort=False).size()
        if not len(counts):
            raise ValueError(f'No grid observations for {label}')
        repeats = len(data) - len(counts)
        group_repeats = int((counts > 1).sum())
        within[label] = {'rows': len(data), 'path_grids': len(counts), 'extra_rows': repeats,
                         'extra_row_fraction': repeats / len(data), 'repeated_path_grids': group_repeats,
                         'repeated_path_grid_fraction': group_repeats / len(counts)}
    first = complete.drop_duplicates(['slot', 'RETRO_ID'], keep='first')
    grid = first.pivot(index='slot', columns='RETRO_ID', values='CH4_CONC_PPM').reindex(columns=paths)
    slots = grid.index.to_numpy(dtype=np.int64)
    truth = grid.to_numpy(dtype=np.float64)
    times = full_anchor + slots * GRID_NS
    available = np.isfinite(truth)
    score_base = available.sum(axis=1) >= min_paths
    train = score_base & (times < VALIDATION.value)
    raw_dev = subset.loc[subset.utc_ns < VALIDATION.value]
    deltas = raw_dev.groupby('RETRO_ID').CH4_CONC_PPM.diff()
    weights = deltas.groupby(raw_dev.RETRO_ID).std(ddof=1).reindex(paths).to_numpy()
    variance = np.nanvar(truth[train], axis=0, ddof=1)
    if not np.isfinite(weights).all() or np.any(weights <= 0) or not np.isfinite(variance).all():
        raise ValueError('Undefined development weights or variances')
    audit = {'drop_retro4': drop_retro4, 'paths': paths.tolist(), 'availability_gate': min_paths,
             'excluded_boundary_records': len(subset) - len(complete), 'within_grid_duplicates': within,
             'weights_ppm': dict(zip(map(str, paths), weights.tolist())),
             'sv_variances_ppm2': dict(zip(map(str, paths), variance.tolist())),
             'cadences': []}
    return slots[score_base], times[score_base], truth[score_base], weights, variance, audit


def rr_select(available, pointer, budget):
    selection = []
    while len(selection) < budget:
        if available[pointer]:
            selection.append(pointer)
        pointer = (pointer + 1) % len(available)
    return np.asarray(selection, dtype=np.intp), pointer


def top(candidates, score, n):
    order = np.lexsort((candidates, -score[candidates]))
    return candidates[order[:n]]


def choose(policy, available, age, enhancement, passes, weights, variance, budget, estimates, oracle_truth=None):
    candidates = np.flatnonzero(available)
    if policy == 'WFIX':
        return top(candidates, -passes, budget)
    if policy == 'SV':
        return top(candidates, age * variance, budget)
    if policy == 'ORACLE':
        if oracle_truth is None:
            raise ValueError('ORACLE requires current truth')
        return top(candidates, np.abs(oracle_truth - estimates), budget)

    focus = top(candidates, enhancement, budget // 2)
    remaining = candidates[~np.isin(candidates, focus)]
    aged_priority = age * weights if policy == 'MIXW' else age
    return np.concatenate((focus, top(remaining, aged_priority, budget - len(focus))))


@dataclass
class RollingPath:
    time_order: deque
    value_order: list

    def get_enhancement(self, slot, value):
        cutoff = slot * GRID_NS - HISTORY_NS
        while self.time_order and self.time_order[0][0] < cutoff:
            _, expired = self.time_order.popleft()
            self.value_order.pop(bisect_left(self.value_order, expired))
        count = len(self.value_order)
        if not count:
            enhancement = 0.
        else:
            median = (self.value_order[count // 2] + self.value_order[(count - 1) // 2]) / 2.
            enhancement = value - median
        self.time_order.append((slot * GRID_NS, value))
        insort(self.value_order, value)
        return enhancement


def warmup_length(truth, budget):
    seen = np.zeros(truth.shape[1], dtype=bool)
    pointer = 0
    for i, values in enumerate(truth, start=1):
        chosen, pointer = rr_select(np.isfinite(values), pointer, budget)
        seen[chosen] = True
        if seen.all():
            return i
    raise ValueError('RR never finished the shared budget-matched initialization')


def frame_mse(values, estimates, available, chosen):
    residual_squared = np.square(values - estimates)
    residual_squared[chosen] = 0.
    return residual_squared[available].mean()


@dataclass
class ScanState:
    estimates: np.ndarray
    last_slot: np.ndarray
    enhancement: np.ndarray
    passes: np.ndarray
    pointer: int
    history: list

    @classmethod
    def initialize(cls, policy, n_paths):
        history = [RollingPath(deque(), []) for _ in range(n_paths)] if policy in ('MIX', 'MIXW') else []
        return cls(np.full(n_paths, np.nan), np.full(n_paths, -1, dtype=np.int64),
                   np.zeros(n_paths), np.zeros(n_paths), 0, history)


def run_policy(policy, slots, truth, weights, variance, hotspots, budget, n_warmup, state=None):
    n_frames, n_paths = truth.shape
    if state is None:
        state = ScanState.initialize(policy, n_paths)
    inv_weights = 1 / weights
    frame_errors = np.empty(n_frames - n_warmup)
    selections = np.zeros((n_frames - n_warmup, n_paths), dtype=bool)
    for position, (slot, values) in enumerate(zip(slots, truth)):
        available = np.isfinite(values)
        warming = position < n_warmup
        if warming or policy == 'RR':
            chosen, state.pointer = rr_select(available, state.pointer, budget)
        else:
            chosen = choose(policy, available, slot - state.last_slot, state.enhancement, state.passes,
                            weights, variance, budget, state.estimates, values if policy == 'ORACLE' else None)
        if not warming:
            record = position - n_warmup
            frame_errors[record] = frame_mse(values, state.estimates, available, chosen)
            selections[record, chosen] = True
            if policy == 'WFIX':
                state.passes[chosen] += inv_weights[chosen]
        if state.history:
            for path in chosen:
                state.enhancement[path] = state.history[path].get_enhancement(int(slot), float(values[path]))
        state.estimates[chosen] = values[chosen]
        state.last_slot[chosen] = slot

    if not np.isfinite(frame_errors).all() or not (selections.sum(axis=1) == budget).all():
        raise ValueError(f'Unscorable estimate or invalid visit budget for {policy}')
    if (selections & ~np.isfinite(truth[n_warmup:])).any():
        raise ValueError(f'{policy} visited an unavailable path')
    return {'m1': frame_errors, 'hot_hits': (selections & hotspots).sum(axis=1),
            'hot_total': hotspots.sum(axis=1), 'visits': selections}


def replay_cadence(slots, times, truth, weights, variance, stride, drop_retro4):
    mask = slots % stride == 0
    slots, times, truth = slots[mask], times[mask], truth[mask]
    is_dev = times < VALIDATION.value
    n_warm = warmup_length(truth, BUDGET)
    if not is_dev[:n_warm].all() or not is_dev[n_warm:].any() or is_dev[n_warm:].all():
        raise ValueError(f'Invalid initialization or split for stride {stride}')
    scored_truth = truth[n_warm:]
    contrast = scored_truth - np.nanmedian(scored_truth, axis=1)[:, None]
    n_dev = int(is_dev.sum())
    n_dev_scored = n_dev - n_warm
    thresholds = np.nanquantile(contrast[:n_dev_scored], .99, axis=0, method='linear')
    hotspots = contrast > thresholds
    states = {policy: ScanState.initialize(policy, truth.shape[1]) for policy in POLICIES}
    dev_metrics = {policy: run_policy(policy, slots[:n_dev], truth[:n_dev], weights, variance,
                                      hotspots[:n_dev_scored], BUDGET, n_warm, states[policy])
                   for policy in POLICIES}
    winner = min(('MIX', 'MIXW', 'SV'), key=lambda policy: dev_metrics[policy]['m1'].mean())
    val_metrics = {policy: run_policy(policy, slots[n_dev:], truth[n_dev:], weights, variance,
                                      hotspots[n_dev_scored:], BUDGET, 0, states[policy])
                   for policy in POLICIES}
    metrics = {policy: {key: np.concatenate((dev_metrics[policy][key], val_metrics[policy][key]))
                        for key in dev_metrics[policy]}
               for policy in POLICIES}
    case = {'drop_retro4': drop_retro4, 'stride': stride, 'period_s': stride * GRID_NS / NS,
            'grid_utc_ns': times[n_warm:], 'is_dev': is_dev[n_warm:], 'metrics': metrics,
            'development_winner': winner}
    audit = {'stride': stride, 'period_s': case['period_s'], 'warmup_decision_grids': n_warm,
             'last_warmup_utc': utc_label(int(times[n_warm - 1])),
             'score_grids_dev': int(case['is_dev'].sum()), 'score_grids_val': int((~case['is_dev']).sum()),
             'available_eligible_grids': len(truth), 'thresholds_ppm': thresholds.tolist(),
             'development_winner_locked_before_validation_scoring': winner,
             'first_validation_grid_utc': utc_label(int(case['grid_utc_ns'][~case['is_dev']][0])),
             'last_validation_grid_utc': utc_label(int(case['grid_utc_ns'][-1]))}
    return case, audit


def test():
    from summarize import bootstrap_daily_m1

    rng = np.random.default_rng(SEED)
    slots = np.arange(80, dtype=np.int64)
    fixture = rng.normal(2., .2, size=(len(slots), 7))
    n_paths = fixture.shape[1]
    weights = np.array([.85, .93, 1.02, 1.17, 1.31, 1.41, 1.54])
    variance = np.square(weights)
    hotspots = np.zeros_like(fixture[1:], dtype=bool)
    for policy in POLICIES:
        result = run_policy(policy, slots, fixture, weights, variance, hotspots, n_paths, 1)
        assert np.count_nonzero(result['m1']) == 0, policy
    print('PASS full budget gives exactly zero M1 for all six strategies')

    fixture[20, 5] = np.nan
    n_warm = warmup_length(fixture, BUDGET)
    hotspots = np.zeros_like(fixture[n_warm:], dtype=bool)
    for policy in POLICIES[:-1]:
        result = run_policy(policy, slots, fixture, weights, variance, hotspots, BUDGET, n_warm)
        for i in (15, 20, 27, 45):
            changed = fixture.copy()
            untouched = ~result['visits'][i - n_warm] & np.isfinite(fixture[i])
            changed[i, untouched] = changed[i, untouched][::-1]
            other = run_policy(policy, slots, changed, weights, variance, hotspots, BUDGET, n_warm)
            assert np.array_equal(result['visits'][:i - n_warm + 1], other['visits'][:i - n_warm + 1]), policy
    print('PASS same-frame unselected truth permutations preserve decisions for all five deployable policies')

    visits = np.zeros(n_paths, dtype=np.int64)
    passes = np.zeros(n_paths)
    available = np.ones(n_paths, dtype=bool)
    for _ in range(12_000):
        chosen = choose('WFIX', available, slots[:n_paths], variance, passes, weights, variance,
                        BUDGET, weights)
        visits[chosen] += 1
        passes[chosen] += 1 / weights[chosen]
    proportion_error = np.abs((visits / visits.sum()) / (weights / weights.sum()) - 1).max()
    assert proportion_error < .02, proportion_error
    print(f'PASS WFIX all-path proportionality, worst relative error {proportion_error:.6%}')

    def seeded_products(seed):
        rng = np.random.default_rng(seed)
        values = rng.normal(2., .2, fixture.shape)
        scores = np.column_stack([run_policy(policy, slots, values, weights, variance, hotspots,
                                             BUDGET, n_warm)['m1'] for policy in POLICIES])
        times = slots[n_warm:] * (DAY_NS // 13)
        draws = bootstrap_daily_m1(scores, times, seed)
        return scores.tobytes(), draws.tobytes()

    assert seeded_products(SEED) == seeded_products(SEED)
    assert seeded_products(SEED) != seeded_products(SEED + 1)
    scores = np.array([[1., 2.], [2., 4.], [3., 6.]])
    times = np.array([0, DAY_NS, DAY_NS + GRID_NS])
    paired = bootstrap_daily_m1(scores, times, SEED)
    assert np.array_equal(paired[:, 1], 2 * paired[:, 0])
    assert not np.array_equal(paired, bootstrap_daily_m1(scores, times, SEED + 1))
    print('PASS same-seed synthetic replay and draw matrix reproduce bit-for-bit')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--test', action='store_true')
    parser.add_argument('--raw', type=Path, default=Path('data/raw/stfc_mirico_2021'))
    parser.add_argument('--out', type=Path, default=Path('outputs/mirico_decomp_20261206_001'))
    args = parser.parse_args()
    if args.test:
        test()
        return

    from summarize import emit_tables

    planned_outputs = ['mirico_results_dev.csv', 'mirico_results_val.csv', 'mirico_decomp_val.csv',
                       'mirico_primary_val.csv', 'RUN_MANIFEST.json']
    for name in planned_outputs:
        if (args.out / name).exists():
            raise FileExistsError(args.out / name)
    started = datetime.now(timezone.utc).isoformat()
    tick = perf_counter()
    records, ingest = read_approved_rows(args.raw)
    print(f"Ingested {len(records):,} unique authorized rows; latest {ingest['latest_admitted_utc']}", flush=True)
    anchor = int(records.utc_ns.min())
    cases = []
    audits = []
    for drop_retro4 in (False, True):
        slots, times, truth, weights, variance, audit = grid_case(records, anchor, drop_retro4)
        for stride in STRIDES:
            case, cadence_audit = replay_cadence(slots, times, truth, weights, variance, stride, drop_retro4)
            cases.append(case)
            audit['cadences'].append(cadence_audit)
            print(f"Scored drop4={drop_retro4} stride={stride}: {cadence_audit['score_grids_dev']:,} dev, "
                  f"{cadence_audit['score_grids_val']:,} val grids", flush=True)
        audits.append(audit)
    emit_tables(args.out, cases)
    thread_vars = ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS',
                   'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')
    inputs = (Path(__file__), Path(__file__).with_name('summarize.py'), args.out / 'PROTOCOL_DECOMP.md')
    primary = next(case for case in cases if case['stride'] == 1 and not case['drop_retro4'])
    verification_targets = {policy: float(primary['metrics'][policy]['m1'][~primary['is_dev']].mean())
                            for policy in ('RR', 'WFIX', 'MIX')}
    manifest = {'start_utc': started, 'elapsed_s': round(perf_counter() - tick, 3),
                'command': [sys.executable, '-B', *sys.argv], 'cwd': str(Path.cwd()),
                'output_dir': str(args.out.resolve()), 'raw_dir': str(args.raw.resolve()),
                'python': platform.python_version(), 'numpy': np.__version__, 'pandas': pd.__version__,
                'scipy': scipy.__version__, 'threads': {key: os.environ.get(key) for key in thread_vars},
                'source_version': 'Workspace root has no Git metadata; use recorded source hashes.',
                'code_protocol_sha256': {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs},
                'seed': SEED, 'bootstrap_draws': 1000, 'budget': BUDGET, 'estimator': 'E0',
                'scope': 'Exploratory replay. Validation segment previously inspected.',
                'split': {'anchor_utc': utc_label(anchor), 'validation_start_utc': VALIDATION.isoformat() + 'Z',
                          'sealed_start_utc': SEAL.isoformat() + 'Z'},
                'ingest': ingest, 'setting_audits': audits,
                'verification_only_val_m1_ppm2_full_path_121p6_s': verification_targets}
    write_json(args.out / 'RUN_MANIFEST.json', manifest)


if __name__ == '__main__':
    main()
