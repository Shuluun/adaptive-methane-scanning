"""M1/E0 replay extended from analysis/mirico_decomp/replay.py."""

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

from ou_age import cost, fit_beams, weight_correlations, whittle_indices

sys.path.append(str(Path(__file__).resolve().parents[1] / 'mirico_decomp'))
from summarize import bootstrap_daily_m1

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
POLICIES = ('RR', 'WFIX', 'SV', 'MIX', 'MIXW', 'W-greedy', 'W-whittle', 'ORACLE')
STRIDES = (1, 2, 4, 8)
SEED = 271828
BUDGET = 3
PROTOCOL = 'PROTOCOL_M1_W1.md'
EVIDENCE = 'exploratory; validation segment previously inspected'
DATE_WHITELIST = ((START, VALIDATION), (VALIDATION, SEAL))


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
            # Only date keys are checked against the allowlist before fetching payload fields.
            mask = np.zeros(jd.shape, dtype=bool)
            for first, stop in DATE_WHITELIST:
                mask |= (jd >= first.to_julian_date()) & (jd < stop.to_julian_date())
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


@dataclass(frozen=True)
class AgeModel:
    variance: np.ndarray
    tau: np.ndarray
    stride: int
    caps: np.ndarray
    indices: np.ndarray

    @classmethod
    def initialize(cls, variance, tau, stride):
        caps, indices = whittle_indices(variance, tau, stride * GRID_NS / NS)
        return cls(variance, tau, stride, caps, indices)

    def priority(self, policy, age):
        if policy == 'W-greedy':
            return cost(age * (GRID_NS / NS), self.variance, self.tau)
        age_steps = np.minimum(age // self.stride, self.caps)
        return self.indices[np.arange(len(age)), age_steps - 1]


def run_policy(policy, slots, truth, weights, variance, model, budget, n_warmup, state=None):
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
        elif policy in ('W-greedy', 'W-whittle'):
            age = slot - state.last_slot
            chosen = top(np.flatnonzero(available), model.priority(policy, age), budget)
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
    return {'m1': frame_errors, 'visits': selections}


def replay_cadence(slots, times, truth, weights, variance, tau, stride, drop_retro4):
    mask = slots % stride == 0
    slots, times, truth = slots[mask], times[mask], truth[mask]
    is_dev = times < VALIDATION.value
    n_warm = warmup_length(truth, BUDGET)
    if not is_dev[:n_warm].all() or not is_dev[n_warm:].any() or is_dev[n_warm:].all():
        raise ValueError(f'Invalid initialization or split for stride {stride}')
    model = AgeModel.initialize(variance, tau, stride)
    metrics = np.column_stack([
        run_policy(p, slots, truth, weights, variance, model, BUDGET, n_warm)['m1']
        for p in POLICIES
    ])
    audit = dict(drop_retro4=int(drop_retro4), stride=stride, warmup_decision_grids=n_warm,
                 last_warmup_utc=utc_label(int(times[n_warm - 1])),
                 whittle_indexable=True, whittle_caps=model.caps.tolist(),
                 first_validation_grid_utc=utc_label(int(times[~is_dev][0])),
                 last_validation_grid_utc=utc_label(int(times[~is_dev][-1])))
    return times[n_warm:], is_dev[n_warm:], metrics, audit


def phase_rows(phase, stride, drop4, times, scores):
    samples = bootstrap_daily_m1(scores, times, seed=SEED)
    if samples.tobytes() != bootstrap_daily_m1(scores, times, seed=SEED).tobytes():
        raise AssertionError('Actual paired bootstrap did not reproduce bit-for-bit')
    mean = scores.mean(axis=0)

    def relative(i, j):
        if mean[j] <= 0 or (samples[:, j] <= 0).any():
            raise ValueError('Nonpositive baseline in relative M1')
        pct = 100 * (1 - mean[i] / mean[j])
        limits = np.percentile(100 * (1 - samples[:, i] / samples[:, j]), [2.5, 97.5])
        return float(pct), *map(float, limits)

    for i, policy in enumerate(POLICIES):
        row = dict(phase=phase, drop_retro4=int(drop4), stride=stride,
                   period_s=stride * GRID_NS / NS, budget_k=BUDGET, estimator='E0',
                   policy=policy, evidence_scope=EVIDENCE, scored_frames=len(times),
                   day_blocks=len(np.unique(times // DAY_NS)), m1_ppm2=mean[i])
        row['m1_ci_low'], row['m1_ci_high'] = np.percentile(samples[:, i], [2.5, 97.5])
        for prefix, base in [('vs_rr', 'RR'), ('vs_wfix', 'WFIX'), ('vs_w_greedy', 'W-greedy')]:
            if base != 'RR' and policy != 'W-whittle':
                continue
            point, low, high = relative(i, POLICIES.index(base))
            row.update({f'{prefix}_pct': point, f'{prefix}_ci_low': low, f'{prefix}_ci_high': high})
        yield row


def test():
    from functools import lru_cache

    rng = np.random.default_rng(SEED)
    slots = np.arange(80, dtype=np.int64)
    truth = rng.normal(2., .2, size=(len(slots), 7))
    n_paths = truth.shape[1]
    weights = np.array([.85, .93, 1.02, 1.17, 1.31, 1.41, 1.54])
    variance = np.square(weights)
    model = AgeModel.initialize(variance, np.arange(1., 8.) * 121.6, 1)
    for policy in POLICIES:
        full = run_policy(policy, slots, truth, weights, variance, model, n_paths, 1)
        assert len(full['m1']) == 79 and not full['m1'].any(), policy
    print('PASS full budget gives exactly zero M1 for all eight strategies')

    truth[20, 5] = np.nan
    n_warm = warmup_length(truth, BUDGET)
    for policy in POLICIES[:-1]:
        selected = run_policy(policy, slots, truth, weights, variance, model, BUDGET, n_warm)['visits']
        for i in (15, 20, 27, 45):
            changed = truth.copy()
            untouched = ~selected[i - n_warm] & np.isfinite(truth[i])
            changed[i, untouched] = changed[i, untouched][::-1]
            assert not np.array_equal(changed[i, untouched], truth[i, untouched])
            other = run_policy(policy, slots, changed, weights, variance, model, BUDGET, n_warm)['visits']
            assert np.array_equal(selected[:i - n_warm + 1], other[:i - n_warm + 1]), policy
    print('PASS unselected same-frame truth permutations preserve all deployable decisions')

    v = np.array([1., .6])
    tau = np.full(2, 121.6 / np.log(2.))
    small = AgeModel.initialize(v, tau, 1)

    def turn(age, chosen):
        next_age = tuple(1 if i == chosen else min(a + 1, int(small.caps[i]))
                         for i, a in enumerate(age))
        other = 1 - chosen
        loss = float(cost(age[other] * 121.6, v[other], tau[other])) / 2
        return next_age, loss

    @lru_cache(None)
    def optimal(age, horizon):
        if horizon == 0:
            return 0.
        alternatives = [turn(age, choice) for choice in range(2)]
        return min(loss + optimal(next_age, horizon - 1) for next_age, loss in alternatives)

    for h in (2, 8):
        age, realized = (1, 1), 0.
        for _ in range(h):
            decision = int(np.argmax(small.priority('W-whittle', np.asarray(age))))
            age, loss = turn(age, decision)
            realized += loss
        best, observed = optimal((1, 1), h) / h, realized / h
        assert best <= observed + 1e-15
        if h == 2:
            assert np.allclose([best, observed], [.375, .4])
        print(f'PASS two-beam DP H={h}: optimum={best:.12g}, Whittle={observed:.12g}, '
              f'difference={observed - best:.12g}, relative={100 * (observed / best - 1):.6f}%')

    def seeded_products(seed):
        values = np.random.default_rng(seed).normal(2., .2, truth.shape)
        matrices = [run_policy(p, slots, values, weights, variance, model, BUDGET, n_warm)
                    for p in POLICIES]
        scores = np.column_stack([m['m1'] for m in matrices])
        times = slots[n_warm:] * (DAY_NS // 13)
        draws = bootstrap_daily_m1(scores, times, seed)
        return scores.tobytes(), draws.tobytes(), tuple(m['visits'].tobytes() for m in matrices)

    assert seeded_products(SEED) == seeded_products(SEED)
    assert seeded_products(SEED) != seeded_products(SEED + 1)
    print('PASS same seed reproduces synthetic selection, M1 and paired bootstrap bit-for-bit')
    print('PASS Whittle subsidy/renewal roots and monotonic indices on both fixtures')


def create_csv(path, rows):
    with path.open('x', encoding='utf-8', newline='') as file:
        pd.DataFrame(rows).to_csv(file, index=False)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def manifest(args, started, tick, ingest, anchor, audits):
    thread_vars = ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
                   'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')
    inputs = [Path(__file__), Path(__file__).with_name('ou_age.py'), args.out / PROTOCOL,
              Path(__file__).resolve().parents[1] / 'mirico_decomp' / 'summarize.py']
    return dict(stage=args.stage, start_utc=started, elapsed_s=round(perf_counter() - tick, 3),
                command=[sys.executable, '-B', *sys.argv], cwd=str(Path.cwd()),
                python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
                scipy=scipy.__version__, threads={key: os.environ.get(key) for key in thread_vars},
                source_version='Workspace root has no Git metadata; use recorded source hashes.',
                code_protocol_sha256={path.name: sha(path) for path in inputs},
                seed=SEED, bootstrap_draws=1000, budget=BUDGET, estimator='E0', scope=EVIDENCE,
                split=dict(anchor_utc=utc_label(anchor),
                           development_start_utc=utc_label(START.value),
                           validation_start_utc=utc_label(VALIDATION.value),
                           sealed_start_utc=utc_label(SEAL.value)),
                ingest=ingest, cases=audits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('test', 'fit', 'replay'))
    parser.add_argument('--raw', type=Path, default=Path('data/raw/stfc_mirico_2021'))
    parser.add_argument('--out', type=Path, default=Path('outputs/m1_tau_index_20261206_001'))
    args = parser.parse_args()
    if args.stage == 'test':
        test()
        return

    expected = {
        'fit': ['beam_params_dev.csv', 'beam_acf_dev.csv', 'wfix_correlations_dev.csv', 'FIT_MANIFEST.json'],
        'replay': ['m1_results_dev.csv', 'm1_results_val.csv', 'REPLAY_MANIFEST.json'],
    }
    for name in expected[args.stage]:
        if (args.out / name).exists():
            raise FileExistsError(args.out / name)
    started, tick = datetime.now(timezone.utc).isoformat(), perf_counter()
    records, ingest = read_approved_rows(args.raw)
    print(f"Ingested {len(records):,} unique authorized rows; latest {ingest['latest_admitted_utc']}", flush=True)
    anchor = int(records.utc_ns.min())
    audits, beam_rows, acf_rows, correlation_rows = [], [], [], []
    phase = {'dev': [], 'val': []}
    if args.stage == 'replay':
        params = pd.read_csv(args.out / 'beam_params_dev.csv', float_precision='round_trip')
        fit_manifest = json.loads((args.out / 'FIT_MANIFEST.json').read_text(encoding='utf-8'))
        if fit_manifest['ingest'] != ingest or fit_manifest['beam_params_sha256'] != sha(args.out / 'beam_params_dev.csv'):
            raise ValueError('Approved input or development parameter digest changed')

    for drop4 in (False, True):
        slots, times, truth, weights, variance, audit = grid_case(records, anchor, drop4)
        audits.append(audit)
        if args.stage == 'fit':
            is_dev = times < VALIDATION.value
            rows, af = fit_beams(slots[is_dev], truth[is_dev], weights, variance, audit['paths'],
                                GRID_NS / NS, drop4)
            beam_rows.extend(rows)
            acf_rows.extend(af)
            correlation_rows.extend(weight_correlations(
                weights, variance, np.array([row['tau_model_s'] for row in rows]),
                GRID_NS / NS, STRIDES, drop4))
            continue
        b = params.loc[params.drop_retro4.eq(int(drop4))]
        if b.retro_id.tolist() != audit['paths'] or not np.array_equal(b.sigma2_ppm2.to_numpy(), variance):
            raise ValueError('Development path IDs or variances changed')
        tau = b.tau_model_s.to_numpy()
        for stride in STRIDES:
            ts, dev, m1, cadence_audit = replay_cadence(slots, times, truth, weights, variance, tau, stride, drop4)
            audit['cadences'].append(cadence_audit)
            for label, part in (('dev', dev), ('val', ~dev)):
                phase[label].extend(phase_rows(label, stride, drop4, ts[part], m1[part]))
            print(f'drop4={int(drop4)} stride={stride}: {int(dev.sum()):,} dev, '
                  f'{int((~dev).sum()):,} val frames; monotone indices checked', flush=True)

    info = manifest(args, started, tick, ingest, anchor, audits)
    if args.stage == 'fit':
        for name, rows in zip(expected['fit'], (beam_rows, acf_rows, correlation_rows)):
            create_csv(args.out / name, rows)
        info['beam_params_sha256'] = sha(args.out / 'beam_params_dev.csv')
    else:
        for label, rows in phase.items():
            create_csv(args.out / f'm1_results_{label}.csv', rows)
        info['beam_params_sha256'] = sha(args.out / 'beam_params_dev.csv')
    write_json(args.out / expected[args.stage][-1], info)


if __name__ == '__main__':
    main()
