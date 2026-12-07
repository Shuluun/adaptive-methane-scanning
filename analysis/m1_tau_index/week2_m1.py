"""Frozen MIRICO Week 2 replay with synthetic and development-only preflights."""

import argparse
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import sys
from time import perf_counter

import numpy as np
import pandas as pd
import scipy
from scipy.io import netcdf_file

from cap_dev import CAP, contrasts, guard, replay, test as test_deadlines
from mirico_m1 import (
    AgeModel, BUDGET, DAY_NS, FIELDS, GRID_NS, NS, POLICIES, SEED, STRIDES,
    bootstrap_daily_m1, rr_select, sha, utc_label, write_json,
)
from week2_verify import verify

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'outputs/m1_week2_20261206_001'
RAW = ROOT / 'data/raw/stfc_mirico_2021'
PARAMS = ROOT / 'outputs/m1_tau_index_20261206_001/beam_params_dev.csv'
CAP_RUN = ROOT / 'outputs/m1_tau_cap_20261206_001'
FORMAL = OUT / 'PROTOCOL_M1_W2.md'
SCHEMA = OUT / 'OUTPUT_SCHEMA.json'
LOCK = OUT / 'FREEZE.json'
THREADED_LIBS = ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')
RELEASE = '放行封存'


@dataclass(frozen=True)
class Window:
    start: pd.Timestamp
    stop: pd.Timestamp
    files: tuple


WINDOWS = {
    'synthetic': Window(pd.Timestamp('2000-01-01T00:00:30'), pd.Timestamp('2000-01-03T00:00:30'),
                        ('fixture.nc',)),
    'development': Window(pd.Timestamp('2021-06-14'), pd.Timestamp('2021-08-01'),
                          ('June_2021_dataset.nc', 'July_2021_dataset.nc')),
    'sealed': Window(pd.Timestamp('2021-08-21'), pd.Timestamp('2021-09-12'),
                     ('August_2021_dataset.nc', 'September_2021_dataset.nc')),
}
SCOPE = {'synthetic': 'synthetic test fixture only', 'development': 'exploratory development only',
         'sealed': 'first run under frozen Week 2 protocol; historical exposure not audited'}
FIXTURE_ANCHOR = pd.Timestamp('2000-01-01').value


def load_json(path):
    return json.loads(path.read_text(encoding='utf-8'))


def now_utc():
    return datetime.now(timezone.utc).isoformat()


def environment():
    return dict(python=platform.python_version(), numpy=np.__version__,
                pandas=pd.__version__, scipy=scipy.__version__)


def verify_threads():
    threads = {k: os.environ.get(k) for k in THREADED_LIBS}
    if any(v != '1' for v in threads.values()):
        raise ValueError('Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1 before starting')
    return threads


def file_index():
    contract = load_json(SCHEMA)
    sources = [Path(__file__), Path(__file__).with_name('week2_verify.py'),
               Path(__file__).with_name('cap_dev.py'), Path(__file__).with_name('mirico_m1.py'),
               Path(__file__).with_name('ou_age.py'),
               ROOT / 'analysis/mirico_decomp/summarize.py', FORMAL, SCHEMA, PARAMS]
    sources.extend(OUT / 'templates' / name for name in contract['formats'])
    return {p.relative_to(ROOT).as_posix(): sha(p) for p in sources}


def source_file(path):
    for p in (path, *path.parents):
        if p == ROOT:
            break
        if p.is_symlink() or p.is_junction():
            raise ValueError(f'Symbolic link or junction is outside the allowed file route: {p.name}')
    return path


def clean_rows(blocks):
    keys = list(FIELDS[:2])
    table = pd.concat(blocks, ignore_index=True).drop_duplicates()
    if table.duplicated(keys).any() or not table.RETRO_ID.between(0, 10).all():
        raise ValueError('Conflicting timestamp/path duplicates or unexpected RETRO_ID')
    table = table.sort_values(keys, ignore_index=True)
    table['utc_ns'] = pd.to_datetime(table.TIME_STAMP_DAYS, origin='julian', unit='D').array.as_unit('ns').asi8
    return table


def read_rows(root, window, accessed=None):
    blocks, metadata = [], {}
    for name in window.files:
        digest = hashlib.sha256()
        with netcdf_file(source_file(root / name), 'r', mmap=True) as archive:
            if accessed is not None:
                accessed.append(name)
            time_key = archive.variables[FIELDS[0]].data
            authorized = ((time_key >= window.start.to_julian_date()) &
                          (time_key < window.stop.to_julian_date()))
            del time_key
            fields = {}
            for field in FIELDS:
                dtype = '<i2' if field == 'RETRO_ID' else '<f8'
                values = np.array(archive.variables[field].data[authorized], dtype=dtype)
                if not np.isfinite(values).all():
                    raise ValueError(f'Nonfinite allowed value in {name}/{field}')
                fields[field] = values
                digest.update(field.encode('ascii') + b'\0' + values.tobytes())
        metadata[name] = dict(approved_input_sha256=digest.hexdigest(),
                              rows=int(authorized.sum()))
        blocks.append(pd.DataFrame(fields))
    rows = clean_rows(blocks)
    if rows.empty or rows.utc_ns.min() < window.start.value or rows.utc_ns.max() >= window.stop.value:
        raise ValueError('Empty window or an out-of-scope UTC row')
    return rows, metadata


def grids(rows, window, anchor, paths):
    available = rows.loc[rows.RETRO_ID.isin(paths)].copy()
    available['slot'] = (available.utc_ns - anchor) // GRID_NS
    left = anchor + available.slot * GRID_NS
    complete = available.loc[(left >= window.start.value) & (left + GRID_NS <= window.stop.value)]
    table = (complete.drop_duplicates(['slot', 'RETRO_ID'])
             .pivot(index='slot', columns='RETRO_ID', values='CH4_CONC_PPM')
             .reindex(columns=paths))
    truth = table.to_numpy(dtype=np.float64)
    eligible = np.isfinite(truth).sum(axis=1) >= len(paths) - 2
    return table.index.to_numpy(dtype=np.int64)[eligible], truth[eligible]


def warmup(truth):
    seen = np.zeros(truth.shape[1], dtype=bool)
    pointer = 0
    for j, frame in enumerate(truth):
        present = np.isfinite(frame)
        chosen, pointer = rr_select(present, pointer, BUDGET)
        if len(np.unique(chosen)) != BUDGET or not present[chosen].all():
            raise AssertionError('Warmup did not visit three distinct available paths')
        seen[chosen] = True
        if seen.all():
            if j + 1 >= len(truth):
                raise ValueError('Warming used every available frame')
            return j + 1
    raise ValueError('Warmup never observed every path')


def validate_comparative_support(means, draws):
    baselines = [POLICIES.index(p) + offset for p in ('WFIX', 'W-greedy')
                 for offset in (0, len(POLICIES))]
    if not np.isfinite(draws).all() or (draws[:, baselines] <= 0).any() or (means[baselines] <= 0).any():
        raise ValueError('Comparative M1 baseline is undefined or zero')


def primary_finding(point, low, high):
    if high < 0:
        return 'worse'
    if low <= 0:
        return 'unresolved'
    return 'improved' if point >= 5 else 'small_positive'


def analyze(rows, window, mode, anchor, params):
    policy_rows, pair_rows, coverage, primary = [], [], [], []
    settings = []
    for drop4 in (0, 1):
        path_params = params.loc[params.drop_retro4.eq(drop4)]
        paths = path_params.retro_id.to_numpy()
        expected = np.array([i for i in range(11) if not drop4 or i != 4])
        np.testing.assert_array_equal(paths, expected)
        weights = path_params.wfix_weight_ppm.to_numpy()
        variance = path_params.sigma2_ppm2.to_numpy()
        tau = path_params.tau_model_s.to_numpy()
        all_slots, all_truth = grids(rows, window, anchor, paths)
        for stride in STRIDES:
            eligible = all_slots % stride == 0
            slots, truth = all_slots[eligible], all_truth[eligible]
            n_warm = warmup(truth)
            horizon = (((window.stop.value - anchor) // GRID_NS - 1) // stride) * stride
            scored_slots = slots[n_warm:]
            scored_utc = anchor + scored_slots * GRID_NS
            frame_hash = hashlib.sha256(scored_utc.astype('<i8', copy=False).tobytes()).hexdigest()
            base = dict(drop_retro4=drop4, stride=stride, period_s=stride * GRID_NS / NS,
                        common_cap_ticks=CAP, common_cap_s=CAP * stride * GRID_NS / NS,
                        scored_frames=len(scored_slots), day_blocks=len(np.unique(scored_utc // DAY_NS)),
                        scope=SCOPE[mode])
            model = AgeModel.initialize(variance, tau, stride)
            if base['day_blocks'] < 2:
                raise ValueError('Paired date-block comparison requires at least two scored UTC days')
            arms = [replay(p, slots, truth, weights, variance, model, n_warm, horizon, bool(c))
                    for c in (0, 1) for p in POLICIES]
            matrix = np.column_stack([arm[0] for arm in arms])
            draws = bootstrap_daily_m1(matrix, scored_utc, seed=SEED)
            means = matrix.mean(axis=0)
            validate_comparative_support(means, draws)
            comparisons = contrasts(matrix, draws, base)
            pair_rows.extend(comparisons)
            for capped in (0, 1):
                offset = capped * len(POLICIES)
                order = sorted(POLICIES[:-1], key=lambda p: (means[offset + POLICIES.index(p)], p))
                for j, policy in enumerate(POLICIES):
                    col = offset + j
                    _, selection, stats, counts, longest, tails = arms[col]
                    if (selection.shape[0] != len(scored_slots) or
                            stats['completed_revisits'] != BUDGET * len(scored_slots)):
                        raise AssertionError('Scoring budget or common frame pairing failed')
                    low, high = np.percentile(draws[:, col], [2.5, 97.5])
                    prefix = dict(**base, capped=capped, policy=policy)
                    policy_rows.append(dict(
                        **prefix, m1_ppm2=means[col],
                        deployable_rank=order.index(policy) + 1 if policy != 'ORACLE' else None,
                        m1_ci_low=low, m1_ci_high=high, **stats))
                    for ray, tally, gap, tail in zip(paths, counts.T, longest, tails):
                        coverage.append(dict(
                            **prefix, retro_id=int(ray), skipped_frame_deadlines=tally[0],
                            absent_path_deadlines=tally[1], budget_deadlines=tally[2],
                            late_completed_visits=tally[3], completed_revisits=tally[4],
                            longest_completed_ticks=gap, censored_tail_ticks=tail))
            settings.append(dict(**base, warmup_frames=n_warm, warmup_visits=BUDGET * n_warm,
                                 scoring_visits_per_arm=BUDGET * len(scored_slots),
                                 first_scored_utc=utc_label(int(scored_utc[0])),
                                 last_scored_utc=utc_label(int(scored_utc[-1])),
                                 scored_frame_sha256=frame_hash))
            if drop4 == 0 and stride == 1:
                for row in comparisons:
                    role = 'primary' if row['baseline'] == 'WFIX' else 'key'
                    primary.append(dict(**row, comparison_role=role,
                                        finding=primary_finding(row['capped_pct'], row['capped_pct_lo'],
                                                                row['capped_pct_hi'])))
                reference = {(c, p): means[c * len(POLICIES) + j] for c in (0, 1)
                             for j, p in enumerate(POLICIES)}
                independent = verify(rows, anchor, window.start.value, window.stop.value,
                                     path_params, scored_slots, reference)
            print(f'{mode} drop4={drop4} stride={stride}: warmup={n_warm}, '
                  f'scored={len(scored_slots):,}, 3 valid visits/arm/frame', flush=True)
    table = {'primary.csv': primary, 'policy_m1.csv': policy_rows, 'contrasts.csv': pair_rows,
             'coverage_by_beam.csv': coverage, 'independent_verification.csv': independent}
    return table, settings


def expected_header(specification):
    return [field for field, _ in specification['columns']]


def check_templates(schema):
    for name, spec in schema['formats'].items():
        with (OUT / 'templates' / name).open(encoding='utf-8', newline='') as handle:
            if list(csv.reader(handle)) != [expected_header(spec)]:
                raise ValueError(f'Output template/header mismatch: {name}')


def parse_value(value, kind):
    if kind == 'int?' and value == '':
        return None
    if kind.startswith('int'):
        return int(value)
    if kind == 'float':
        result = float(value)
        if not math.isfinite(result):
            raise ValueError('Nonfinite exported value')
        return result
    if not value:
        raise ValueError('Unexpected empty text in output')
    return value


def verify_output(directory, schema):
    for name, spec in schema['formats'].items():
        with (directory / name).open(encoding='utf-8', newline='') as handle:
            reader = csv.DictReader(handle)
            if reader.fieldnames != expected_header(spec):
                raise AssertionError(f'Unexpected column sequence for {name}')
            rows = [{c: parse_value(row[c], t) for c, t in spec['columns']} for row in reader]
        keys = {tuple(row[c] for c in spec['key']) for row in rows}
        if len(rows) != spec['rows'] or len(keys) != spec['rows']:
            raise AssertionError(f'Unexpected cardinality or duplicate keys for {name}')
        if name == 'policy_m1.csv':
            assert all((r['deployable_rank'] is None) == (r['policy'] == 'ORACLE') for r in rows)
        if name == 'primary.csv':
            assert all(r['drop_retro4'] == 0 and r['stride'] == 1 for r in rows)
            assert [(r['comparison_role'], r['baseline']) for r in rows] == [('primary', 'WFIX'), ('key', 'W-greedy')]
        if name == 'independent_verification.csv':
            assert all(r['passed'] == 1 for r in rows)
    return {name: sha(directory / name) for name in schema['formats']}


def emit(directory, tables, schema):
    for name, spec in schema['formats'].items():
        with (directory / name).open('x', encoding='utf-8', newline='') as handle:
            writer = csv.DictWriter(handle, expected_header(spec), lineterminator='\n')
            writer.writeheader()
            writer.writerows(tables[name])
    return verify_output(directory, schema)


def check_development(directory, metadata):
    old = load_json(CAP_RUN / 'RUN_MANIFEST.json')
    if old['input_rows'] != metadata:
        raise AssertionError('The authorized development input hashes changed')
    for current, previous in [('policy_m1.csv', 'cap_policy_dev.csv'),
                              ('contrasts.csv', 'cap_pair_dev.csv'),
                              ('coverage_by_beam.csv', 'cap_coverage_by_beam_dev.csv')]:
        a = pd.read_csv(directory / current, float_precision='round_trip')
        b = pd.read_csv(CAP_RUN / previous, float_precision='round_trip')
        pd.testing.assert_frame_equal(a, b, check_dtype=False, check_exact=True)
    print('PASS all 128 policies, 16 paired contrasts and 1,344 coverage rows match the prior development run')


def run(mode, target, source, anchor=None, accessed=None):
    tick = perf_counter()
    window = WINDOWS[mode]
    template = load_json(SCHEMA)
    check_templates(template)
    rows, metadata = read_rows(source, window, accessed)
    if anchor is None:
        anchor = int(rows.utc_ns.min())
    params = pd.read_csv(PARAMS, float_precision='round_trip')
    tables, settings = analyze(rows, window, mode, anchor, params)
    files = emit(target, tables, template)
    if mode == 'development':
        check_development(target, metadata)
    manifest = dict(
        mode=mode, start_utc=utc_label(window.start.value), stop_exclusive_utc=utc_label(window.stop.value),
        first_admitted_utc=utc_label(int(rows.utc_ns.min())), last_admitted_utc=utc_label(int(rows.utc_ns.max())),
        unique_rows=len(rows), input_rows=metadata, anchor_ns=anchor, anchor_utc=utc_label(anchor),
        scope=SCOPE[mode], budget=BUDGET, bootstrap_seed=SEED, bootstrap_draws=1_000, common_cap_ticks=CAP,
        command=[sys.executable, '-B', *sys.argv], environment=environment(), threads=verify_threads(),
        settings=settings, locked_files=file_index(), output_sha256=files,
        primary_joint_improvement=all(r['finding'] == 'improved' for r in tables['primary.csv']),
        elapsed_s=round(perf_counter() - tick, 4))
    assert set(manifest) == set(template['run_manifest']['required_keys'])
    write_json(target / 'RUN_MANIFEST.json', manifest)
    print(f'PASS output schema, six independent M1 checks; mode={mode}; rows={len(rows):,}; '
          f'last={manifest["last_admitted_utc"]}; anchor_ns={anchor}', flush=True)


def fixture(directory):
    rng = np.random.default_rng(SEED)
    window = WINDOWS['synthetic']
    t, beam, val = [], [], []
    for slot in range(1422):
        if 180 <= slot < 271:
            continue
        for ray in range(11):
            if (400 <= slot < 479 and ray == 4) or (600 <= slot < 612 and ray < 3):
                continue
            t.append(FIXTURE_ANCHOR + slot * GRID_NS + (ray + 2) * NS)
            beam.append(ray)
            val.append(2 + .1 * ray + .3 * np.sin(.074 * (slot - ray)) + rng.normal(0., .1))
    # Row sentinels test payload authorization, partial cells, duplicates and order.
    t.extend([window.start.value - NS, window.start.value + NS, window.stop.value - NS,
              window.stop.value + NS, t[300], t[300] + 31 * NS])
    beam.extend([0, 10, 0, 0, beam[300], beam[300]])
    val.extend([9000., 99., 98., 9001., val[300], 97.])
    permutation = rng.permutation(len(t))
    timestamp = (np.asarray(t, dtype=np.int64) / (86_400 * NS) + 2_440_587.5)[permutation]
    with netcdf_file(directory / 'fixture.nc', 'w') as ds:
        ds.createDimension('row', len(t))
        ds.createVariable('TIME_STAMP_DAYS', 'd', ('row',))[:] = timestamp
        ds.createVariable('RETRO_ID', 'h', ('row',))[:] = np.asarray(beam)[permutation]
        ds.createVariable('CH4_CONC_PPM', 'd', ('row',))[:] = np.asarray(val)[permutation]
        for field in FIELDS[3:]:
            ds.createVariable(field, 'd', ('row',))[:] = np.full(len(t), 1.)


def expect_failure(function, reason, exception=ValueError):
    try:
        function()
    except exception:
        return
    raise AssertionError(f'Expected rejection: {reason}')


def test_fixture(directory):
    test_deadlines()
    selected, trouble = guard(np.arange(11), np.r_[np.ones(5, dtype=int), np.full(6, 7)])
    assert selected.tolist() == [5, 6, 7] and not trouble
    window = WINDOWS['synthetic']
    rows, metadata = read_rows(directory, window)
    assert rows.CH4_CONC_PPM.max() == 99 and len(rows) == metadata['fixture.nc']['rows'] - 1
    slot, matrix = grids(rows, window, FIXTURE_ANCHOR, np.arange(11))
    assert slot[0] > 0 and FIXTURE_ANCHOR + (slot[-1] + 1) * GRID_NS <= window.stop.value
    assert np.nanmax(matrix) < 97
    part = rows.iloc[:1].copy()
    changed = part.copy()
    changed['CH4_CONC_PPM'] += 1
    expect_failure(lambda: clean_rows([part, changed]), 'conflicting duplicate')
    samples = bootstrap_daily_m1(np.array([[1., 2.], [4., 8.], [5., 10.]]),
                                 np.array([0, DAY_NS, DAY_NS + GRID_NS]), seed=SEED)
    assert np.array_equal(samples[:, 1], 2 * samples[:, 0])
    assert set(np.round(samples[:, 0], 8)) == {1., round(10 / 3, 8), 4.5}
    expect_failure(lambda: validate_comparative_support(np.zeros(16), np.ones((3, 16))), 'zero baseline')
    expect_failure(lambda: require_release(None, None, None), 'missing release')
    expect_failure(lambda: require_release('wait for release', 'fixture', '0' * 64), 'wrong release')
    expect_failure(lambda: verify_digest(directory / 'fixture.nc', '0' * 64), 'modified digest')
    test_target = directory / 'attempt_fixture'
    start_attempt(test_target, 'fixture only', '0' * 64, mode='synthetic')
    expect_failure(lambda: start_attempt(test_target, 'fixture only', '0' * 64, mode='synthetic'), 'duplicate attempt',
                   exception=FileExistsError)
    print('PASS row/complete-grid bounds, duplicates, predeadline capacity, paired weighting, '
          'zero-denominator and release/hash/one-attempt gates')


def require_release(auth, reference, expected):
    if auth != RELEASE or not reference or not reference.strip():
        raise ValueError('Formal replay requires actual user release and its conversation reference')
    if not expected or len(expected) != 64 or any(c not in '0123456789abcdef' for c in expected):
        raise ValueError('Supply the independently recorded lowercase SHA-256 of FREEZE.json')


def verify_digest(path, expected):
    if sha(path) != expected:
        raise ValueError(f'Frozen SHA-256 mismatch: {path.name}')


def start_attempt(target, reference, digest, mode='sealed'):
    target.mkdir(exist_ok=False)
    window = WINDOWS[mode]
    write_json(target / 'ATTEMPT.json', dict(
        mode=mode, state='started', authorization_reference=reference,
        authorization_text=RELEASE if mode == 'sealed' else None,
        checked_at_utc=now_utc(), freeze_sha256=digest, start_utc=utc_label(window.start.value),
        stop_exclusive_utc=utc_label(window.stop.value), authorized_filenames=list(window.files)))


def start_sealed(args):
    require_release(args.authorization, args.authorization_ref, args.expected_freeze_sha256)
    verify_digest(LOCK, args.expected_freeze_sha256)
    frozen = load_json(LOCK)
    expected_window = [utc_label(WINDOWS['sealed'].start.value), utc_label(WINDOWS['sealed'].stop.value)]
    if (frozen['sealed_window_utc'] != expected_window or
            tuple(frozen['sealed_files']) != WINDOWS['sealed'].files or frozen['environment'] != environment()):
        raise ValueError('Frozen window or package environment differs')
    if frozen['locked_files'] != file_index():
        raise ValueError('A frozen dependency, parameter table, protocol or output template changed')
    check_templates(load_json(SCHEMA))
    target = OUT / 'sealed'
    start_attempt(target, args.authorization_ref, args.expected_freeze_sha256)
    accessed = []
    try:
        run('sealed', target, RAW, frozen['development_anchor_ns'], accessed)
        write_json(target / 'COMPLETE.json', dict(state='complete', finished_at_utc=now_utc(),
                                                 run_manifest_sha256=sha(target / 'RUN_MANIFEST.json')))
    except (Exception, KeyboardInterrupt) as error:
        write_json(target / 'FAILURE.json', dict(state='failed', stopped_at_utc=now_utc(),
                                                failure=str(error), error_type=type(error).__name__,
                                                opened_filenames=accessed, automatic_retry=False))
        raise


def freeze():
    if LOCK.exists() or (OUT / 'SHA256SUMS.txt').exists() or (OUT / 'sealed').exists():
        raise FileExistsError('There is already a freeze index or a formal attempt')
    template = load_json(SCHEMA)
    check_templates(template)
    locked = file_index()
    preflight = {}
    for mode in ('synthetic', 'development'):
        target = OUT / mode
        manifest = target / 'RUN_MANIFEST.json'
        record = load_json(manifest)
        if record['mode'] != mode or record['locked_files'] != locked or record['environment'] != environment():
            raise ValueError(f'{mode} did not verify the files and environment being frozen')
        if record['output_sha256'] != verify_output(target, template):
            raise ValueError(f'{mode} artifacts changed after preflight')
        if tuple(record['input_rows']) != WINDOWS[mode].files:
            raise ValueError(f'Unexpected preflight input scope in {mode}')
        preflight[manifest.relative_to(ROOT).as_posix()] = sha(manifest)
    dev = load_json(OUT / 'development' / 'RUN_MANIFEST.json')
    lock = dict(
        status='frozen; awaiting explicit user authorization; sealed not run', frozen_at_utc=now_utc(),
        sealed_window_utc=[utc_label(WINDOWS['sealed'].start.value), utc_label(WINDOWS['sealed'].stop.value)],
        sealed_files=list(WINDOWS['sealed'].files), development_anchor_ns=dev['anchor_ns'],
        development_anchor_utc=dev['anchor_utc'], environment=environment(), threads=verify_threads(),
        parameters=dict(k=BUDGET, estimator='E0', common_cap_ticks=CAP, strides=list(STRIDES),
                        bootstrap_seed=SEED, bootstrap_draws=1_000),
        locked_files=locked, preflight_manifests=preflight, formal_release_required=RELEASE)
    write_json(LOCK, lock)
    digest = sha(LOCK)
    listed = {**locked, **preflight, LOCK.relative_to(ROOT).as_posix(): digest}
    with (OUT / 'SHA256SUMS.txt').open('x', encoding='utf-8', newline='\n') as sums:
        sums.writelines(f'{value}  {path}\n' for path, value in sorted(listed.items()))
    print(f'PASS frozen index; FREEZE.json SHA-256={digest}; entries={len(listed)}; sealed not run')


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode', choices=('synthetic', 'development', 'freeze', 'sealed'))
    cli.add_argument('--authorization')
    cli.add_argument('--authorization-ref')
    cli.add_argument('--expected-freeze-sha256')
    args = cli.parse_args()
    verify_threads()
    if args.mode == 'sealed':
        start_sealed(args)
        return
    if any((args.authorization, args.authorization_ref, args.expected_freeze_sha256)):
        cli.error('Authorization arguments are only applicable to a formally released run')
    if args.mode == 'freeze':
        freeze()
        return
    target = OUT / args.mode
    target.mkdir(exist_ok=False)
    if args.mode == 'synthetic':
        fixture(target)
        test_fixture(target)
        run(args.mode, target, target, FIXTURE_ANCHOR)
    else:
        run(args.mode, target, RAW)


if __name__ == '__main__':
    main()
