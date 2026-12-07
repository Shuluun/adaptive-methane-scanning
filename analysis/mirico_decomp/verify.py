"""Independent, E0-only MIRICO verification at the basic 121.6-second grid."""

from collections import deque
from datetime import datetime, timezone
import hashlib
import json
from math import fsum, isclose
import os
from pathlib import Path
from statistics import median
import sys
from time import perf_counter

import numpy as np
import scipy
from scipy.io import netcdf_file


NANOSECOND = 1_000_000_000
STEP = 121_600_000_000
WINDOW = 3 * 86_400 * NANOSECOND
UNIX_JULIAN = 2_440_587.5
DEV_START = datetime(2021, 6, 14, tzinfo=timezone.utc)
VAL_START = datetime(2021, 8, 1, tzinfo=timezone.utc)
SEALED = datetime(2021, 8, 21, tzinfo=timezone.utc)
FIELDS = ('TIME_STAMP_DAYS', 'RETRO_ID', 'CH4_CONC_PPM', 'CH4_CONC_ERROR_PPM',
          'WIND_MAG_M_S', 'WIND_DIR_DEG', 'PRESS', 'TEMP')
THREAD_VARS = ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
               'NUMEXPR_NUM_THREADS', 'BLIS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')
OUTPUT = Path('outputs/mirico_decomp_20261206_001')


def julian(moment):
    return UNIX_JULIAN + moment.timestamp() / 86_400


def ingest():
    root = Path('data/raw/stfc_mirico_2021')
    parts = []
    digests = {}
    for month in ('June', 'July', 'August'):
        name = f'{month}_2021_dataset.nc'
        with netcdf_file(root / name, 'r', mmap=True) as dataset:
            time_index = dataset.variables['TIME_STAMP_DAYS'].data
            keep = (time_index >= julian(DEV_START)) & (time_index < julian(SEALED))
            del time_index
            columns = [dataset.variables[field].data[keep].astype(dtype)
                       for field, dtype in zip(FIELDS, ('<f8', '<i2', *(['<f8'] * 6)))]
        approved_size = int(keep.sum())
        checksum = hashlib.sha256()
        for field, array in zip(FIELDS, columns):
            if not np.isfinite(array).all():
                raise ValueError(f'Invalid authorized value in {name} {field}')
            checksum.update(field.encode('ascii') + b'\0' + array.tobytes())
        parts.append(columns)
        digests[name] = {'rows': approved_size, 'approved_input_sha256': checksum.hexdigest()}

    stamp, path, concentration, *other = map(np.concatenate, zip(*parts))
    ordering = np.lexsort((path, stamp))
    stamp, path, concentration = stamp[ordering], path[ordering], concentration[ordering]
    same_key = (stamp[1:] == stamp[:-1]) & (path[1:] == path[:-1])
    for values in (concentration, *(array[ordering] for array in other)):
        if np.any(same_key & (values[1:] != values[:-1])):
            raise ValueError('Exact-time/path duplicate has inconsistent source fields')
    single = np.r_[True, ~same_key]
    stamp, path, concentration = stamp[single], path[single], concentration[single]
    if np.any((path < 0) | (path > 10)) or stamp[-1] >= julian(SEALED):
        raise ValueError('Archive path or row outside scope')
    time_ns = np.rint((stamp - UNIX_JULIAN) * 86_400 * NANOSECOND).astype(np.int64)
    return time_ns, path, concentration, digests


def make_frames(times, paths, concentrations):
    split = int(VAL_START.timestamp()) * NANOSECOND
    stop = int(SEALED.timestamp()) * NANOSECOND
    origin = int(times[0])
    grids = {}
    for moment, path, value in zip(times.tolist(), paths.tolist(), concentrations.tolist()):
        slot = (moment - origin) // STEP
        start = origin + slot * STEP
        if start < split < start + STEP or start + STEP > stop:
            continue
        grids.setdefault(slot, {}).setdefault(path, value)
    return [(slot, origin + slot * STEP >= split, values)
            for slot, values in grids.items() if len(values) >= 9]


def round_robin(frame, pointer):
    chosen = []
    for offset in range(11):
        path = (pointer + offset) % 11
        if path in frame:
            chosen.append(path)
            if len(chosen) == 3:
                return chosen, (path + 1) % 11
    raise ValueError('Insufficient paths for the common measurement budget')


def validate_policy(frames, weights, mode):
    last_read = {}
    last_slot = {}
    last_enhancement = [0.] * 11
    histories = [deque() for _ in range(11)]
    passes = [0.] * 11
    pointer = 0
    warm_count = 0
    scores = []
    for slot, is_validation, frame in frames:
        initializing = len(last_read) < 11
        if initializing or mode == 'RR':
            chosen, pointer = round_robin(frame, pointer)
        elif mode == 'WFIX':
            chosen = sorted(frame, key=lambda path: (passes[path], path))[:3]
            for path in chosen:
                passes[path] += 1. / weights[path]
        else:
            focus = min(frame, key=lambda path: (-last_enhancement[path], path))
            aged = sorted((path for path in frame if path != focus), key=lambda path: (last_slot[path], path))
            chosen = [focus, *aged[:2]]

        if initializing:
            if is_validation:
                raise ValueError('Shared initialization entered validation')
            warm_count += 1
        elif is_validation:
            mse = fsum((value - last_read[path]) ** 2 for path, value in frame.items()
                       if path not in chosen) / len(frame)
            scores.append(mse)

        for path in chosen:
            reading = frame[path]
            if mode == 'MIX':
                history = histories[path]
                age_limit = slot * STEP - WINDOW
                while history and history[0][0] * STEP < age_limit:
                    history.popleft()
                last_enhancement[path] = reading - median(value for _, value in history) if history else 0.
                history.append((slot, reading))
            last_read[path] = reading
            last_slot[path] = slot
    return (fsum(scores) / len(scores), len(scores), warm_count)


def main():
    started = perf_counter()
    env = {name: os.environ.get(name) for name in THREAD_VARS}
    if set(env.values()) != {'1'}:
        raise RuntimeError(f'All numerical thread limits must equal 1: {env}')
    times, paths, concentrations, digests = ingest()
    is_dev = times < int(VAL_START.timestamp()) * NANOSECOND
    weights = [float(np.std(np.diff(concentrations[is_dev & (paths == path)]), ddof=1))
               for path in range(11)]
    frames = make_frames(times, paths, concentrations)
    results = {mode: validate_policy(frames, weights, mode) for mode in ('RR', 'WFIX', 'MIX')}

    # Read primary pipeline targets only after calculating all independent scores.
    manifest_path = OUTPUT / 'RUN_MANIFEST.json'
    manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
    targets = manifest['verification_only_val_m1_ppm2_full_path_121p6_s']
    expected_grid_count = 13_868
    cutoff_format = '%Y-%m-%dT%H:%M:%S.%fZ'
    latest = datetime.fromtimestamp(times[-1] / NANOSECOND, tz=timezone.utc).strftime(cutoff_format)
    parts = [
        'Independent MIRICO full-path E0 validation verification, k=3 and 121.6 s',
        'Exploratory evidence; validation segment previously inspected.',
        'Method: NumPy lexicographic source-row deduplication, dictionary frame construction,',
        'Python sort and streaming-history policies, math.fsum frame aggregation.',
        'No imports of production replay or summary; main targets accessed after recomputation.',
        'Train on June 14 through July 31 and score August 1 through August 20 (UTC).',
        'Memory-mapped June-August; all non-time variables selected through the pre-August 21 mask.',
        'September never opened; no sealed concentration or other non-time data materialized.',
        f'Latest approved observation (microsecond display): {latest}',
        f'Exact-dedup approved rows: {len(times)}',
        'Input digests: authorized rows in archive order, ASCII column names plus NUL and little-endian bytes.',
        json.dumps(digests, sort_keys=True),
        'Checks use expected n=13,868 and M1 tolerance abs=1e-12, rel=1e-10 ppm^2.',
        'policy  independent M1 (ppm^2)  main M1 (ppm^2)  signed diff (ppm^2)  grids  warmup  result',
    ]
    passed = (digests == manifest['ingest']['months']
              and len(times) == manifest['ingest']['rows_after_exact_dedup'])
    parts.append(f'Main/independent authorized input checksums and deduplicated row count: {"PASS" if passed else "FAIL"}')
    for mode, (score, n_frames, warm_count) in results.items():
        target = targets[mode]
        matches = n_frames == expected_grid_count and warm_count == 4
        matches = matches and isclose(score, target, abs_tol=1e-12, rel_tol=1e-10)
        passed &= matches
        parts.append(f'{mode:6} {score:.15g}  {target:.15g}  {score-target:+.3g}  '
                     f'{n_frames}  {warm_count}  {"PASS" if matches else "FAIL"}')
    parts += [
        f'Python={sys.version.split()[0]}, NumPy={np.__version__}, SciPy={scipy.__version__}',
        f'Threads={json.dumps(env, sort_keys=True)}',
        f'Command={sys.executable} -B {sys.argv[0]}',
        f'Source SHA-256={hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}',
        f'Main comparison manifest SHA-256={hashlib.sha256(manifest_path.read_bytes()).hexdigest()}',
        f'Elapsed seconds={perf_counter() - started:.3f}',
        f'Overall {"PASS" if passed else "FAIL"}',
    ]
    report = '\n'.join(parts) + '\n'
    with (OUTPUT / 'VERIFICATION_LOG.txt').open('x', encoding='utf-8') as file:
        file.write(report)
    print(report, end='')
    if not passed:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
