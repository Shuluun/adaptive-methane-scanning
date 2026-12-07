"""Independently reproduce the MIRICO validation M1 for RR and MIX, k=3 E0."""

import argparse
from collections import deque
import csv
from datetime import datetime, timezone
import hashlib
import math
import os
from pathlib import Path
import platform
from statistics import median
import sys


for thread_env in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS',
                   'BLIS_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[thread_env] = '1'

import numpy as np
import pandas as pd
import scipy
from scipy.io import netcdf_file


ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / 'data' / 'raw' / 'stfc_mirico_2021'
OUTPUT = ROOT / 'outputs' / 'mirico_replay_20261206_001'
ARCHIVES = tuple(f'{name}_2021_dataset.nc' for name in ('June', 'July', 'August'))
FIELDS = (
    'TIME_STAMP_DAYS', 'RETRO_ID', 'CH4_CONC_PPM', 'CH4_CONC_ERROR_PPM',
    'WIND_MAG_M_S', 'WIND_DIR_DEG', 'PRESS', 'TEMP',
)
FRAME_NS = 121_600_000_000
DAY_NS = 86_400_000_000_000
THREE_DAYS_NS = 259_200_000_000_000
VAL_START = np.datetime64('2021-08-01T00:00:00', 'ns').astype('int64')
VAL_STOP = np.datetime64('2021-08-21T00:00:00', 'ns').astype('int64')
STOP_JD = 2440587.5 + VAL_STOP / DAY_NS
BEAMS = tuple(range(11))
BUDGET = 3


def archive_grid():
    """Select one record per frame/path, reading the August tail's time mask only."""
    pieces = []
    for filename in ARCHIVES:
        with netcdf_file(RAW / filename, mmap=True, maskandscale=False) as archive:
            use_row = archive.variables[FIELDS[0]].data < STOP_JD
            pieces.append(np.column_stack([archive.variables[key].data[use_row] for key in FIELDS]))
    records = np.concatenate(pieces)
    sorted_records = records[np.lexsort((records[:, 1], records[:, 0]))]
    same_keys = np.all(sorted_records[1:, :2] == sorted_records[:-1, :2], axis=1)
    if np.any(sorted_records[1:][same_keys] != sorted_records[:-1][same_keys]):
        raise ValueError('same Julian timestamp and beam with conflicting archive fields')
    distinct = sorted_records[np.r_[True, ~same_keys]]
    time = pd.to_datetime(distinct[:, 0], unit='D', origin='julian').as_unit('ns').asi8
    if not np.all(time < VAL_STOP):
        raise AssertionError('record found on or after the validation cutoff')
    frame_count = (VAL_STOP - time[0]) // FRAME_NS
    round_id = (time - time[0]) // FRAME_NS
    path = distinct[:, 1].astype(np.int64)
    key = round_id * len(BEAMS) + path
    first = np.sort(np.unique(key, return_index=True)[1])
    in_complete_frame = round_id[first] < frame_count
    first = first[in_complete_frame]
    matrix = np.full((frame_count, len(BEAMS)), np.nan)
    matrix[round_id[first], path[first]] = distinct[first, 2]
    frame_start = time[0] + np.arange(frame_count) * FRAME_NS
    crossing = (frame_start < VAL_START) & (frame_start + FRAME_NS > VAL_START)
    matrix[crossing] = np.nan
    return matrix, frame_start


class Recheck:
    """Scalar replay with explicit E0 records and windowed MIX scores."""

    def __init__(self, strategy):
        self.strategy = strategy
        self.rotation = 0
        self.last_frame = {}
        self.last_value = {}
        self.residual = {}
        self.windows = {path: deque() for path in BEAMS}

    def rotate(self, candidates):
        chosen = []
        for _ in BEAMS:
            path = self.rotation
            self.rotation = (self.rotation + 1) % len(BEAMS)
            if path in candidates:
                chosen.append(path)
                if len(chosen) == BUDGET:
                    break
        return chosen

    def pick(self, candidates, warmed):
        if not warmed or self.strategy == 'RR':
            return self.rotate(candidates)
        concentrated = sorted(candidates, key=lambda path: (-self.residual[path], path))[:BUDGET // 2]
        remaining = candidates.difference(concentrated)
        neglected = sorted(remaining, key=lambda path: (self.last_frame[path], path))
        return concentrated + neglected[:BUDGET - len(concentrated)]

    def deliver(self, frame, path, value):
        if self.strategy == 'MIX':
            history = self.windows[path]
            while history and (frame - history[0][0]) * FRAME_NS > THREE_DAYS_NS:
                history.popleft()
            self.residual[path] = value - median(sample for _, sample in history) if history else 0.0
            history.append((frame, value))
        self.last_frame[path] = frame
        self.last_value[path] = value


def validation_m1(matrix, frame_start, strategy):
    checker = Recheck(strategy)
    scores = []
    for index, row in enumerate(matrix):
        candidates = set(np.flatnonzero(np.isfinite(row)).tolist())
        if len(candidates) < 9:
            continue
        warmed = len(checker.last_frame) == len(BEAMS)
        selected = checker.pick(candidates, warmed)
        if len(selected) != BUDGET or len(set(selected)) != BUDGET:
            raise AssertionError('verification decision violated its budget')
        if warmed and frame_start[index] >= VAL_START:
            unmeasured = candidates.difference(selected)
            score = math.fsum((float(row[path]) - checker.last_value[path]) ** 2 for path in unmeasured)
            scores.append(score / len(candidates))
        for path in selected:
            checker.deliver(index, path, float(row[path]))
    if not scores:
        raise AssertionError('no scored validation frames')
    return len(scores), math.fsum(scores) / len(scores)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=OUTPUT / 'results_val.csv')
    parser.add_argument('--log', type=Path, default=OUTPUT / 'VERIFICATION_LOG.txt')
    options = parser.parse_args()
    with options.results.open(encoding='utf-8-sig', newline='') as handle:
        reference = {
            row['strategy']: row for row in csv.DictReader(handle)
            if row['k'] == str(BUDGET) and row['estimator'] == 'E0' and row['strategy'] in ('RR', 'MIX')
        }
    if set(reference) != {'RR', 'MIX'}:
        raise ValueError('validation CSV lacks an RR or MIX row for k=3 and E0')
    matrix, frame_start = archive_grid()
    lines = [
        'MIRICO independent validation M1 check (exploratory; k=3, E0)',
        f'UTC date {datetime.now(timezone.utc).isoformat(timespec="seconds")}',
        f'Command {sys.executable} -B analysis/mirico_replay/verify_primary.py',
        f'Python {platform.python_version()} | NumPy {np.__version__} | pandas {pd.__version__} '
        f'| SciPy {scipy.__version__}',
        'Numerical libraries configured for one thread before import.',
        'Source: workspace scripts without root Git metadata. No random operations.',
        'Development 2021-06-14 to 2021-07-31 UTC; validation 2021-08-01 to 2021-08-20 UTC.',
        'Raw files framed independently. Validation cutoff applied before reading non-time fields.',
        'Scoring skips split-straddling bins. RR and MIX carry state across the UTC split.',
        'Expected absolute tolerance: 1e-14 ppm²; relative tolerance: 1e-12.',
    ]
    for path in [*(RAW / name for name in ARCHIVES), options.results, Path(__file__)]:
        with path.open('rb') as handle:
            lines.append(f'SHA-256 {path.name} {hashlib.file_digest(handle, "sha256").hexdigest()}')
    passed = True
    for strategy in ('RR', 'MIX'):
        count, actual = validation_m1(matrix, frame_start, strategy)
        expected_count = int(reference[strategy]['n_frames'])
        expected = float(reference[strategy]['m1_ppm2'])
        matches = count == expected_count and math.isclose(actual, expected, abs_tol=1e-14, rel_tol=1e-12)
        lines.append(
            f'{strategy}: independent M1 {actual:.17g} ppm²; replay M1 {expected:.17g} ppm²; '
            f'absolute difference {abs(actual - expected):.3g} ppm²; frames {count}/{expected_count}; '
            f'{"PASS" if matches else "FAIL"}'
        )
        passed = passed and matches
    lines.append(f'Overall {"PASS" if passed else "FAIL"}')
    options.log.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print('\n'.join(lines[-3:]).replace('ppm²', 'ppm^2'))
    return 0 if passed else 1


if __name__ == '__main__':
    raise SystemExit(main())
