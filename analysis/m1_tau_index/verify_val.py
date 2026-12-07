"""Independent UTC validation replay for RR, WFIX and W-greedy at 121.6 seconds."""

import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
from statistics import stdev
import sys

import numpy as np
import pandas as pd
import scipy
from scipy.io import netcdf_file


GRID = 121_600_000_000
RAYS = tuple(range(11))
BASE = Path('outputs/m1_tau_index_20261206_001')
RAW = Path('data/raw/stfc_mirico_2021')
COLUMNS = ('TIME_STAMP_DAYS', 'RETRO_ID', 'CH4_CONC_PPM', 'CH4_CONC_ERROR_PPM',
           'WIND_MAG_M_S', 'WIND_DIR_DEG', 'PRESS', 'TEMP')
DEV = pd.Timestamp('2021-06-14')
VAL = pd.Timestamp('2021-08-01')
STOP = pd.Timestamp('2021-08-21')
METHODS = ('RR', 'WFIX', 'W-greedy')


def approved_observations():
    """Read discard-only date keys, then load only explicitly allowed payload rows."""
    unique = {}
    counts = {}
    for month in ('June', 'July', 'August'):
        with netcdf_file(RAW / f'{month}_2021_dataset.nc', 'r', mmap=True) as nc:
            times = nc.variables[COLUMNS[0]].data
            admitted = np.flatnonzero(
                ((DEV.to_julian_date() <= times) & (times < VAL.to_julian_date())) |
                ((VAL.to_julian_date() <= times) & (times < STOP.to_julian_date())))
            del times
            digest = hashlib.sha256()
            rows = []
            for name in COLUMNS:
                dtype = '<i2' if name == 'RETRO_ID' else '<f8'
                accepted = np.asarray(nc.variables[name].data[admitted], dtype=dtype)
                digest.update(name.encode('ascii') + b'\0' + accepted.tobytes())
                rows.append(accepted)
            counts[month] = (len(admitted), digest.hexdigest())
        for julian, beam, methane, *metadata in zip(*rows):
            key = (float(julian), int(beam))
            record = (float(methane), *map(float, metadata))
            if unique.setdefault(key, record) != record:
                raise ValueError(f'Conflicting duplicate key {key}')
    ordered = sorted(unique)
    utc = pd.to_datetime([j for j, _ in ordered], origin='julian', unit='D').as_unit('ns').asi8
    if not (DEV.value <= utc[0] <= utc[-1] < STOP.value):
        raise ValueError('Approved UTC boundary check failed')
    return zip(utc, (int(beam) for _, beam in ordered), (unique[key][0] for key in ordered)), counts


def prepare():
    records, counts = approved_observations()
    t, path, value = next(records)
    anchor = int(t)
    raw_dev = [[] for _ in RAYS]
    grid = {}

    def register(t, path, value):
        if t < VAL.value:
            raw_dev[path].append(value)
        slot = (int(t) - anchor) // GRID
        start = anchor + slot * GRID
        if start < VAL.value < start + GRID or start + GRID > STOP.value:
            return
        grid.setdefault(slot, {}).setdefault(path, value)

    register(t, path, value)
    for t, path, value in records:
        register(t, path, value)
    weights = [stdev(y - x for x, y in zip(vals, vals[1:])) for vals in raw_dev]
    return anchor, int(t), grid, weights, counts


def verify():
    anchor, latest, frames, weights, counts = prepare()
    reference = json.loads((BASE / 'REPLAY_MANIFEST.json').read_text(encoding='utf-8'))
    for month, (rows, digest) in counts.items():
        expected = reference['ingest']['months'][f'{month}_2021_dataset.nc']
        assert expected['rows'] == rows and expected['approved_input_sha256'] == digest, month
        print(f'PASS approved {month} input rows={rows}, sha256={digest}')
    with (BASE / 'beam_params_dev.csv').open(encoding='utf-8', newline='') as handle:
        params = {int(row['retro_id']): (float(row['sigma2_ppm2']), float(row['tau_model_s']))
                  for row in csv.DictReader(handle) if row['drop_retro4'] == '0'}
    with (BASE / 'm1_results_val.csv').open(encoding='utf-8', newline='') as handle:
        expected = {row['policy']: (int(row['scored_frames']), float(row['m1_ppm2']))
                    for row in csv.DictReader(handle)
                    if row['drop_retro4'] == '0' and row['stride'] == '1' and row['policy'] in METHODS}

    memory = {name: {} for name in METHODS}
    last_greedy = {}
    passes = [0.] * len(RAYS)
    daily_frame_errors = {name: [] for name in METHODS}
    pointer = 0
    for slot, now in sorted(frames.items()):
        if len(now) < 9:
            continue
        rr = []
        while len(rr) < 3:
            if pointer in now:
                rr.append(pointer)
            pointer = (pointer + 1) % len(RAYS)
        warm = len(memory['RR']) < len(RAYS)
        if warm:
            chosen = {name: rr for name in METHODS}
        else:
            def immediate_cost(path):
                variance, tau = params[path]
                age_s = (slot - last_greedy[path]) * 121.6
                return -2 * variance * math.expm1(-age_s / tau)

            chosen = {'RR': rr, 'WFIX': sorted(now, key=lambda p: (passes[p], p))[:3],
                      'W-greedy': sorted(now, key=lambda p: (-immediate_cost(p), p))[:3]}
            for path in chosen['WFIX']:
                passes[path] += 1 / weights[path]

        for name, selected in chosen.items():
            update = memory[name]
            if not warm and anchor + int(slot) * GRID >= VAL.value:
                loss = math.fsum((val - update[path]) ** 2 for path, val in now.items() if path not in selected)
                daily_frame_errors[name].append(loss / len(now))
            for path in selected:
                update[path] = now[path]
        for path in chosen['W-greedy']:
            last_greedy[path] = slot

    print(f'Exploratory; E0; full paths; dev-to-validation state carry; latest admitted UTC '
          f'{pd.Timestamp(latest, unit="ns", tz="UTC").isoformat()}')
    for name in METHODS:
        n, published = expected[name]
        errors = daily_frame_errors[name]
        m1 = math.fsum(errors) / len(errors)
        assert len(errors) == n and math.isclose(m1, published, abs_tol=1e-12, rel_tol=1e-10), name
        print(f'PASS {name}: frames={n}; independent={m1:.17g} ppm²; main={published:.17g} ppm²; '
              f'difference={m1 - published:.3g}')
    for file in (Path(__file__), BASE / 'beam_params_dev.csv', BASE / 'm1_results_val.csv'):
        print(f'sha256 {file}: {hashlib.sha256(file.read_bytes()).hexdigest()}')
    print(f'Python {platform.python_version()}, NumPy {np.__version__}, pandas {pd.__version__}, '
          f'SciPy {scipy.__version__}; deterministic; command={sys.executable} -B {sys.argv[0]}')
    print('Threads: ' + ', '.join(f'{k}={os.environ[k]}'
                                  for k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')))


if __name__ == '__main__':
    verify()
