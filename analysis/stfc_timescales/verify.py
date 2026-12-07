"""Recompute STFC deliverable tables from original files and check key estimators."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

from analyze import read_windows, select_time, spectral_quality, wind_series, crossing
from chilbolton import beam_frames


CHECK_TABLES = ('acf_eligibility', 'acf_by_event_path', 'tau_summary', 'wind_summary',
                'wind_by_event', 'wind_sampling', 'wind_speed', 'scan_table')


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_registry(root):
    records = json.loads((root / 'sources/resources.json').read_text(encoding='utf-8-sig'))['resources']
    by_id = {r['id']: r for r in records}
    assert len(by_id) == len(records), 'duplicated registry ID'
    first, second = (by_id[key] for key in ('S110', 'S111'))
    inputs = {root / first['local_path']: first}
    inputs.update({root / second['local_path'] / f['filename']: f for f in second['files']})
    for path, expected in inputs.items():
        assert path.stat().st_size == expected['size_bytes'], path
        assert digest(path) == expected['sha256'], path
    return {str(p.relative_to(root)): digest(p) for p in inputs}


def check_acf(extracted, windows_file, output):
    window = read_windows(windows_file).set_index('event').loc['rel16']
    path_rows = next(f for file, path, _, _, f in beam_frames(extracted)
                     if path == 5 and file.parent.name == 'rel16')
    data = spectral_quality(select_time(path_rows, window.core_start, window.core_end))
    seconds = (data.time - data.time.iloc[0]).dt.total_seconds().to_numpy()
    centered = data.ch4_ppmv.to_numpy() - data.ch4_ppmv.mean()
    lag = seconds[None, :] - seconds[:, None]
    product = np.outer(centered, centered)
    recorded = pd.read_csv(output / 'acf_by_event_path.csv').query('event == "rel16" and path == 5')
    for record in recorded.itertuples(index=False):
        match = ((lag >= (record.lag_bin - .5) * record.cadence_group)
                 & (lag < (record.lag_bin + .5) * record.cadence_group) & (lag <= 300))
        assert np.count_nonzero(match) == record.n_pairs
        np.testing.assert_allclose(lag[match].mean(), record.lag_s, rtol=1e-8)
        np.testing.assert_allclose(product[match].mean() / centered.var(), record.acf, rtol=1e-8)
    assert crossing([3, 6], [.2, .1], .5)[:2] == (0, 3)
    assert crossing([3, 6], [.9, .7], .5)[:2] == (6, np.inf)
    assert crossing([3, 6], [.75, .25], .5) == (3, 6, 4.5)
    return len(recorded)


def check_wind(extracted, windows_file, output):
    window = read_windows(windows_file).set_index('event').loc['rel16']
    event = pd.concat([f for p, _, _, _, f in beam_frames(extracted) if p.parent.name == 'rel16'])
    data, angles, _ = wind_series(select_time(event, window.core_start, window.core_end), False, True)
    times = [(t - window.core_start).total_seconds() for t in data.time]
    extent = (window.core_end - window.core_start).total_seconds()
    gap90 = np.quantile(np.diff(times), .9)
    published = pd.read_csv(output / 'wind_by_event.csv').query('event == "rel16" and filtered')
    for length in (7.67, 60, 480):
        maxima = []
        for start, clock in enumerate(times):
            if clock + length > extent:
                continue
            sampled = [k for k in range(start, len(times)) if times[k] - clock <= length]
            relative = [times[k] - clock for k in sampled]
            if len(sampled) < 3 or relative[-1] < .75 * length:
                continue
            if max(np.diff(relative)) > min(2 * max(1, gap90), length / 2):
                continue
            offset = angles[sampled] - angles[start]
            angle = np.rad2deg(np.arccos(np.clip(np.cos(offset), -1, 1)))
            maxima.append(angle.max())
        target = published.loc[published.window_s == length].iloc[0]
        assert len(maxima) == target.n_windows
        assert sum(a > 22.500000001 for a in maxima) == target.exceed_22p5_n
        assert sum(a > 45.000000001 for a in maxima) == target.exceed_45_n
    return 3


def verify(root, out):
    code = root / 'analysis/stfc_timescales'
    protocol = out / 'PROTOCOL.md'
    chilbolton_windows = out / 'chilbolton_release_windows.csv'
    mirico_windows = out / 'mirico/mirico_release_windows.csv'
    raw = root / 'data/raw'
    raw_hashes = check_registry(root)
    results = {}
    with tempfile.TemporaryDirectory(prefix='stfc_replay_') as name:
        temp = Path(name)
        extracted = temp / 'extracted'
        subprocess.run([sys.executable, '-B', str(code / 'inspect_zip.py'),
                        str(raw / 'stfc_chilbolton_2017/compressed_data_file.zip'),
                        str(extracted), str(temp / 'inventory.json')], check=True)
        assert digest(temp / 'inventory.json') == digest(out / 'chilbolton_archive_inventory.json')
        for site, source, windows, original, extra in (
            ('chilbolton', extracted, chilbolton_windows, out / 'chilbolton',
             ('tau_by_event_path', 'release_rates', 'wind_sensitivity_10s', 'wind_sensitivity_10s_sampling')),
            ('mirico', raw / 'stfc_mirico_2021', mirico_windows, out / 'mirico/results',
             ('acf_pooled', 'tau_by_path', 'scan_table_primary')),
        ):
            replayed = temp / site
            subprocess.run([sys.executable, '-B', str(code / 'analyze.py'), site, str(source),
                            str(windows), str(protocol), str(replayed)], check=True)
            hashes = {}
            for file in CHECK_TABLES + extra:
                key = f'{file}.csv'
                expected = digest(original / key)
                assert digest(replayed / key) == expected, f'Replay mismatch: {site}/{key}'
                hashes[key] = expected
            results[site] = hashes
        path_checks = check_acf(extracted, chilbolton_windows, out / 'chilbolton')
        wind_checks = check_wind(extracted, chilbolton_windows, out / 'chilbolton')
    mirico = out / 'mirico/results'
    eligibility = pd.read_csv(mirico / 'acf_eligibility.csv')
    assert not (eligibility.n_core.ge(60) & eligibility.n_background.ge(15)).any()
    strict = pd.read_csv(mirico / 'scan_table_primary.csv')
    assert strict.r_lo.isna().all() and strict.loc[strict.window_s == 7.67, 'p_gt_22p5'].isna().all()
    results.update(raw_hashes=raw_hashes, independent_acf_lag_checks=path_checks,
                   independent_wind_horizon_checks=wind_checks,
                   formal_mirico_eligible_paths=0, absolute_protocol_sha256=digest(protocol))
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path, help='Project root')
    parser.add_argument('output', type=Path, help='Original analysis directory')
    args = parser.parse_args()
    report = verify(args.root.resolve(), args.output.resolve())
    print(json.dumps(report, indent=2))
