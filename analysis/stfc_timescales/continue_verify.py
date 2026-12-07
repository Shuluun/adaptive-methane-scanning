"""Independent numerical spot checks from the original STFC ZIP and NetCDF files."""

import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import hashlib
import itertools
import math
from pathlib import Path
import re
from statistics import median
from zipfile import ZipFile

import numpy as np
from scipy.io import netcdf_file


SECOND = 1_000_000_000
DELTA = 10
Q2_LAGS = [0, 5, 10, 30, 60]
PERIOD_50 = 50.


def ns(time):
    parsed = datetime.fromisoformat(time).replace(tzinfo=timezone.utc)
    return int(parsed.replace(microsecond=0).timestamp()) * SECOND + parsed.microsecond * 1000


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle))


def window_times(path):
    windows = {}
    for record in read_csv(path):
        def stamp(field):
            clock = record[field]
            if not clock:
                return None
            return ns(clock[:-1] if clock.endswith('Z') else f'{record["date"]}T{clock}')

        windows[record['event']] = (stamp('core_start'), stamp('core_end'),
                                    stamp('background_start'), stamp('background_end'))
    return windows


def decode_beams(archive_path, windows):
    events = defaultdict(dict)
    with ZipFile(archive_path) as archive:
        members = [item for item in archive.namelist() if re.fullmatch(r'\d{8}/rel\d{2}/POS\d_rel\d{2}_processed(?:_FAST)?\.txt', item)]
        for member in members:
            _, event, name = member.split('/')
            if event not in windows:
                continue
            text = archive.read(member).decode('ascii').splitlines()
            month, day, year, hour, minute, second, frac = re.findall(r'\d+', text[3])
            stamp = f'{year}-{month}-{day}T{hour}:{minute}:{int(second):02d}.{frac}'
            t0 = ns(stamp)
            body = text[15:] if text[14].lstrip().startswith('Seconds') else text[14:]
            numbers = np.array([[float(cell) for cell in row.split()] for row in body if row.strip()])
            epoch = t0 + np.rint(numbers[:, 0] * SECOND).astype('int64')
            events[event][int(name[3])] = (epoch, numbers, float(text[11]))
    return events


def wind_for_beams(rays, start, end):
    accumulation = defaultdict(list)
    for time, values, _ in rays.values():
        for k in np.flatnonzero((time >= start) & (time < end)):
            x, y = values[k, 4:6]
            magnitude = math.hypot(x, y)
            if .2 <= magnitude <= 20:
                clock_s = round(int(time[k]) / SECOND)
                accumulation[clock_s * SECOND].append((x, y))
    table = {}
    for clock, vectors in sorted(accumulation.items()):
        x = math.fsum(p[0] for p in vectors) / len(vectors)
        y = math.fsum(p[1] for p in vectors) / len(vectors)
        if math.hypot(x, y) >= .2:
            table[clock] = (x, y)
    return table


def block_angles(wind, start, end, width_s):
    width = width_s * SECOND
    groups = defaultdict(list)
    for stamp, vector in wind.items():
        left = stamp // width * width
        if left >= start and left + width <= end:
            groups[left + width].append(vector)
    directions = {}
    for edge, group in sorted(groups.items()):
        if len(group) < 3:
            continue
        east, north = map(math.fsum, zip(*group))
        if math.hypot(east, north) > 1e-12 * len(group):
            directions[edge] = math.degrees(math.atan2(north, east)) % 360
    return directions


def q1_chilbolton(wind, windows, width):
    all_angles = []
    for event, wind_rows in wind.items():
        blocks = block_angles(wind_rows, *windows[event][:2], width)
        for earlier, a in blocks.items():
            later = earlier + 60 * SECOND
            if later in blocks:
                b = blocks[later]
                all_angles.append(math.degrees(math.acos(np.clip(math.cos(math.radians(a - b)), -1, 1))))
    return len(all_angles), median(all_angles)


def q1_mirico(directory, windows):
    observed = {event: {} for event in windows}
    for source in sorted(directory.glob('*.nc')):
        with netcdf_file(source, mmap=False) as file:
            julian = file.variables['TIME_STAMP_DAYS'].data
            stamp = np.rint((julian - 2440587.5) * 86400 * SECOND).astype('int64')
            wind = file.variables['WIND_MAG_M_S'].data
            direction = np.deg2rad(file.variables['WIND_DIR_DEG'].data)
            for event, (start, end, _, _) in windows.items():
                relevant = (stamp >= start) & (stamp < end) & (wind >= .2) & (wind <= 20)
                for t, u, theta in zip(stamp[relevant], wind[relevant], direction[relevant]):
                    observed[event][int(t)] = (float(u * np.cos(theta)), float(u * np.sin(theta)))
    return {width: sum(len(block_angles(data, *windows[event][:2], width)) for event, data in observed.items()) for width in (5, 10)}


def methane_tracks(events, windows):
    domains = {}
    for event, raw in events.items():
        start, end, pre_start, pre_end = windows[event]
        if pre_start is None:
            continue
        kept = {}
        for path, (times, table, length) in raw.items():
            value, error = table[:, 8], table[:, 9]
            valid = np.isfinite(value) & np.isfinite(error) & (value > 0) & (error > 0) & (error <= np.maximum(.1, .2 * value))
            past_map = defaultdict(list)
            for stamp, ppm in zip(times[valid & (times < end)], value[valid & (times < end)]):
                past_map[int(stamp)].append(float(ppm))
            pre = [median(entries) for stamp, entries in past_map.items() if pre_start <= stamp < pre_end]
            if len(pre) < 15:
                continue
            base = median(pre)
            past_t, past_y = zip(*sorted((stamp, median(entries) - base) for stamp, entries in past_map.items()))
            past_s = (np.array(past_t, dtype='int64') - start) / SECOND
            values = np.asarray(past_y)
            core = past_s >= 0
            if sum(core) >= 2:
                kept[path] = dict(past_s=past_s, past_y=values, time=past_s[core], ppm=values[core], length_m=length)
        if kept:
            domains[event] = kept
    return domains


def direction_at(angle_map, time_s, start):
    base, remainder = divmod(start, 10 * SECOND)
    edge = base + math.floor((time_s + remainder / SECOND) / 10)
    return angle_map.get(edge * 10 * SECOND)


def sector(angle):
    return None if angle is None else int(angle // 15)


def fit_bins(tracks, directions, windows, train_keys, lead):
    spectra = {path: {} for path in range(1, 8)}
    for path in spectra:
        total = []
        by_sector = defaultdict(list)
        sector_events = defaultdict(set)
        for event in train_keys:
            ray = tracks[event][path]
            total.extend(ray['ppm'])
            for t, value in zip(ray['time'], ray['ppm']):
                key = sector(direction_at(directions[event], t - lead, windows[event][0]))
                if key is not None:
                    by_sector[key].append(value)
                    sector_events[key].add(event)
        spectra[path][None] = median(total)
        spectra[path].update({key: median(group) for key, group in by_sector.items()
                              if len(group) >= 20 and len(sector_events[key]) >= 2})
    return spectra


def near_values(tracks, clock, newer_than=None):
    found = {}
    for path, info in tracks.items():
        j = bisect_right(info['time'], clock) - 1
        if j < 0 or clock - info['time'][j] > 6 or (newer_than is not None and info['time'][j] <= newer_than):
            return {}
        found[path] = info['ppm'][j]
    return found


def best(values):
    return min(values, key=lambda path: (-values[path], path))


def q2_reference(tracks, directions, windows):
    full = {event: rays for event, rays in tracks.items() if len(rays) == 7 and min(len(t['time']) for t in rays.values()) >= 60}
    scores = {}
    for event, rays in full.items():
        start, end = windows[event][:2]
        cases = []
        for t in range((end - start) // SECOND - DELTA):
            angle = direction_at(directions[event], t, start)
            if not all(direction_at(directions[event], t - lag, start) is not None for lag in Q2_LAGS):
                continue
            initial = near_values(rays, t)
            target = near_values(rays, t + DELTA, t)
            if initial and target:
                cases.append((best(target), best(initial), sector(angle)))
        scores[event] = cases
    nailed = Counter()
    n = 0
    for event, cases in scores.items():
        train = [e for e in full if e != event]
        climate = Counter(row[0] for key in train for row in scores[key])
        model = fit_bins(full, directions, windows, train, DELTA)
        for actual, persistence, compass in cases:
            prediction = best({path: distribution.get(compass, distribution[None]) for path, distribution in model.items()})
            n += 1
            nailed['persistence'] += persistence == actual
            nailed['climatology'] += best(climate) == actual
            nailed['wind_lag_0'] += prediction == actual
    return n, {method: correct / n for method, correct in nailed.items()}


def step_integral(ray, knots, estimates, start, end):
    """Rate-of-error integral by exact Simpson quadrature on each linear interval."""
    sources, values = ray['time'], ray['ppm']
    max_gap = 3 * median(np.diff(sources))
    ordered = sorted(set([start, end, *sources, *knots]))
    numerator = divisor = 0.
    for a, b in zip(ordered, ordered[1:]):
        if a < start or b > end:
            continue
        middle = (a + b) / 2
        source_index = bisect_right(sources, middle)
        delivered = bisect_right(knots, middle) - 1
        if source_index in (0, len(sources)) or delivered < 0:
            continue
        if sources[source_index] - sources[source_index - 1] > max_gap:
            continue
        truth = np.interp([a, middle, b], sources, values)
        sq = np.square(truth - estimates[delivered])
        numerator += (b - a) * (sq[0] + 4 * sq[1] + sq[2]) / 6
        divisor += b - a
    return numerator / divisor


def replay_reference(rays, end, policy, random, expected_wind):
    paths = sorted(rays)
    step = PERIOD_50 / len(paths)
    last = dict.fromkeys(paths, -math.inf)
    values = dict.fromkeys(paths, 0.)
    knots = {path: [] for path in paths}
    delivered = {path: [] for path in paths}
    for j, uniform in enumerate(random):
        time = (j + 1) * step
        if j < len(paths) or policy == 'P-fixed':
            selected = paths[j % len(paths)]
        else:
            oldest = min(paths, key=lambda p: (last[p], p))
            if time - last[oldest] >= 2 * PERIOD_50 - (len(paths) - 1) * step - 1e-9:
                selected = oldest
            else:
                scores = expected_wind[j] if policy == 'P-wind' else values
                weights = [.02 + max(0, scores[path]) for path in paths]
                if policy == 'P-age':
                    weights = [weight * max(time - last[path] - step, step) for path, weight in zip(paths, weights)]
                cut = uniform * sum(weights)
                selected = paths[bisect_right(list(itertools.accumulate(weights)), cut)]
        ray = rays[selected]
        source = bisect_left(ray['past_s'], time) - 1
        values[selected] = ray['past_y'][source]
        last[selected] = time
        knots[selected].append(time)
        delivered[selected].append(values[selected])
    return math.fsum(step_integral(rays[p], knots[p], delivered[p], PERIOD_50, end) for p in paths) / len(paths)


def q3_reference(tracks, directions, windows):
    full = {event: rays for event, rays in tracks.items() if len(rays) == 7}
    row = defaultdict(list)
    for event, rays in full.items():
        start, stop = windows[event][:2]
        end = (stop - start) / SECOND
        step = PERIOD_50 / len(rays)
        visits = int(math.floor(end / step + 1e-9))
        random = np.random.default_rng(np.random.SeedSequence([271828, int(event[3:]), 1])).random((8, visits))
        wind = fit_bins(full, directions, windows, [e for e in full if e != event], 0)
        forecast = []
        for j in range(visits):
            lookup = sector(direction_at(directions[event], j * step, start))
            forecast.append({path: curve.get(lookup, curve[None]) for path, curve in wind.items()})
        fixed = replay_reference(rays, end, 'P-fixed', random[0], forecast)
        for policy in ('P-last', 'P-wind', 'P-age'):
            errors = [replay_reference(rays, end, policy, u, forecast) for u in random]
            row[policy].append(float(np.mean(errors) / fixed))
    return {policy: np.mean(values) for policy, values in row.items()}


def pairwise_acf(ray):
    t, ppm = ray['time'], ray['ppm']
    cadence = round(float(median(np.diff(t))))
    y = ppm - np.mean(ppm)
    sums, lag_sums, counts = [defaultdict(list) for _ in range(3)]
    for start in range(0, len(t), 96):
        index = slice(start, start + 96)
        dt = t[None, :] - t[index, None]
        a, b = np.where((dt >= cadence / 2) & (dt <= 300))
        diff = dt[a, b]
        bins = np.floor(diff / cadence + .5).astype(int)
        products = y[start + a] * y[b]
        for k in np.unique(bins):
            keep = bins == k
            lag_sums[k].append(np.sum(diff[keep]))
            sums[k].append(np.sum(products[keep]))
            counts[k].append(keep.sum())
    curve = []
    for k in sorted(counts):
        n = sum(counts[k])
        if n >= 30:
            curve.append((math.fsum(lag_sums[k]) / n, math.fsum(sums[k]) / n / y.var()))
    return curve


def q4_q5_reference(tracks, wind):
    age_results = defaultdict(list)
    tau_length = []
    for event, rays in tracks.items():
        u = median(math.hypot(x, y) for x, y in wind[event].values())
        for ray in rays.values():
            if len(ray['time']) < 60:
                continue
            acf = pairwise_acf(ray)
            if not acf:
                continue
            previous_lag = 0.
            for t, value in acf:
                if value <= 1 / math.e:
                    tau_length.append((.5 * (previous_lag + t) * u, .5 * (previous_lag + t), 1 / u, ray['length_m'] / u))
                    break
                previous_lag = t
            error = [(0., 0.)] + [(t, 2 * (1 - max(-1, min(1, value)))) for t, value in acf]
            for period in (7.67, 60., 480.):
                area = 0.
                for (left, low), (right, high) in zip(error, error[1:]):
                    if left >= period:
                        break
                    end = min(right, period)
                    area += .5 * (end - left) * (2 * low + (high - low) * (end - left) / (right - left))
                area += 2 * max(0, period - error[-1][0])
                age_results[period].append(area / period)
    slopes = [median((u[1] - v[1]) / (u[i] - v[i]) for u, v in itertools.combinations(tau_length, 2)
                     if abs(u[i] - v[i]) > 1e-10) for i in (2, 3)]
    return median(v[0] for v in tau_length), slopes, {k: median(values) for k, values in age_results.items()}


def run(inputs, out, raw):
    windows = window_times(inputs / 'chilbolton_release_windows.csv')
    zip_file = raw / 'stfc_chilbolton_2017/compressed_data_file.zip'
    beams = decode_beams(zip_file, windows)
    wind = {key: wind_for_beams(rays, *windows[key][:2]) for key, rays in beams.items()}
    directions = {key: block_angles(series, *windows[key][:2], 10) for key, series in wind.items()}
    tracks = methane_tracks(beams, windows)
    checks = []

    def add(label, computed, stored, tolerance=1e-7):
        reference = float(stored)
        ok = math.isclose(computed, reference, rel_tol=tolerance, abs_tol=tolerance)
        checks.append((label, computed, reference, ok))

    q1_rows = read_csv(out / 'q1/wind_reference_60s.csv')
    for width in (5, 10):
        comparison = next(row for row in q1_rows if row['site'] == 'chilbolton' and int(row['width_s']) == width)
        n, center = q1_chilbolton(wind, windows, width)
        add(f'Q1 60s median, {width}s blocks (deg)', center, comparison['median_deg'])
        add(f'Q1 60s pairs, {width}s blocks', n, comparison['n_pairs'], tolerance=0)
    mirico_windows = window_times(inputs / 'mirico/mirico_release_windows.csv')
    native = q1_mirico(raw / 'stfc_mirico_2021', mirico_windows)
    for width, supported in native.items():
        rows = read_csv(out / 'q1/wind_smoothing_coverage.csv')
        published = sum(int(r['n_valid_blocks']) for r in rows if r['site'] == 'mirico' and int(r['width_s']) == width)
        add(f'Q1 MIRICO valid {width}s blocks', supported, published, tolerance=0)

    print('Q1 independent reference checks complete', flush=True)
    n, accuracy = q2_reference(tracks, directions, windows)
    predictions = [row for row in read_csv(out / 'q2/predictions.csv') if float(row['horizon_s']) == DELTA]
    add('Q2 10s matched denominator', n, len(predictions), tolerance=0)
    for method, value in accuracy.items():
        add(f'Q2 10s {method} accuracy', value, sum(row[method] == row['target_path'] for row in predictions) / len(predictions))

    print('Q2 independent reference checks complete', flush=True)
    reference = q3_reference(tracks, directions, windows)
    replay = {row['policy']: row for row in read_csv(out / 'q3/summary.csv') if float(row['period_s']) == PERIOD_50}
    for policy, value in reference.items():
        add(f'Q3 50s relative J/T {policy}', value, replay[policy]['relative_j_over_t'])

    print('Q3 independent reference checks complete', flush=True)
    length, slopes, errors = q4_q5_reference(tracks, wind)
    rows = read_csv(out / 'q4/tau_u_length.csv')
    add('Q4 tau*U median (m)', length, next(r for r in rows if r['subset'] == 'all_midpoint')['median_m'])
    all_fit = [r for r in read_csv(out / 'q4/transport_fits.csv') if r['subset'] == 'all_midpoint']
    for value, expected in zip(slopes, all_fit):
        add(f'Q4 {expected["predictor"]} Theil-Sen slope', value, expected['slope'])
    table = {float(r['period_s']): r for r in read_csv(out / 'q5/staleness_curve.csv')}
    for period, estimate in errors.items():
        add(f'Q5 {period:g}s median stale error', estimate, table[period]['median'])
    print('Q4/Q5 independent reference checks complete', flush=True)
    return checks


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('inputs', type=Path)
    cli.add_argument('output', type=Path)
    cli.add_argument('raw', type=Path)
    args = cli.parse_args()
    rows = run(args.inputs, args.output, args.raw)
    report = ['Independent enumeration from archived ZIP and NetCDF (no primary estimator imports).',
              f'Independent checks: {sum(row[3] for row in rows)}/{len(rows)} within tolerance.',
              'Metric | independent | published | check']
    for name, value, reference, same in rows:
        report.append(f'{name} | {value:.12g} | {reference:.12g} | {"PASS" if same else "DISAGREE"}')
    report.append('Absolute and relative tolerance 1e-7; denominators and valid block counts exact.')
    report.append(f'Independent verifier SHA-256 {hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}')
    (args.output / 'VERIFICATION_LOG.txt').write_text('\n'.join(report) + '\n', encoding='utf-8')
    print('\n'.join(report))


if __name__ == '__main__':
    main()
