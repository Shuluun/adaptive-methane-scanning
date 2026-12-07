"""Read and audit the original STFC Chilbolton processed beam records."""

import argparse
from datetime import datetime
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd


COLUMNS = ['elapsed_s', 'temp_k', 'press_pa', 'humidity_ppmv', 'wind_x_ms',
           'wind_y_ms', 'wind_z_ms', 'speed_sound_ms', 'ch4_ppmv', 'error_ppmv']


def beam_frames(root):
    for path in sorted(root.glob('*/rel*/POS*_processed*.txt')):
        lines = path.read_text(encoding='ascii').splitlines()
        start = datetime.strptime(re.sub(r':\s+', ':', lines[3]), '%m/%d/%Y %H:%M:%S.%f')
        count = int(lines[5])
        beam = int(float(lines[7]))
        angle, length = map(float, (lines[9], lines[11]))
        skip = 15 if lines[14].strip().startswith('Seconds') else 14
        values = np.loadtxt(lines[skip:], ndmin=2)
        if values.shape[1] != len(COLUMNS) or beam != int(path.name[3]):
            raise ValueError(f'row or path mismatch: {path}')
        frame = pd.DataFrame(values, columns=COLUMNS)
        frame.attrs['header_rows'] = count
        frame['time'] = pd.Timestamp(start) + pd.to_timedelta(frame.elapsed_s, unit='s')
        yield path, beam, angle, length, frame


def mass_frames(root):
    for path in sorted(root.glob('*/weight data/*')):
        rows = []
        rejected = 0
        for row in path.read_text(encoding='ascii').splitlines():
            try:
                date, time, mass = row.strip().split(',')
                if not np.isfinite(float(mass)):
                    raise ValueError(mass)
                rows.append((datetime.strptime(f'{date[-8:]} {time.strip()}', '%d/%m/%y %H:%M:%S'), float(mass)))
            except ValueError:
                rejected += 1
        yield path, pd.DataFrame(rows, columns=['time', 'mass_kg']), rejected


def audit(root, out):
    records = []
    mass = []
    for path, beam, angle, length, frame in beam_frames(root):
        delta = np.diff(frame.elapsed_s)
        xy = frame[['wind_x_ms', 'wind_y_ms']].to_numpy()
        speed = np.hypot(*xy.T)
        records.append(dict(
            file=path.relative_to(root).as_posix(), event=path.parent.name, path=beam,
            length_m=length, angle_deg=angle, rows=len(frame), header_rows=frame.attrs['header_rows'], start=str(frame.time.iloc[0]),
            end=str(frame.time.iloc[-1]), time_backwards=int(np.sum(delta < 0)),
            time_duplicates=int(np.sum(delta == 0)), cadence_s=float(np.median(delta)),
            rounded_delta_counts=json.dumps(pd.Series(delta.round().astype(int)).value_counts().sort_index().to_dict()),
            nonfinite=json.dumps(dict(zip(COLUMNS, (~np.isfinite(frame[COLUMNS])).sum().astype(int).tolist()))),
            ch4_nonpositive=int((frame.ch4_ppmv <= 0).sum()),
            ch4_error_nonpositive=int((frame.error_ppmv <= 0).sum()),
            ch4_error_gt_0p1ppm=int((frame.error_ppmv > .1).sum()),
            wind_very_low=int((speed < .2).sum()), wind_gt_20=int((speed > 20).sum()),
        ))
    for path, frame, rejected in mass_frames(root):
        mass.append(dict(file=path.relative_to(root).as_posix(), rows=len(frame), rejected=rejected,
                         start=str(frame.time.min()), end=str(frame.time.max()),
                         time_duplicates=int(frame.time.duplicated().sum()),
                         step_s=frame.time.diff().dt.total_seconds().median()))
    beams = pd.DataFrame(records)
    beams.to_csv(out / 'chilbolton_beam_audit.csv', index=False)
    pd.DataFrame(mass).to_csv(out / 'chilbolton_mass_audit.csv', index=False)
    plot_mass(root, out, beams)


def plot_mass(root, out, beams):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    series = list(mass_frames(root))
    fig, axes = plt.subplots(len(series), 1, figsize=(13, 10), layout='constrained')
    for axis, (path, frame, _) in zip(axes, series):
        lo, hi = frame.time.iloc[[0, -1]]
        axis.plot(frame.time, frame.mass_kg, '.-', ms=2, lw=.8, color='#777777')
        for event, group in beams.groupby('event'):
            start = pd.to_datetime(group.start, format='mixed').min()
            end = pd.to_datetime(group.end, format='mixed').max()
            if end < lo or start > hi:
                continue
            start, end = max(start, lo), min(end, hi)
            axis.axvspan(start, end, alpha=.15, color='#B29409')
            axis.text(start, .86, event, transform=axis.get_xaxis_transform(), fontsize=8)
        axis.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
        axis.set(xlim=(lo, hi), title=path.name, ylabel='Cylinder kg')
        if path.name.startswith('20170510'):
            axis.set_ylim(85, 93)
        if path.name.startswith('20170511'):
            axis.set_ylim(81, 98)
    fig.savefig(out / 'chilbolton_mass_audit.png', dpi=130)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('extracted', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    audit(args.extracted, args.output)
