"""Development-only replay with an identical deadline guard for each strategy."""

import argparse
from pathlib import Path
import platform
import sys
from time import perf_counter

import numpy as np
import pandas as pd
import scipy
from scipy.io import netcdf_file

from mirico_m1 import (
    AgeModel, BUDGET, DAY_NS, FIELDS, GRID_NS, NS, POLICIES, SEED, START, STRIDES,
    VALIDATION, ScanState, bootstrap_daily_m1, create_csv, frame_mse, rr_select, sha,
    top, utc_label, warmup_length, write_json,
)


CAP = 8
RAW = Path('data/raw/stfc_mirico_2021')
W1 = Path('outputs/m1_tau_index_20261206_001')
OUT = Path('outputs/m1_tau_cap_20261206_001')
EVIDENCE = 'exploratory development only'
DEVELOPMENT_FILES = ('June_2021_dataset.nc', 'July_2021_dataset.nc')


def read_dev():
    import hashlib

    parts, metadata = [], {}
    for name in DEVELOPMENT_FILES:
        digest = hashlib.sha256()
        with netcdf_file(RAW / name, 'r', mmap=True) as data:
            julian = data.variables[FIELDS[0]].data
            mask = (START.to_julian_date() <= julian) & (julian < VALIDATION.to_julian_date())
            del julian
            rows = {field: np.array(data.variables[field].data[mask],
                                    dtype='<i2' if field == 'RETRO_ID' else '<f8')
                    for field in FIELDS}
        for field, values in rows.items():
            if not np.isfinite(values).all():
                raise ValueError(f'Nonfinite development-only {field} in {name}')
            digest.update(field.encode('ascii') + b'\x00' + values.tobytes())
        metadata[name] = dict(rows=int(mask.sum()), approved_input_sha256=digest.hexdigest())
        parts.append(pd.DataFrame(rows))
    keys = list(FIELDS[:2])
    records = pd.concat(parts, ignore_index=True).drop_duplicates().sort_values(keys, ignore_index=True)
    if records.duplicated(keys).any() or not records.RETRO_ID.between(0, 10).all():
        raise ValueError('Duplicate or path integrity failure')
    records['utc_ns'] = pd.to_datetime(records.TIME_STAMP_DAYS, origin='julian', unit='D').array.as_unit('ns').asi8
    if records.utc_ns.min() < START.value or records.utc_ns.max() >= VALIDATION.value:
        raise ValueError('Unauthorized time crossed the developer-only input gate')
    return records, metadata


def dev_grids(records, anchor, drop4):
    paths = np.array([i for i in range(11) if i != 4 or not drop4])
    d = records.loc[records.RETRO_ID.isin(paths)].copy()
    d['slot'] = (d.utc_ns - anchor) // GRID_NS
    full = d.loc[anchor + (d.slot + 1) * GRID_NS <= VALIDATION.value]
    grid = (full.drop_duplicates(['slot', 'RETRO_ID'])
            .pivot(index='slot', columns='RETRO_ID', values='CH4_CONC_PPM')
            .reindex(columns=paths))
    slots = grid.index.to_numpy(dtype=np.int64)
    truth = grid.to_numpy(dtype=np.float64)
    eligible = np.isfinite(truth).sum(axis=1) >= (8 if drop4 else 9)
    diff = d.groupby('RETRO_ID').CH4_CONC_PPM.diff()
    weights = diff.groupby(d.RETRO_ID).std(ddof=1).reindex(paths).to_numpy()
    return paths, slots[eligible], truth[eligible], weights


def policy_order(policy, available, slot, state, weights, variance, model, values):
    ids = np.flatnonzero(available)
    n = len(ids)
    if policy == 'RR':
        order = ids[np.argsort((ids - state.pointer) % len(available), kind='stable')]
        state.pointer = (int(order[BUDGET - 1]) + 1) % len(available)
        return order
    age = slot - state.last_slot
    if policy == 'WFIX':
        return top(ids, -state.passes, n)
    if policy == 'SV':
        return top(ids, age * variance, n)
    if policy in ('W-greedy', 'W-whittle'):
        return top(ids, model.priority(policy, age), n)
    if policy == 'ORACLE':
        return top(ids, np.abs(values - state.estimates), n)
    focus = top(ids, state.enhancement, BUDGET // 2)
    others = ids[ids != focus[0]]
    age_score = age * weights if policy == 'MIXW' else age
    return np.r_[focus, top(others, age_score, len(others))]


def guard(preferred, age):
    """Meet nested future-capacity constraints using only the current available set."""
    chosen = []
    infeasible = False
    for offset in range((len(age) + BUDGET - 1) // BUDGET):
        due = age >= CAP - offset
        need = int(due.sum()) - BUDGET * offset
        if need <= 0:
            continue
        still = need - sum(due[i] for i in chosen)
        if still <= 0:
            continue
        available = [int(i) for i in preferred if due[i] and i not in chosen]
        room = BUDGET - len(chosen)
        if still > len(available) or still > room:
            infeasible = True
        if still > room:
            available.sort(key=lambda i: -age[i])
        chosen.extend(available[:min(still, room)])
    if len(chosen) < BUDGET:
        chosen.extend([int(i) for i in preferred if i not in chosen][:BUDGET - len(chosen)])
    return np.asarray(chosen, dtype=np.intp), infeasible


def replay(policy, slots, truth, weights, variance, model, warm, horizon, capped):
    state = ScanState.initialize(policy, truth.shape[1])
    n = len(state.last_slot)
    stride = model.stride
    cap_slots = CAP * stride
    values_m1 = np.empty(len(slots) - warm)
    choices = np.zeros((len(slots) - warm, n), dtype=bool)
    counts = np.zeros((5, n), dtype=np.int64)
    skip, absent, budget, late, completed = counts
    max_completed = np.zeros(n, dtype=np.int64)
    infeasible_frames, overrides, changed_visits = 0, 0, 0
    last_frame = slots[0]
    for j, (slot, values) in enumerate(zip(slots, truth)):
        present = np.isfinite(values)
        if j < warm:
            selected, state.pointer = rr_select(present, state.pointer, BUDGET)
        else:
            preferred = policy_order(policy, present, slot, state, weights, variance, model, values)
            nominal = preferred[:BUDGET]
            ages = (slot - state.last_slot) // stride
            selected, infeasible = guard(preferred, ages) if capped else (nominal, False)
            infeasible_frames += infeasible
            selected_mask = choices[j - warm]
            selected_mask[selected] = True
            if not selected_mask[nominal].all():
                overrides += 1
                changed_visits += BUDGET - int(selected_mask[nominal].sum())
            deadline = state.last_slot + cap_slots
            skip += (last_frame < deadline) & (deadline < slot)
            absent += (deadline == slot) & ~present
            budget += (deadline == slot) & present & ~selected_mask
            late[selected] += ages[selected] > CAP
            completed[selected] += 1
            max_completed[selected] = np.maximum(max_completed[selected], ages[selected])
            values_m1[j - warm] = frame_mse(values, state.estimates, present, selected)
            if policy == 'WFIX':
                state.passes[selected] += 1 / weights[selected]
        if state.history:
            for path in selected:
                state.enhancement[path] = state.history[path].get_enhancement(int(slot), float(values[path]))
        state.estimates[selected] = values[selected]
        state.last_slot[selected] = slot
        last_frame = slot

    due_at_end = state.last_slot + cap_slots
    skip += (last_frame < due_at_end) & (due_at_end <= horizon)
    tail = (horizon - state.last_slot) // stride
    reg = dict(guard_infeasible_frames=int(infeasible_frames), override_frames=overrides,
               replaced_visits=changed_visits, skipped_frame_deadlines=int(skip.sum()),
               absent_path_deadlines=int(absent.sum()), budget_deadlines=int(budget.sum()),
               late_completed_visits=int(late.sum()), completed_revisits=int(completed.sum()),
               longest_completed_ticks=int(max_completed.max()), censored_late_paths=int((tail > CAP).sum()),
               longest_censored_ticks=int(tail.max()))
    if not np.isfinite(values_m1).all() or not (choices.sum(axis=1) == BUDGET).all():
        raise AssertionError(f'Unpaired or unscorable {policy} replay')
    if np.any(choices & ~np.isfinite(truth[warm:])):
        raise AssertionError(f'Unavailable path selected by {policy}')
    return values_m1, choices, reg, counts, max_completed, tail


def test():
    rng = np.random.default_rng(SEED)
    weights = np.r_[50., 30., 20., np.linspace(.001, .008, 8)]
    variance = np.square(weights)
    tau = np.full(11, 121.6)
    model = AgeModel.initialize(variance, tau, 1)
    slots = np.arange(320, dtype=np.int64)
    values = rng.standard_normal((len(slots), 11))
    warm = warmup_length(values, BUDGET)
    for p in POLICIES:
        _, visits, stats, _, _, _ = replay(p, slots, values, weights, variance, model, warm, slots[-1], True)
        assert stats['longest_completed_ticks'] <= CAP and stats['censored_late_paths'] == 0
        assert stats['guard_infeasible_frames'] == stats['budget_deadlines'] == 0
        if p != 'ORACLE':
            check = values.copy()
            ix = 30
            other = ~visits[ix - warm]
            check[ix, other] = check[ix, other][::-1]
            _, permuted, *_ = replay(p, slots, check, weights, variance, model, warm, slots[-1], True)
            assert np.array_equal(visits[:ix - warm + 1], permuted[:ix - warm + 1]), p
    print('PASS eight full-availability arms meet every deadline; seven deployable rules pass no lookahead')

    reduced = values.copy()
    reduced[15:80, 10] = np.nan
    delayed = slots.copy()
    delayed[105:] += 40
    _, visits, stats, *_ = replay('WFIX', delayed, reduced, weights, variance, model, warm, delayed[-1], True)
    assert not visits[15 - warm:80 - warm, 10].any()
    assert stats['absent_path_deadlines'] > 0 and stats['skipped_frame_deadlines'] > 0
    assert stats['longest_completed_ticks'] > CAP and stats['override_frames'] > 0
    print('PASS unavailable/whole-frame deadlines counted; real-clock age, force and budget checks pass')


def contrasts(matrix, draws, rows_base):
    rows = []
    n = len(POLICIES)
    means = matrix.mean(axis=0)
    for baseline in ('WFIX', 'W-greedy'):
        i, j = POLICIES.index('W-whittle'), POLICIES.index(baseline)
        w0, w1 = (100 * (1 - x[..., i] / x[..., j]) for x in (means[:n], means[n:]))
        b0 = 100 * (1 - draws[:, i] / draws[:, j])
        b1 = 100 * (1 - draws[:, n + i] / draws[:, n + j])
        row = dict(**rows_base, policy='W-whittle', baseline=baseline)
        for label, point, samples in (('uncapped_pct', w0, b0), ('capped_pct', w1, b1),
                                      ('cap_minus_uncapped_pp', w1 - w0, b1 - b0)):
            low, high = np.percentile(samples, [2.5, 97.5])
            row.update({label: point, label + '_lo': low, label + '_hi': high})
        rows.append(row)
    return rows


def run():
    tick = perf_counter()
    parameters = pd.read_csv(W1 / 'beam_params_dev.csv', float_precision='round_trip')
    legacy = pd.read_csv(W1 / 'm1_results_dev.csv', float_precision='round_trip').set_index(
        ['drop_retro4', 'stride', 'policy'])
    records, inputs = read_dev()
    anchor = int(records.utc_ns.min())
    print(f'{len(records):,} unique development-only rows; last={utc_label(int(records.utc_ns.max()))}', flush=True)
    policy_rows, pair_rows, beam_rows = [], [], []
    worst_legacy_diff = 0.
    for drop4 in (False, True):
        paths, all_slots, all_truth, weights = dev_grids(records, anchor, drop4)
        params = parameters.loc[parameters.drop_retro4.eq(int(drop4))]
        variance = params.sigma2_ppm2.to_numpy()
        tau = params.tau_model_s.to_numpy()
        np.testing.assert_array_equal(paths, params.retro_id)
        np.testing.assert_array_equal(weights, params.wfix_weight_ppm)
        np.testing.assert_array_equal(np.nanvar(all_truth, axis=0, ddof=1), variance)
        for stride in STRIDES:
            keep = all_slots % stride == 0
            slots, truth = all_slots[keep], all_truth[keep]
            model = AgeModel.initialize(variance, tau, stride)
            warm = warmup_length(truth, BUDGET)
            horizon = (((VALIDATION.value - anchor) // GRID_NS - 1) // stride) * stride
            ts = anchor + slots[warm:] * GRID_NS
            runs = [
                replay(p, slots, truth, weights, variance, model, warm, horizon, capped)
                for capped in (False, True) for p in POLICIES
            ]
            matrix = np.column_stack([r[0] for r in runs])
            draws = bootstrap_daily_m1(matrix, ts, seed=SEED)
            means = matrix.mean(axis=0)
            base = dict(drop_retro4=int(drop4), stride=stride, period_s=stride * GRID_NS / NS,
                        common_cap_ticks=CAP, common_cap_s=CAP * stride * GRID_NS / NS,
                        scored_frames=len(ts), day_blocks=len(np.unique(ts // DAY_NS)), scope=EVIDENCE)
            pair_rows.extend(contrasts(matrix, draws, base))
            for index, (capped, offset) in enumerate(((False, 0), (True, len(POLICIES)))):
                order = sorted(POLICIES[:-1], key=lambda p: (means[offset + POLICIES.index(p)], p))
                for j, p in enumerate(POLICIES):
                    col = offset + j
                    if index == 0:
                        old = legacy.loc[(int(drop4), stride, p)]
                        diff = abs(float(means[col] - old.m1_ppm2))
                        assert old.scored_frames == len(ts) and diff <= 1e-12, (drop4, stride, p, diff)
                        worst_legacy_diff = max(diff, worst_legacy_diff)
                    lo, hi = np.percentile(draws[:, col], [2.5, 97.5])
                    _, _, stats, per_beam, max_gap, tail = runs[col]
                    row = dict(**base, capped=int(capped), policy=p, m1_ppm2=means[col],
                               deployable_rank=order.index(p) + 1 if p != 'ORACLE' else None,
                               m1_ci_low=lo, m1_ci_high=hi, **stats)
                    policy_rows.append(row)
                    for beam, counts, longest, remaining in zip(paths, per_beam.T, max_gap, tail):
                        beam_rows.append(dict(**base, capped=int(capped), policy=p, retro_id=int(beam),
                                              skipped_frame_deadlines=int(counts[0]),
                                              absent_path_deadlines=int(counts[1]),
                                              budget_deadlines=int(counts[2]),
                                              late_completed_visits=int(counts[3]),
                                              completed_revisits=int(counts[4]),
                                              longest_completed_ticks=int(longest),
                                              censored_tail_ticks=int(remaining)))
                print(f'drop4={int(drop4)} stride={stride} capped={int(capped)}: '
                      f'{len(ts):,} frames; M1 rank={", ".join(order)}', flush=True)
    print(f'PASS 64 W1 uncapped development cells reproduced; max M1 error={worst_legacy_diff:.3g}')
    for name, rows in [('cap_policy_dev.csv', policy_rows), ('cap_pair_dev.csv', pair_rows),
                       ('cap_coverage_by_beam_dev.csv', beam_rows)]:
        create_csv(OUT / name, rows)
    files = (Path(__file__), Path(__file__).with_name('mirico_m1.py'), Path(__file__).with_name('ou_age.py'),
             Path('analysis/mirico_decomp/summarize.py'), OUT / 'PROTOCOL_CAP_DEV.md',
             W1 / 'beam_params_dev.csv', W1 / 'm1_results_dev.csv')
    import os
    write_json(OUT / 'RUN_MANIFEST.json', dict(
        command=[sys.executable, '-B', *sys.argv], seed=SEED, draws=1000, common_cap_ticks=CAP,
        runtime_s=perf_counter() - tick, python=platform.python_version(), numpy=np.__version__,
        scipy=scipy.__version__, pandas=pd.__version__, only_development=True,
        start_utc=utc_label(START.value), stop_exclusive_utc=utc_label(VALIDATION.value),
        last_row_utc=utc_label(int(records.utc_ns.max())), unique_rows=len(records),
        threads={k: os.environ[k] for k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')},
        input_rows=inputs, files_sha256={p.name: sha(p) for p in files}, legacy_max_m1_delta=worst_legacy_diff))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('stage', choices=('test', 'run'))
    (test if cli.parse_args().stage == 'test' else run)()
