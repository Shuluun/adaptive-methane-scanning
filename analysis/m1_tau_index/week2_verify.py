"""Second implementation of the three primary policies at 121.6 seconds."""

import math

import numpy as np


GRID_NS = 121_600_000_000
K = 3
H = 8
METHODS = ('WFIX', 'W-greedy', 'W-whittle')


def independent_frames(rows, anchor, start, stop):
    frames = {}
    for time, ray, value in zip(rows.utc_ns, rows.RETRO_ID, rows.CH4_CONC_PPM):
        slot, _ = divmod(int(time) - anchor, GRID_NS)
        left = anchor + slot * GRID_NS
        if start <= left and left + GRID_NS <= stop:
            frames.setdefault(slot, {}).setdefault(int(ray), float(value))
    return [(slot, vals) for slot, vals in sorted(frames.items()) if len(vals) >= 9]


def renewal_indices(variance, tau):
    """Analytic average-cost Whittle index, calculated without the subsidy solver."""
    count = max(1, math.ceil(math.log(100) * tau / 121.6))
    result = []
    past = 0.
    for age in range(1, count + 1):
        loss = -2 * variance * math.expm1(-age * 121.6 / tau)
        result.append(age * loss - past)
        past += loss
    return result


def protect(order, ages):
    kept = []
    deadlines = {i: H - age for i, age in enumerate(ages)}
    for offset in range(4):
        due = {i for i, deadline in deadlines.items() if deadline <= offset}
        deficit = len(due.difference(kept)) - K * offset
        if deficit <= 0:
            continue
        options = [i for i in order if i in due and i not in kept]
        remaining = K - len(kept)
        if deficit > remaining:
            options = sorted(options, key=deadlines.__getitem__)
        kept += options[:min(deficit, remaining)]
    return (kept + [i for i in order if i not in kept])[:K]


def independently_replay(frames, params, policy, capped):
    weights = params.wfix_weight_ppm.tolist()
    variances = params.sigma2_ppm2.tolist()
    tau = params.tau_model_s.tolist()
    indices = [renewal_indices(var, t) for var, t in zip(variances, tau)]
    value_memory, last = {}, {}
    passes = [0.] * len(weights)
    pointer, residual = 0, []
    scored_slots = []
    for slot, now in frames:
        warming = len(value_memory) < len(weights)
        if warming:
            chosen = []
            while len(chosen) < K:
                if pointer in now:
                    chosen.append(pointer)
                pointer = (pointer + 1) % len(weights)
        else:
            ages = [slot - last[i] for i in range(len(weights))]
            if policy == 'WFIX':
                order = sorted(now, key=lambda i: (passes[i], i))
            elif policy == 'W-greedy':
                order = sorted(now, key=lambda i: (2 * variances[i] * math.expm1(-ages[i] * 121.6 / tau[i]), i))
            else:
                order = sorted(now, key=lambda i: (-indices[i][min(ages[i], len(indices[i])) - 1], i))
            chosen = protect(order, ages) if capped else order[:K]
            loss = math.fsum((value_memory[i] - x) ** 2 for i, x in now.items() if i not in chosen)
            residual.append(loss / len(now))
            scored_slots.append(slot)
            if policy == 'WFIX':
                for i in chosen:
                    passes[i] += 1 / weights[i]
        if len(set(chosen)) != K or any(i not in now for i in chosen):
            raise AssertionError('Independent replay did not make three distinct available visits')
        for i in chosen:
            value_memory[i] = now[i]
            last[i] = slot
    return np.array(scored_slots, dtype=np.int64), math.fsum(residual) / len(residual)


def verify(rows, anchor, start, stop, parameters, main_slots, main):
    frames = independent_frames(rows, anchor, start, stop)
    outputs = []
    for capped in (0, 1):
        for policy in METHODS:
            slots, result = independently_replay(frames, parameters, policy, capped)
            reference = float(main[capped, policy])
            if not np.array_equal(slots, main_slots) or not math.isclose(result, reference, abs_tol=1e-12, rel_tol=1e-10):
                raise AssertionError(f'Independent score mismatch for {policy}, capped={capped}: {result} vs {reference}')
            outputs.append(dict(capped=capped, policy=policy, scored_frames=len(slots),
                                m1_reference_ppm2=reference, m1_independent_ppm2=result,
                                absolute_difference_ppm2=abs(result - reference), passed=1))
    return outputs
