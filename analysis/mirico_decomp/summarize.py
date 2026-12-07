"""Frame-weighted MIRICO estimates with paired UTC-day resampling."""

import csv
from pathlib import Path

import numpy as np


POLICIES = ("RR", "WFIX", "MIX", "MIXW", "SV", "ORACLE")
ADAPTIVE_POLICIES = ("MIX", "MIXW", "SV")
BOOTSTRAP_REPS = 1_000
SEED = 271828
DAY_NS = 86_400_000_000_000
EVIDENCE_SCOPE = "exploratory; validation segment previously inspected"


def bootstrap_daily_m1(m1, grid_utc_ns, seed=SEED):
    """Resample one common array of paired UTC-day indices for all policies.

    `m1` is one row per scored grid and one column per policy. Dividing the
    resampled daily sums by the resampled frame count retains frame weighting.
    """
    days, day_index = np.unique(grid_utc_ns // DAY_NS, return_inverse=True)
    frame_count = np.bincount(day_index)
    daily_m1_sum = np.zeros((len(days), m1.shape[1]), dtype=np.float64)
    np.add.at(daily_m1_sum, day_index, m1)
    sampled_days = np.random.default_rng(seed).integers(
        0, len(days), size=(BOOTSTRAP_REPS, len(days))
    )
    replicate_m1_sum = daily_m1_sum[sampled_days].sum(axis=1)
    replicate_frame_count = frame_count[sampled_days].sum(axis=1)
    return replicate_m1_sum / replicate_frame_count[:, None]


def _ratio(numerator, denominator):
    numerator, denominator = np.broadcast_arrays(numerator, denominator)
    return np.divide(
        numerator,
        denominator,
        out=np.full(numerator.shape, np.nan, dtype=np.float64),
        where=denominator != 0,
    )


def _interval(values):
    finite = values[np.isfinite(values)]
    if len(finite) == 0:
        return None, None
    return tuple(np.percentile(finite, [2.5, 97.5]))


def _improvement(values, policy, baseline):
    return 100 * (1 - _ratio(values[policy], values[baseline]))


def _headroom(values, adaptive_policy):
    return 100 * _ratio(
        values[adaptive_policy] - values["ORACLE"], values["RR"] - values["ORACLE"]
    )


def _with_interval(column, estimate, replicates):
    ci_low, ci_high = _interval(replicates)
    return {
        column: float(estimate),
        f"{column}_ci_low": ci_low,
        f"{column}_ci_high": ci_high,
    }


def _summarize_case(case):
    times = np.asarray(case["grid_utc_ns"], dtype=np.int64)
    dev = np.asarray(case["is_dev"], dtype=bool)
    metrics = case["metrics"]
    m1 = np.column_stack([metrics[policy]["m1"] for policy in POLICIES])
    hot_total = np.asarray(metrics["RR"]["hot_total"])
    if times.ndim != 1 or not np.all(np.diff(times) > 0):
        raise ValueError("Scored MIRICO grid times must be strictly increasing")
    if dev.shape != times.shape or m1.shape[0] != len(times) or hot_total.shape != times.shape:
        raise ValueError("MIRICO metrics must share one scored grid index")
    if not np.any(dev) or not np.any(~dev) or np.any(np.diff(dev.astype(int)) > 0):
        raise ValueError("Expected nonempty development followed by validation frames")
    if not np.isfinite(m1).all() or (m1 < 0).any():
        raise ValueError("MIRICO M1 per frame must be finite and nonnegative")

    hot_hits = {}
    for policy in POLICIES:
        if not np.array_equal(hot_total, metrics[policy]["hot_total"]):
            raise ValueError(f"Unpaired MIRICO hotspot masks for {policy}")
        hits = np.asarray(metrics[policy]["hot_hits"])
        if hits.shape != hot_total.shape or (hits < 0).any() or (hits > hot_total).any():
            raise ValueError(f"Invalid MIRICO hotspot counts for {policy}")
        hot_hits[policy] = hits

    dev_m1 = dict(zip(POLICIES, m1[dev].mean(axis=0)))
    val_m1 = dict(zip(POLICIES, m1[~dev].mean(axis=0)))
    winner = min(ADAPTIVE_POLICIES, key=dev_m1.__getitem__)
    if winner != case['development_winner']:
        raise ValueError('Development strategy lock disagrees with the independently aggregated dev scores')
    val_draws = dict(zip(POLICIES, bootstrap_daily_m1(m1[~dev], times[~dev]).T))
    base = {
        "drop_retro4": int(case["drop_retro4"]),
        "stride": case["stride"],
        "period_s": case["period_s"],
        "budget_k": 3,
        "estimator": "E0",
        "evidence_scope": EVIDENCE_SCOPE,
    }
    dev_rows = _policy_rows(base, "development", times[dev], dev_m1, hot_hits, hot_total, dev, winner)
    val_rows = _policy_rows(
        base, "validation", times[~dev], val_m1, hot_hits, hot_total, ~dev, winner, val_draws
    )
    return base, dev_rows, val_rows, winner, val_m1, val_draws


def _policy_rows(base, split, times, m1, hot_hits, hot_total, scoring_mask, winner, draws=None):
    denominator = int(hot_total[scoring_mask].sum())
    n_days = len(np.unique(times // DAY_NS))
    rows = []
    for policy in POLICIES:
        if split == 'validation' and policy in ADAPTIVE_POLICIES and policy != winner:
            continue
        hits = int(hot_hits[policy][scoring_mask].sum())
        row = {
            **base,
            "split": split,
            "policy": policy,
            "selected_adaptive": int(policy == winner),
            "n_frames": len(times),
            "n_utc_days": n_days,
            "m1_ppm2": m1[policy],
            "m1_improvement_rr_pct": float(_improvement(m1, policy, "RR")),
            "m2_hotspot_hits": hits,
            "m2_hotspot_total": denominator,
            "m2_hotspot_coverage": hits / denominator if denominator else None,
        }
        if draws is not None:
            row.update(_with_interval("m1_improvement_rr_pct", row["m1_improvement_rr_pct"],
                                      _improvement(draws, policy, "RR")))
        rows.append(row)
    return rows


def _decomposition(base, affected, winner, m1, draws, full_winner):
    row = {
        **base,
        "adaptive_policy": winner,
        "full_path_adaptive_policy": full_winner,
        "n_frames": affected[0]["n_frames"],
        "n_utc_days": affected[0]["n_utc_days"],
        "bootstrap_reps": BOOTSTRAP_REPS,
        "bootstrap_seed": SEED,
        "rr_m1_ppm2": m1["RR"],
        "wfix_m1_ppm2": m1["WFIX"],
        "adaptive_m1_ppm2": m1[winner],
        "oracle_m1_ppm2": m1["ORACLE"],
        "fixed_full_winner_m1_ppm2": m1[full_winner],
        "headroom_interpretable": int(m1["RR"] > m1["ORACLE"]),
    }
    comparisons = (
        ("static_improvement_pct", "WFIX", "RR"),
        ("adaptive_improvement_pct", winner, "WFIX"),
        ("combined_improvement_pct", winner, "RR"),
        ("oracle_improvement_pct", "ORACLE", "RR"),
        ("fixed_full_winner_adaptive_improvement_pct", full_winner, "WFIX"),
    )
    for column, policy, baseline in comparisons:
        row.update(_with_interval(column, _improvement(m1, policy, baseline),
                                  _improvement(draws, policy, baseline)))
    row.update(_with_interval("unrealized_headroom_pct", _headroom(m1, winner),
                              _headroom(draws, winner)))
    return row


def _primary(base, n_frames, n_days, winner, m1, draws, full_winner):
    if base["stride"] != 1:
        return []
    drop_retro4 = bool(base["drop_retro4"])
    comparisons = [("static", "WFIX", "RR"), ("adaptive", winner, "WFIX")]
    if drop_retro4 and winner != full_winner:
        comparisons.append(("fixed_primary_adaptive", full_winner, "WFIX"))
    rows = []
    for comparison, policy, baseline in comparisons:
        point = float(_improvement(m1, policy, baseline))
        ci_low, ci_high = _interval(_improvement(draws, policy, baseline))
        interpretation = ""
        if comparison == "adaptive" and not drop_retro4 and ci_low is not None:
            if point < 5 or ci_low <= 0 <= ci_high:
                interpretation = "limited_increment_vs_wfix"
            elif point >= 5 and ci_low > 0:
                interpretation = "independent_increment_vs_wfix"
        rows.append({
            **base,
            "comparison_scope": "sensitivity" if drop_retro4 else "primary",
            "comparison": comparison,
            "policy": policy,
            "baseline": baseline,
            "policy_m1_ppm2": m1[policy],
            "baseline_m1_ppm2": m1[baseline],
            "n_frames": n_frames,
            "n_utc_days": n_days,
            "improvement_pct": point,
            "ci_low": ci_low,
            "ci_high": ci_high,
            "bootstrap_reps": BOOTSTRAP_REPS,
            "bootstrap_seed": SEED,
            "prespecified_interpretation": interpretation,
        })
    return rows


def _write_csv(path, rows):
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                key: None if isinstance(value, (float, np.floating)) and not np.isfinite(value) else value
                for key, value in row.items()
            })


def emit_tables(output: Path, cases: list[dict]):
    """Write the four frozen outputs from paired scoring rows in memory."""
    ordered_cases = sorted(cases, key=lambda case: (case["drop_retro4"], case["stride"]))
    summaries = [_summarize_case(case) for case in ordered_cases]
    full_winners = {
        base["stride"]: winner for base, _, _, winner, _, _ in summaries if not base["drop_retro4"]
    }
    dev_rows, val_rows, decomposition_rows, primary_rows = [], [], [], []
    for base, dev, val, winner, m1, draws in summaries:
        full_winner = full_winners[base["stride"]]
        dev_rows.extend(dev)
        val_rows.extend(val)
        decomposition_rows.append(_decomposition(base, val, winner, m1, draws, full_winner))
        primary_rows.extend(_primary(base, val[0]["n_frames"], val[0]["n_utc_days"], winner,
                                     m1, draws, full_winner))
    _write_csv(output / "mirico_results_dev.csv", dev_rows)
    _write_csv(output / "mirico_results_val.csv", val_rows)
    _write_csv(output / "mirico_decomp_val.csv", decomposition_rows)
    _write_csv(output / "mirico_primary_val.csv", primary_rows)
