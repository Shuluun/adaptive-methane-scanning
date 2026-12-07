"""Build paired event profiles, audit source reductions, and write frozen predictions."""

import hashlib
import json
import platform
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import scipy

from scan_design import OUT, ROOT, GEOMETRIES, Profile, Timing, escape, exit_cdf, interval, score

sys.path.insert(0, str(ROOT / "analysis/stfc_timescales"))
from analyze import load_chilbolton, read_windows
from continue_wind import event_directions, grid_pairs, smooth_windows


SOURCE1 = ROOT / "outputs/stfc_timescales_20261206_001"
SOURCE2 = ROOT / "outputs/stfc_timescales_20261206_002"
ACF = SOURCE1 / "chilbolton/acf_by_event_path.csv"
TAU = SOURCE1 / "chilbolton/tau_by_event_path.csv"
WINDOWS = SOURCE1 / "chilbolton_release_windows.csv"
EXTRACTED = SOURCE1 / "chilbolton_extracted"
Q1 = SOURCE2 / "q1/wind_structure_function.csv"
Q5 = SOURCE2 / "q5/staleness_by_path_event.csv"
TIMING = SOURCE2 / "q3/native_timing.csv"
PERIODS = [7.67, 50., 60., 480.]
SEED = 271828
DRAWS = 2400


def log(message):
    print(message, flush=True)


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def age_integral(lags, acf, ages, tail=2.):
    x = np.r_[0, lags]
    y = 2 * (1 - np.clip(np.r_[1, acf], -1, 1))
    integrals = np.r_[0, np.cumsum(np.diff(x) * (y[:-1] + y[1:]) / 2)]
    limit = np.minimum(ages, x[-1])
    index = np.clip(np.searchsorted(x, limit, side="right") - 1, 0, len(x) - 2)
    delta = limit - x[index]
    integral = integrals[index] + delta * (y[index] + np.interp(limit, x, y)) / 2
    integral += tail * np.maximum(0, ages - x[-1])
    return np.divide(integral, ages, out=np.zeros_like(ages), where=ages > 0)


def weighted_medians(values, weights):
    """Exact medians for integer repetition weights, including even totals."""
    order = np.argsort(values, kind="stable")
    cumulative = np.cumsum(weights[:, order], axis=1)
    total = cumulative[:, -1]
    left = np.argmax(cumulative > ((total - 1) // 2)[:, None], axis=1)
    right = np.argmax(cumulative > (total // 2)[:, None], axis=1)
    return (values[order[left]] + values[order[right]]) / 2


def pooled_wind_medians(groups, counts):
    """Find exact order statistics without materializing repeated angle pairs."""
    sorted_groups = [np.sort(values) for values in groups]
    values = np.unique(np.concatenate(sorted_groups))
    prefix = np.column_stack([np.searchsorted(group, values, side="right") for group in sorted_groups])
    total = counts @ prefix[-1]
    if np.any(total == 0):
        raise ValueError("a resampled wind lag has no supported angle pairs")
    medians = []
    for rank in ((total - 1)//2, total//2):
        left = np.zeros(len(counts), dtype=int)
        right = np.full(len(counts), len(values) - 1)
        for _ in range(len(values).bit_length()):
            middle = (left + right) // 2
            cumulative = np.sum(prefix[middle] * counts, axis=1)
            take_right = cumulative <= rank
            left = np.where(take_right, middle + 1, left)
            right = np.where(take_right, right, middle)
        medians.append(values[left])
    return (medians[0] + medians[1]) / 2


def fit():
    acfs = pd.read_csv(ACF)
    tau = pd.read_csv(TAU)
    blocks = sorted(acfs.event.unique())
    windows = read_windows(WINDOWS)
    matched = windows.loc[windows.event.isin(blocks)]
    if not np.array_equal(matched.event, matched.block):
        raise ValueError("matched releases with non-identical block labels require grouped handling")
    counts = np.r_[np.ones((1, len(blocks)), dtype=int),
                   np.random.default_rng(SEED).multinomial(len(blocks), np.full(len(blocks), 1/len(blocks)), DRAWS)]
    ages = np.unique(np.r_[0, np.geomspace(.0001, 100000, 960), np.arange(5, 601, 5), PERIODS])
    wind_times = np.arange(0, 601, 5)

    archive = pd.read_csv(Q5)
    valid_periods = archive.period_s.isin(PERIODS)
    archive = archive.loc[valid_periods].set_index(["event", "path", "period_s"]).sort_index()
    q5_max_diff = 0.
    group_blocks, values, floors, ceilings = [], [], [], []
    for (event, path), group in acfs.groupby(["event", "path"]):
        group = group.sort_values("lag_s")
        x, y = group.lag_s.to_numpy(), group.acf.to_numpy()
        center = age_integral(x, y, ages)
        floor = age_integral(x, y, ages, tail=0.)
        ceiling = age_integral(x, y, ages, tail=4.)
        group_blocks.append(blocks.index(event))
        values.append(center)
        floors.append(floor)
        ceilings.append(ceiling)
        comparison = np.column_stack([c[np.searchsorted(ages, PERIODS)] for c in (floor, center, ceiling)])
        existing = archive.loc[(event, path), ["tail_lo", "estimate", "tail_hi"]].loc[PERIODS].to_numpy()
        q5_max_diff = max(q5_max_diff, np.abs(comparison - existing).max())
    if q5_max_diff > 1e-8:
        raise ValueError(f"Q5 mismatch: {q5_max_diff}")
    weights = counts[:, group_blocks]
    stale = np.column_stack([weighted_medians(column, weights) for column in np.asarray(values).T])
    half = tau.loc[(tau.threshold == "half") & np.isfinite(tau.hi_s)].copy()
    half["midpoint"] = (half.hi_s + half.lo_s) / 2
    half_time = weighted_medians(half.midpoint.to_numpy(), counts[:, [blocks.index(x) for x in half.event]])

    log(f"Q5 checked across {len(values)} path-event groups; reconstructing Q1 from existing local archive")
    directions, _ = event_directions(load_chilbolton(EXTRACTED), windows, False, 5)
    direction_by_event = {event: direction for event, _, _, direction, _ in directions}
    published = pd.read_csv(Q1)
    published = published.loc[(published.site == "chilbolton") & (published.width_s == 5)].set_index("lag_s")
    medians = [np.zeros(len(counts))]
    q1_max_diff = 0.
    p90_comparisons = {}
    for lag in wind_times[1:]:
        groups = {event: grid_pairs(direction, lag // 5) for event, direction in direction_by_event.items()}
        full_values = np.concatenate(list(groups.values()))
        q1_max_diff = max(q1_max_diff, abs(np.median(full_values) - published.loc[lag, "median_deg"]))
        medians.append(pooled_wind_medians([groups[event] for event in blocks], counts))
        if lag in (5, 50, 60, 480, 600):
            pooled = np.concatenate([groups[event] for event in blocks])
            p90_comparisons[str(lag)] = {
                "empirical_median_deg": float(np.median(pooled)),
                "empirical_P90_deg": float(np.quantile(pooled, .9)),
                "raw_gaussian_P90_deg": float(np.median(pooled) * 1.64485363 / .67448975),
            }
    if q1_max_diff > 1e-5:
        raise ValueError(f"Q1 mismatch: {q1_max_diff}")
    clock = (np.maximum.accumulate(np.column_stack(medians), axis=1) / .67448975)**2
    point = Profile(ages, stale[0], wind_times, clock[0], half_time[0])
    draws = Profile(ages, stale[1:], wind_times, clock[1:], half_time[1:])
    wind_check = []
    for t in [7.67, 50, 60, 120, 300, 480]:
        groups = [
            smooth_windows(direction, 5, t, tail)
            for event, _, _, direction, tail in directions if event in blocks
        ]
        observed = np.concatenate([group[:, 1] for group in groups])
        wind_check.append({
            "window_s": t, "matched_windows": len(observed),
            "observed_first_exit_by_end": float(np.mean(observed > 22.5)),
            "model_first_exit_by_end": float(exit_cdf(np.asarray(point.variance(t)), 22.5)),
            "model_random_phase_escaped": float(escape(point, t, 1., 45., 1.)),
        })
    np.savez_compressed(
        OUT / "paired_profiles.npz", age_grid=ages, stale=stale, wind_grid=wind_times, clock=clock,
        half_time=half_time, tail_floor=np.median(floors, axis=0), tail_ceiling=np.median(ceilings, axis=0),
        release_counts=counts, release_blocks=np.asarray(blocks),
    )
    pd.DataFrame(wind_check).to_csv(OUT / "wind_first_exit_check.csv", index=False)
    inputs = [
        ACF, TAU, WINDOWS, Q1, Q5, TIMING, OUT / "MODEL.md", Path(__file__),
        ROOT / "analysis/scan_design/scan_design.py",
        ROOT / "analysis/stfc_timescales/analyze.py",
        ROOT / "analysis/stfc_timescales/continue_wind.py",
        ROOT / "analysis/stfc_timescales/chilbolton.py",
        ROOT / "analysis/stfc_timescales/mirico.py",
        ROOT / "reports/codex_plan_sprint2_review_20261206/CODEX_PLAN_ZH.md",
        ROOT / "workspaces/squishy_sensor/Simulation/GasLeakScene/README.md",
        ROOT / "workspaces/squishy_sensor/Simulation/GasLeakScene/experiments/policy_scan/FIXED_VS_ROI_PROTOCOL.md",
        ROOT / "workspaces/adaptive_vs_fixed_20261124/PlumeScanner/docs/studies/adaptive-vs-fixed/DECLARATION.md",
    ]
    metadata = {
        "command": [sys.executable, *sys.argv], "python": platform.python_version(),
        "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__,
        "matplotlib": matplotlib.__version__, "draws": DRAWS, "seed": SEED,
        "blocks": blocks, "acf_groups": len(values), "half_time_s": float(half_time[0]),
        "half_time_ci_s": interval(half_time[1:]), "half_time_finite_groups": len(half),
        "Q5_max_abs_difference_at_four_periods": q5_max_diff, "Q1_max_published_median_difference_deg": q1_max_diff,
        "wind_tail_shape_check": p90_comparisons,
        "sha256": {str(path.resolve().relative_to(ROOT)): sha(path) for path in inputs},
        "extracted_source_sha256": {
            str(path.relative_to(ROOT)): sha(path) for path in sorted(EXTRACTED.glob("*/*/*"))
            if path.is_file() and not path.is_symlink()
        },
    }
    (OUT / "FIT_RUN.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return point, draws


def prediction_row(point, draws, timing, fraction, k, *, q=.50, rescale=False, local_points=None):
    gain, exited = score(point, timing, fraction, k, GEOMETRIES["middle"], q=q,
                         rescale=rescale, local_points=local_points)
    sample, sample_exit = score(draws, timing, fraction, k, GEOMETRIES["middle"], q=q,
                                paired=True, rescale=rescale, local_points=local_points)
    return float(gain), float(exited), sample, sample_exit


def fmt(gain, draws):
    lo, hi = interval(draws)
    return f"{gain:+.2%} [{lo:+.2%}, {hi:+.2%}]"


def write_predictions(point, draws):
    timing_rows = pd.read_csv(TIMING)
    lines = [
        "# 一致性检验的预期结果",
        "",
        "按已锁定 MODEL.md 计算。任务陈述与启动状态含已知结果。这是先锁定模型输出再读取得分表的追溯记录，三项均属于一致性检验。括号为配对释放重抽样 95% 区间。",
        "",
        "## STFC Q3 光路轮巡",
        "",
        "| T（s） | 释放数 | 路数 | K | 模型相对误差 G |",
        "|---:|---:|---:|---:|---:|",
    ]
    rows = []
    for period in PERIODS:
        counts = timing_rows.loc[timing_rows.period_s == period].groupby("event").path.nunique()
        gains, samples, ks = [], [], set()
        for n in counts:
            fraction = 2/n
            k = int(np.floor(1/fraction))
            ks.add(k)
            gain, _, sample, _ = prediction_row(
                point, draws, Timing(n, period/n, 0, 1200), fraction, k, q=0,
            )
            gains.append(gain)
            samples.append(sample)
        gain, sample = np.mean(gains), np.mean(samples, axis=0)
        n_label = "/".join(map(str, sorted(set(counts))))
        lines.append(f"| {period:g} | {len(counts)} | {n_label} | {sorted(ks)} | {fmt(gain, sample)} |")
        rows.append(dict(source="STFC", key=f"{period:g}", G=gain, G_lo=interval(sample)[0], G_hi=interval(sample)[1]))
    lines += [
        "",
        "重点两条光路与固定 K 表示 P-last 的软调度与 2T 年龄上限。7.67 s 为档案分辨率诊断。",
        "",
        "## GasLeakScene",
        "",
        "| d（s） | 全扫（s） | 首次 ROI 决策最早（s） | 完成首个局部确认最早（s） | 预算内首次确认 | G | p·P_esc |",
        "|---:|---:|---:|---:|---|---:|---:|",
    ]
    for dwell in [.01, .05, .10]:
        timing = Timing(768, dwell, .225, 192.)
        decision = 3*timing.full + .025
        confirm = decision + 3*432*dwell + .220
        status = "至少一次机会" if confirm <= 192 else "首次 ROI 决策亦越过预算"
        gain, escaped, sample, sample_exit = prediction_row(point, draws, timing, .16, 1, local_points=432)
        model = fmt(gain, sample) if confirm <= 192 else "调度不可执行"
        risk = fmt(escaped, sample_exit).replace("+", "") if confirm <= 192 else "—"
        lines.append(f"| {dwell:.2f} | {timing.full:.2f} | {decision:.3f} | {confirm:.3f} | {status} | {model} | {risk} |")
        rows.append(dict(source="Gas", key=f"{dwell:.2f}", decision_s=decision, confirmation_s=confirm,
                         G=gain if confirm <= 192 else np.nan, G_lo=interval(sample)[0] if confirm <= 192 else np.nan,
                         G_hi=interval(sample)[1] if confirm <= 192 else np.nan,
                         escaped=escaped if confirm <= 192 else np.nan))
    lines += [
        "",
        "0.05 s 只剩约 11.76 s，无法再做一次三幅细扫，0.10 s 为决策级硬门槛。0.01 s 下可把搜索后的观测集中到一个区域，同时仍可能因位置选择与羽流漂移丢失；模型对首次真确认的秒数、漏检计数和 N−F 显著性没有定量预测。F 为 tile 轮巡。",
        "",
        "## PlumeScanner 开发集",
        "",
        f"STFC 半相关实测区间中点中位数 {point.half_time:.2f} s，配对区间 [{interval(draws.half_time)[0]:.2f}, {interval(draws.half_time)[1]:.2f}] s。ACF 查表年龄乘此值/6 s，风向维持物理秒。",
        "",
        "| 名义 r | 名义全扫（s） | 编译起始/重复（s） | P3 代理 K | P3 G | P4 代理 K | P4 G |",
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r, first, repeat in [(0.25, 1.526, 1.598), (1., 6.105, 6.391), (4., 24.418, 25.564)]:
        full = r*6
        roi = .25*full
        k3 = 3 if first + 3*roi + repeat <= 60 else np.inf
        f4 = .25 if first + roi + repeat + 5 <= 60 and roi <= 12 else 1.
        timing = Timing(640, full/640, 0, 60)
        g3, _, samples3, _ = prediction_row(point, draws, timing, .25, k3, rescale=True)
        g4, _, samples4, _ = prediction_row(point, draws, timing, f4, 1, rescale=True)
        pk3 = str(k3) if np.isfinite(k3) else "∞"
        pk4 = "1" if f4 < 1 else "固定回退"
        lines.append(f"| {r:g} | {full:g} | {first:.3f} / {repeat:.3f} | {pk3} | {fmt(g3, samples3)} | {pk4} | {fmt(g4, samples4)} |")
        for policy, g, sample in [("P3", g3, samples3), ("P4", g4, samples4)]:
            rows.append(dict(source="Plume", key=f"{r:g}/{policy}", G=g, G_lo=interval(sample)[0], G_hi=interval(sample)[1]))
    lines.extend(["", "比较顺序按 r=.25、1、4 逐档与等场景×宽度格中位对照，锁定上述局部面积、保底及已编译的时间口径。"])
    target = OUT / "PREDICTIONS.md"
    with target.open("x", encoding="utf-8", newline="\n") as output:
        output.write("\n".join(lines) + "\n")
    pd.DataFrame(rows).to_csv(OUT / "predictions.csv", index=False)
    log(f"PREDICTIONS.md SHA-256 {sha(target)}")


if __name__ == "__main__":
    write_predictions(*fit())
