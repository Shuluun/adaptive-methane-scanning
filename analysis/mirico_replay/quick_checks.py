"""MIRICO release contrasts and wind-sector prediction on development/validation only."""

import argparse
import csv
from datetime import datetime, timezone
from hashlib import file_digest
import json
import os
from pathlib import Path
import platform
import sys

import numpy as np
import pandas as pd


SEED = 271828
BEAMS = 11
MIN_BEAMS = 9
EVENT_THRESHOLD_PPM = 0.3
DEV_STOP = np.datetime64("2021-08-01T00:00:00", "ns")
VAL_STOP = np.datetime64("2021-08-21T00:00:00", "ns")


def write_rows(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def release_check(starts, values, release_windows):
    with release_windows.open(encoding="utf-8-sig", newline="") as stream:
        windows = list(csv.DictReader(stream))
    eligible = np.isfinite(values).sum(axis=1) >= MIN_BEAMS
    residual = np.full_like(values, np.nan)
    residual[eligible] = values[eligible] - np.nanmedian(values[eligible], axis=1)[:, None]
    detail = []
    events = []
    for window in windows:
        core_start = np.datetime64(window["core_start"].removesuffix("Z"), "ns")
        core_end = np.datetime64(window["core_end"].removesuffix("Z"), "ns")
        background_start = core_start - np.timedelta64(40, "m")
        background_end = core_start - np.timedelta64(10, "m")
        core = eligible & (starts >= core_start) & (starts < core_end)
        background = eligible & (starts >= background_start) & (starts < background_end)
        if not core.any() or not background.any():
            raise ValueError(f"Release {window['event']} has an empty eligible window")
        stats = []
        for beam in range(BEAMS):
            core_values = residual[core, beam]
            background_values = residual[background, beam]
            core_count = int(np.isfinite(core_values).sum())
            background_count = int(np.isfinite(background_values).sum())
            core_mean = float(np.nanmean(core_values)) if core_count else None
            background_mean = float(np.nanmean(background_values)) if background_count else None
            delta = core_mean - background_mean if core_count and background_count else None
            stats.append({
                "event": window["event"],
                "split": "dev" if core_start < DEV_STOP else "val",
                "retro_id": beam,
                "core_start_utc": str(core_start),
                "core_end_utc": str(core_end),
                "background_start_utc": str(background_start),
                "background_end_utc": str(background_end),
                "n_core_frames": core_count,
                "n_background_frames": background_count,
                "mean_core_residual_ppm": core_mean,
                "mean_background_residual_ppm": background_mean,
                "increment_ppm": delta,
                "rank": None,
            })
        ranked = sorted(
            (row for row in stats if row["increment_ppm"] is not None),
            key=lambda row: (-row["increment_ppm"], row["retro_id"]),
        )
        if not ranked:
            raise ValueError(f"Release {window['event']} has no beam with both windows")
        for rank, row in enumerate(ranked, 1):
            row["rank"] = rank
        events.append({
            "event": window["event"],
            "split": stats[0]["split"],
            "n_core_frames": int(core.sum()),
            "n_background_frames": int(background.sum()),
            "n_comparable_beams": len(ranked),
            "top_retro_id": ranked[0]["retro_id"],
            "top_increment_ppm": ranked[0]["increment_ppm"],
            "retro_2_rank": stats[2]["rank"],
            "retro_2_increment_ppm": stats[2]["increment_ppm"],
        })
        detail.extend(stats)
    return detail, events


def wind_check(starts, values, baseline, wind_direction_deg):
    valid = np.isfinite(values) & np.isfinite(baseline)
    eligible = valid.sum(axis=1) >= MIN_BEAMS
    differences = np.where(valid, values - baseline, -np.inf)
    target = np.argmax(differences, axis=1)
    target_max = np.max(differences, axis=1)

    lagged_wind = np.concatenate(([np.nan], wind_direction_deg[:-1]))
    previous_eligible = np.concatenate(([False], eligible[:-1]))
    grid_contiguous = np.concatenate(([False], np.diff(starts) == np.timedelta64(121600, "ms")))
    common = eligible & previous_eligible & grid_contiguous & np.isfinite(lagged_wind)
    common &= target_max > EVENT_THRESHOLD_PPM
    sector = np.full(starts.size, -1, dtype=np.int8)
    finite_wind = np.isfinite(lagged_wind)
    sector[finite_wind] = np.floor((lagged_wind[finite_wind] + 11.25) / 22.5).astype(int) % 16
    is_dev = starts < DEV_STOP
    train = np.flatnonzero(common & is_dev)
    evaluate = np.flatnonzero(common & ~is_dev)
    if train.size == 0 or evaluate.size == 0:
        raise ValueError("Wind comparison needs common eligible development and validation frames")

    majority = int(np.bincount(target[train], minlength=BEAMS).argmax())
    mode_by_sector = np.full(16, majority, dtype=int)
    lookup = []
    for bin_id in range(16):
        selected = train[sector[train] == bin_id]
        if selected.size:
            mode_by_sector[bin_id] = np.bincount(target[selected], minlength=BEAMS).argmax()
        lookup.append({
            "sector": bin_id,
            "center_incoming_deg": 22.5 * bin_id,
            "n_dev": selected.size,
            "n_val": int((sector[evaluate] == bin_id).sum()),
            "predicted_retro_id": int(mode_by_sector[bin_id]),
            "uses_global_majority": int(selected.size == 0),
        })

    rng = np.random.default_rng(SEED)
    random_guess = np.array([rng.choice(np.flatnonzero(valid[index])) for index in evaluate])
    predictions = {
        "wind_lookup": mode_by_sector[sector[evaluate]],
        "persistence": target[evaluate - 1],
        "dev_majority": np.full(evaluate.size, majority),
        "random": random_guess,
    }
    metrics = []
    for name, prediction in predictions.items():
        hits = int((prediction == target[evaluate]).sum())
        metrics.append({
            "site": "MIRICO",
            "lead_s": 121.6,
            "method": name,
            "n_val": evaluate.size,
            "n_hits": hits,
            "top1_pct": 100 * hits / evaluate.size,
        })
    metrics += [
        {"site": "Chilbolton", "lead_s": 10, "method": "wind_lookup",
         "n_val": 21467, "n_hits": None, "top1_pct": 12.5},
        {"site": "Chilbolton", "lead_s": 10, "method": "persistence",
         "n_val": 21467, "n_hits": None, "top1_pct": 46.2},
    ]
    info = {
        "n_dev": int(train.size),
        "n_val": int(evaluate.size),
        "dev_majority_retro_id": majority,
        "random_expected_top1_pct": float(100 * np.mean(1 / valid[evaluate].sum(axis=1))),
        "validation_empty_sector_fallbacks": sum(row["n_val"] for row in lookup if row["uses_global_majority"]),
    }
    return metrics, lookup, info


def run_checks(starts, values, baseline, wind_direction_deg, release_windows, output, run_metadata):
    starts = np.asarray(starts, dtype="datetime64[ns]")
    expected_shape = (starts.size, BEAMS)
    if (values.shape != expected_shape or baseline.shape != expected_shape
            or wind_direction_deg.shape != starts.shape or starts.ndim != 1):
        raise ValueError("Inconsistent MIRICO grid, baseline, or wind shape")
    if (starts.size == 0 or starts.max() >= VAL_STOP
            or starts.min() < np.datetime64("2021-06-14")):
        raise ValueError("MIRICO checks accept only the specified development and validation dates")
    if np.any(np.diff(starts) <= np.timedelta64(0, "ns")):
        raise ValueError("MIRICO check frames must be sorted and unique")

    detail, events = release_check(starts, values, Path(release_windows))
    metrics, lookup, info = wind_check(starts, values, baseline, wind_direction_deg)
    output = Path(output)
    write_rows(output / "release_beam_increments.csv", detail)
    write_rows(output / "release_event_summary.csv", events)
    write_rows(output / "wind_top1.csv", metrics)
    write_rows(output / "wind_sector_lookup.csv", lookup)
    with (output / "quick_checks.json").open("x", encoding="utf-8") as stream:
        json.dump({
            "run": run_metadata,
            "release_events": events,
            "wind": metrics,
            "wind_support": info,
            "chilbolton_reference": {
                "report": "outputs/stfc_timescales_20261206_002/q2/REPORT.md",
                "comparison": "Nine leave-one-release-out evaluations, 10 s lead; different task and horizon.",
            },
        }, stream, indent=2)
        stream.write("\n")

    n_retro_2_first = sum(row["retro_2_rank"] == 1 for row in events)
    results = [(row["method"], row["top1_pct"]) for row in metrics if row["site"] == "MIRICO"]
    scores = dict(results)
    with (output / "QUICK_CHECKS.md").open("x", encoding="utf-8") as stream:
        stream.write(
            "# MIRICO 两项探索性核查\n\n"
            "## 四次受控释放\n\n"
            f"RETRO_ID 2 在 {n_retro_2_first}/{len(events)} 次释放中为最大增量光路。"
            "增量是每格扣除同格光路中位数后的核心窗均值减背景窗均值。"
            "背景用审计 CSV 各核心窗起点前 40–10 分钟，按 UTC 格起点划窗，"
            "只纳入至少 9 条光路的格。\n\n"
            "| 释放 | 分段 | 核心/背景合格格 | 最大增量光路 | 最大增量 (ppm) | RETRO_ID 2 增量 (ppm) | 其排名 |\n"
            "|---|---|---:|---:|---:|---:|---:|\n"
        )
        for row in events:
            retro_2_increment = row["retro_2_increment_ppm"]
            retro_2_display = "NA" if retro_2_increment is None else f"{retro_2_increment:+.3f}"
            stream.write(
                f"| {row['event']} | {row['split']} | {row['n_core_frames']}/{row['n_background_frames']} | "
                f"{row['top_retro_id']} | {row['top_increment_ppm']:+.3f} | {retro_2_display} | "
                f"{row['retro_2_rank']} |\n"
            )
        stream.write(
            "\nM03 的 10:50 UTC 背景起点与上一释放图示末端约 10:51 UTC 可能有短暂重叠。"
            "M04 的 8 月 3 日核心窗来自拟合图轴，阀门日志未公开。每光路结果含各窗有效格数。"
            " [释放窗及原始图出处](../stfc_timescales_20261206_001/mirico/DATA_AUDIT.md)"
            " · [逐光路增量](release_beam_increments.csv)\n\n"
            "## 风向对最高差分光路的预测\n\n"
            f"验证段 {info['n_val']:,} 个共同格中，风向查表命中 {scores['wind_lookup']:.1f}%，"
            f"上一格持续性 {scores['persistence']:.1f}%，开发段多数类 {scores['dev_majority']:.1f}%，"
            f"随机 {scores['random']:.1f}%（条件期望 {info['random_expected_top1_pct']:.1f}%）。"
            "Chilbolton 的 10 s 留一释放比较为风向 12.5%、持续性 46.2%。"
            "两处预测时距和抽样方式不同。"
            " [MIRICO 命中表](wind_top1.csv)"
            " · [Chilbolton Q2](../stfc_timescales_20261206_002/q2/REPORT.md)\n\n"
            "逐光路基线使用开发与验证划分内严格早于当前格的过去 3 日归档读数中位数。"
            "选出扣基线后的最高光路，只保留目标最高差分大于 0.3 ppm 的共同格。"
            "当前和前一格均须有至少 9 条光路能计算差分。"
            "查表用上一完成格的来向单位向量平均方向，按 16 个 22.5° 扇区在开发段取众数。"
            "扇区无开发样本时用开发全局众数。持续性使用上一格最高光路。"
            "固定猜测在目标格中缺席时计为未命中，随机在目标格有读数及基线的光路中等概率抽一条。"
            f"开发样本 {info['n_dev']:,} 格，验证的空扇区回退 {info['validation_empty_sector_fallbacks']:,} 格。"
            " [扇区查表](wind_sector_lookup.csv)\n"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frames", required=True, type=Path)
    parser.add_argument("--release-windows", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    files = [Path(__file__), args.frames, args.release_windows, args.output / "PROTOCOL_FAST.md"]
    digests = {}
    for path in files:
        with path.open("rb") as stream:
            digests[str(path)] = file_digest(stream, "sha256").hexdigest()
    run_metadata = {
        "recorded_utc": datetime.now(timezone.utc).isoformat(),
        "argv": sys.orig_argv,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "numeric_thread_env": {
            name: os.environ.get(name) for name in
            ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")
        },
        "workspace_git_state": "Root has no Git metadata",
        "sha256": digests,
        "seed": SEED,
        "development_utc": "[2021-06-14, 2021-08-01)",
        "validation_utc": "[2021-08-01, 2021-08-21)",
        "max_validated_frame_start_exclusive_utc": str(VAL_STOP),
        "straddling_frames": "Excluded via frame split labels",
    }

    with np.load(args.frames, allow_pickle=False) as frames:
        included = np.isin(frames["split"], ("dev", "val"))
        starts = frames["time_ns"][included].astype("datetime64[ns]")
        values = frames["ch4"][included]
        directions = frames["wind_deg"][included]

    vectors = np.deg2rad(directions)
    north = np.nansum(np.cos(vectors), axis=1)
    east = np.nansum(np.sin(vectors), axis=1)
    wind_direction_deg = np.where(
        np.hypot(east, north) > 1e-12,
        np.rad2deg(np.arctan2(east, north)) % 360,
        np.nan,
    )
    concentrations = pd.DataFrame(values, index=pd.DatetimeIndex(starts))
    baseline = concentrations.rolling("3D", closed="left").median().to_numpy()
    run_checks(starts, values, baseline, wind_direction_deg, args.release_windows, args.output, run_metadata)


if __name__ == "__main__":
    main()
