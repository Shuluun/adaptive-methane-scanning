"""Separate instantaneous excursions from block-averaged wind direction changes."""

import argparse
import hashlib
import json
import platform
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analyze import GOLD, GREY, N_BOOT, SEED, block_counts, load_chilbolton, read_windows, select_time, wind_series
from mirico import load_mirico


ANCHOR = "1970-01-01T00:00:00Z"
WIDTHS = (5, 10)
LAGS = tuple(range(5, 601, 5))
WINDOWS = (7.67, 50, 60, 120, 300, 480)
QUANTILES = np.array([0.50, 0.75, 0.90])
SUMMARY_NAMES = ("median", "p75", "p90")
THRESHOLD = 22.5
SIM_DRIFT_PERIOD = 180.0
NS_PER_S = 1_000_000_000
VECTOR_COLS = ["wind_x_ms", "wind_y_ms"]
INSTANT_LABEL = "瞬时偏移（含湍流，依赖采样密度）"


def utc_ns(timestamp):
    stamp = pd.Timestamp(timestamp)
    if stamp.tzinfo is not None:
        stamp = stamp.tz_convert("UTC").tz_localize(None)
    return stamp.value


def causal_wind_blocks(rows, width_s, *, anchor=ANCHOR, start=None, through=None, min_vectors=3):
    """Return an absolute UTC grid of [left, right) vector means at right edges.

    `start` bounds block left edges and `through` bounds right edges. Neither
    gap filling nor extrapolation is applied. Rows at the right edge belong to
    the next block. Collapse any equal timestamps before counting observations.
    A causal consumer can take the last completed grid row, treating its NaN
    direction as missing. A caller supplies acquisition timestamps as `time`.
    """
    width = round(width_s * NS_PER_S)
    if width <= 0 or min_vectors < 1:
        raise ValueError("Use a positive block width and minimum observation count")
    anchor_ns = utc_ns(anchor)
    data = rows.loc[:, ["time", *VECTOR_COLS]].copy()
    data["time"] = pd.to_datetime(data.time, utc=True).dt.tz_localize(None).astype("datetime64[ns]")
    data = data.loc[data.time.notna() & np.isfinite(data[VECTOR_COLS]).all(axis=1)]
    data = data.groupby("time", as_index=False)[VECTOR_COLS].mean()
    time_ns = data.time.astype("int64").to_numpy()
    if not len(time_ns) and (start is None or through is None):
        return pd.DataFrame({"time": pd.Series(dtype="datetime64[ns]"),
                             "wind_x_ms": pd.Series(dtype=float), "wind_y_ms": pd.Series(dtype=float),
                             "direction_deg": pd.Series(dtype=float), "n_vectors": pd.Series(dtype=int)})

    if start is None:
        first_bin = (time_ns[0] - anchor_ns) // width
    else:
        first_bin = -((anchor_ns - utc_ns(start)) // width)
    limit = time_ns[-1] if through is None else utc_ns(through)
    stop_bin = (limit - anchor_ns) // width
    bin_index = pd.RangeIndex(first_bin, max(first_bin, stop_bin), name="bin")
    raw_bin = (time_ns - anchor_ns) // width
    grouped = data.groupby(raw_bin)[VECTOR_COLS]
    result = grouped.mean().reindex(bin_index)
    result["n_vectors"] = grouped.size().reindex(bin_index, fill_value=0)
    speed = np.hypot(result.wind_x_ms, result.wind_y_ms)
    valid = (result.n_vectors >= min_vectors) & (speed > 1e-12)
    result.loc[~valid, VECTOR_COLS] = np.nan
    result["direction_deg"] = np.degrees(np.arctan2(result.wind_y_ms, result.wind_x_ms)) % 360
    result.insert(0, "time", pd.to_datetime(anchor_ns + (bin_index.to_numpy() + 1) * width, unit="ns"))
    return result.reset_index(drop=True)


def absolute_turn(angle_a, angle_b):
    return np.abs((angle_b - angle_a + 180) % 360 - 180)


def phase_mean_turn(lag_s):
    """Analytic mean absolute difference of the unfiltered WindDrift sinusoid."""
    return 4 * THRESHOLD / np.pi * np.abs(np.sin(np.pi * np.asarray(lag_s) / SIM_DRIFT_PERIOD))


def grid_pairs(direction, step):
    if step < 1 or step >= len(direction):
        return np.empty(0)
    change = absolute_turn(direction[:-step], direction[step:])
    return change[np.isfinite(change)]


def bootstrap_quantiles(values, memberships, draws):
    """Exact linear empirical quantiles of all block resamples via rank lookup."""
    quantiles = np.quantile(values, QUANTILES)
    order = np.argsort(values, kind="stable")
    sorted_values = values[order]
    labels = memberships[order]
    prefix = np.cumsum(labels[:, None] == np.arange(draws.shape[1]), axis=0, dtype=np.int32)
    size = draws @ prefix[-1]
    valid = size > 0
    if np.unique(memberships).size < 2 or not valid.any():
        return quantiles, np.full((2, len(QUANTILES)), np.nan), float(valid.mean())

    valid_draws = draws[valid].astype(np.int32, copy=False)
    fractional_rank = (size[valid, None] - 1) * QUANTILES
    low_rank = np.floor(fractional_rank).astype(np.int32)
    high_rank = np.ceil(fractional_rank).astype(np.int32)
    target = np.stack([low_rank, high_rank], axis=-1).reshape(len(valid_draws), -1)
    target = target + 1  # ranks into one-based cumulative weights
    left = np.zeros_like(target)
    right = np.full_like(target, len(sorted_values) - 1)
    while (left < right).any():
        mid = (left + right) // 2
        counts = np.einsum("dqb,db->dq", prefix[mid], valid_draws, dtype=np.int32)
        on_left = counts >= target
        right = np.where(on_left, mid, right)
        left = np.where(on_left, left, mid + 1)
    indexed = sorted_values[left].reshape(len(valid_draws), len(QUANTILES), 2)
    delta = fractional_rank - low_rank
    result = indexed[..., 0] + delta * (indexed[..., 1] - indexed[..., 0])
    return quantiles, np.quantile(result, [.025, .975], axis=0), float(valid.mean())


def smooth_windows(direction, width_s, window_s, tail_s):
    """Use every full contiguous grid segment whose edge span fits the scan."""
    steps = int(window_s // width_s)
    if steps < 1 or steps >= len(direction):
        return np.empty((0, 3))
    paths = np.lib.stride_tricks.sliding_window_view(direction, steps + 1)
    if window_s - steps * width_s > tail_s:
        paths = paths[:-1]
    paths = paths[np.isfinite(paths).all(axis=1)]
    turns = absolute_turn(paths[:, :1], paths)
    circle = np.radians(paths)
    resultant = np.hypot(np.cos(circle).mean(axis=1), np.sin(circle).mean(axis=1))
    circular_sd = np.degrees(np.sqrt(-2 * np.log(np.clip(resultant, 1e-15, 1))))
    return np.column_stack([turns[:, -1], turns.max(axis=1), circular_sd])


def event_directions(observations, windows, mirico, width_s):
    directions, coverage = [], []
    for window in windows.itertuples(index=False):
        source = observations if mirico else observations.loc[observations.event == window.event]
        core = select_time(source, window.core_start, window.core_end)
        filtered, _, _ = wind_series(core, mirico, True)
        smoothed = causal_wind_blocks(filtered, width_s, start=window.core_start, through=window.core_end)
        degrees = smoothed.direction_deg.to_numpy()
        block = window.event if mirico else window.block
        tail_s = (window.core_end - smoothed.time.iloc[-1]).total_seconds() if len(smoothed) else 0.
        directions.append((window.event, window.date, block, degrees, tail_s))
        coverage.append(dict(event=window.event, date=window.date, block=block, width_s=width_s,
                             n_input_vectors=len(filtered), n_full_blocks=len(degrees),
                             n_valid_blocks=int(np.isfinite(degrees).sum()),
                             max_vectors_per_block=int(smoothed.n_vectors.max()) if len(smoothed) else 0))
    return directions, coverage


def summarize_structure(site, width_s, directions):
    blocks = list(dict.fromkeys(block for _, _, block, _, _ in directions))
    draws = block_counts(blocks)
    rows = []
    for lag in LAGS:
        paired = [(day, block, grid_pairs(direction, lag // width_s))
                  for _, day, block, direction, _ in directions if lag % width_s == 0]
        paired = [(day, block, values) for day, block, values in paired if len(values)]
        row = dict(site=site, width_s=width_s, lag_s=lag, n_pairs=0, n_blocks=0, n_days=0,
                   bootstrap_valid_fraction=0., sim_random_phase_mean_deg=phase_mean_turn(lag).item(),
                   status="off_grid" if lag % width_s else "no_supported_pairs")
        for name in SUMMARY_NAMES:
            row.update({f"{name}_deg": np.nan, f"{name}_lo95_deg": np.nan, f"{name}_hi95_deg": np.nan})
        if paired:
            values = np.concatenate([values for _, _, values in paired])
            labels = np.repeat([blocks.index(block) for _, block, _ in paired],
                               [len(values) for _, _, values in paired])
            point, (lo, hi), valid = bootstrap_quantiles(values, labels, draws)
            row.update(n_pairs=len(values), n_blocks=len(np.unique(labels)),
                       n_days=len({day for day, _, _ in paired}), bootstrap_valid_fraction=valid,
                       status="ok" if len(np.unique(labels)) >= 2 else "single_release_block")
            for i, name in enumerate(SUMMARY_NAMES):
                row.update({f"{name}_deg": point[i], f"{name}_lo95_deg": lo[i], f"{name}_hi95_deg": hi[i]})
        rows.append(row)
    return rows


def summarize_windows(site, width_s, directions, old):
    rows = []
    blocks = list(dict.fromkeys(block for _, _, block, _, _ in directions))
    draws = block_counts(blocks)
    for length in WINDOWS:
        samples = [(day, block, smooth_windows(degrees, width_s, length, tail_s))
                   for _, day, block, degrees, tail_s in directions]
        samples = [(day, block, readings) for day, block, readings in samples if len(readings)]
        findings = np.concatenate([readings for _, _, readings in samples]) if samples else np.empty((0, 3))
        block_totals = np.zeros((len(blocks), 3), dtype=np.int32)
        for _, block, readings in samples:
            block_totals[blocks.index(block)] += [len(readings),
                                                (readings[:, 0] > THRESHOLD + 1e-9).sum(),
                                                (readings[:, 1] > THRESHOLD + 1e-9).sum()]
        boot_totals = draws @ block_totals
        boot_totals = boot_totals[boot_totals[:, 0] > 0]
        bounds = (np.quantile(boot_totals[:, 1:] / boot_totals[:, :1], [.025, .975], axis=0)
                  if len({block for _, block, _ in samples}) >= 2 else np.full((2, 2), np.nan))
        instant = old.loc[length]
        rows.append(dict(site=site, width_s=width_s, window_s=length,
                         smoothed_observed_span_s=int(length // width_s) * width_s if len(findings) else np.nan,
                         smoothed_n_windows=len(findings), smoothed_n_blocks=len({block for _, block, _ in samples}),
                         smoothed_n_days=len({day for day, _, _ in samples}),
                         smoothed_first_last_gt_22p5=np.mean(findings[:, 0] > THRESHOLD + 1e-9) if len(findings) else np.nan,
                         smoothed_first_last_gt_22p5_lo95=bounds[0, 0],
                         smoothed_first_last_gt_22p5_hi95=bounds[1, 0],
                         smoothed_any_gt_22p5=np.mean(findings[:, 1] > THRESHOLD + 1e-9) if len(findings) else np.nan,
                         smoothed_any_gt_22p5_lo95=bounds[0, 1],
                         smoothed_any_gt_22p5_hi95=bounds[1, 1],
                         smoothed_median_circular_sd_deg=np.median(findings[:, 2]) if len(findings) else np.nan,
                         instantaneous_label=INSTANT_LABEL, instantaneous_n_windows=int(instant.n_windows),
                         instantaneous_any_gt_22p5=instant.p_gt_22p5,
                         instantaneous_any_gt_22p5_lo95=instant.p_gt_22p5_lo,
                         instantaneous_any_gt_22p5_hi95=instant.p_gt_22p5_hi))
    return rows


def plot_structure(frame, path):
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.7), sharey=True, layout="constrained")
    for axis, site, title in zip(axes, ("chilbolton", "mirico"), ("Chilbolton", "MIRICO")):
        reference = frame.query("site == @site and width_s == 5")
        axis.plot(reference.lag_s, reference.sim_random_phase_mean_deg, ":", color=GREY, linewidth=2.0,
                  label="WindDrift model mean")
        for width, linestyle in zip(WIDTHS, ("-", "--")):
            one = frame.query("site == @site and width_s == @width and n_pairs > 0")
            if one.empty:
                continue
            axis.plot(one.lag_s, one.median_deg, linestyle, color=GOLD, linewidth=2.2,
                      label=f"{width} s measured median")
            axis.fill_between(one.lag_s, one.median_lo95_deg, one.median_hi95_deg, color=GOLD,
                              alpha=.15 if width == 5 else .09)
        if not bool(reference.n_pairs.any()):
            axis.text(.55, .86, "Insufficient observed vectors\nfor smoothed estimates",
                      ha="center", transform=axis.transAxes, color=GREY, fontsize=10)
        axis.axvline(60, color="#666666", alpha=.5, linewidth=1)
        axis.set(title=title, xlabel="Lag (s)", xlim=(5, 600), ylim=(0, None))
        axis.grid(alpha=.22)
    axes[0].set_ylabel("Absolute direction change (degrees)")
    axes[0].legend(frameon=False, fontsize=9, loc="upper right")
    fig.suptitle("Measured wind direction after vector averaging, with WindDrift reference")
    fig.savefig(path, dpi=220)
    plt.close(fig)


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, default=Path("."))
    parser.add_argument("--input", type=Path, required=True, help="Previous immutable STFC analysis directory")
    parser.add_argument("--output", type=Path, required=True, help="New Q1 output directory")
    args = parser.parse_args()
    source, output = args.input, args.output
    states = (
        ("chilbolton", source / "chilbolton_extracted", source / "chilbolton_release_windows.csv",
         source / "chilbolton/wind_summary.csv", load_chilbolton),
        ("mirico", args.workspace / "data/raw/stfc_mirico_2021", source / "mirico/mirico_release_windows.csv",
         source / "mirico/results/wind_summary.csv", load_mirico),
    )
    output.mkdir(parents=True, exist_ok=True)
    structure_rows, comparison_rows, coverage_rows = [], [], []
    inputs = [Path(__file__), Path(__file__).with_name("analyze.py"), Path(__file__).with_name("mirico.py"),
              Path(__file__).with_name("chilbolton.py"), source / "PROTOCOL.md",
              args.workspace / "workspaces/adaptive_vs_fixed_20261124/PlumeScanner/scripts/adaptive_exploratory_drift.py"]
    for site, data_path, window_path, old_path, loader in states:
        mirico = site == "mirico"
        inputs.extend([window_path, old_path])
        inputs.extend(sorted(data_path.glob("*.nc")) if mirico else
                      sorted(args.workspace.glob("data/raw/stfc_chilbolton_2017/*.zip")))
        if not mirico:
            inputs.extend(sorted(path for path in data_path.rglob("*")
                                 if path.is_file() and path.suffix.lower() in (".txt", ".csv")))
        windows = read_windows(window_path)
        observations = loader(data_path)
        old = pd.read_csv(old_path).query("filtered").set_index("window_s")
        for width in WIDTHS:
            directions, cover = event_directions(observations, windows, mirico, width)
            coverage_rows.extend(dict(site=site, **row) for row in cover)
            structure_rows.extend(summarize_structure(site, width, directions))
            comparison_rows.extend(summarize_windows(site, width, directions, old))
    structure = pd.DataFrame(structure_rows)
    coverage = pd.DataFrame(coverage_rows)
    comparison = pd.DataFrame(comparison_rows)
    structure.to_csv(output / "wind_structure_function.csv", index=False, float_format="%.9g")
    coverage.to_csv(output / "wind_smoothing_coverage.csv", index=False)
    comparison.to_csv(output / "wind_window_comparison.csv", index=False, float_format="%.9g")
    structure.query("lag_s == 60").to_csv(output / "wind_reference_60s.csv", index=False, float_format="%.9g")
    plot_structure(structure, output / "wind_structure_function.png")
    provenance = dict(seed=SEED, draws=N_BOOT, grid_anchor=ANCHOR,
                      python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
                      matplotlib=matplotlib.__version__, input_sha256={p.as_posix(): sha256(p) for p in inputs})
    (output / "wind_run_metadata.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
