"""Compute the locked ROI response surfaces and hardware design tables."""

from dataclasses import replace
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

from scan_design import (
    F_VALUES, GEOMETRIES, OUT, Profile, Timing, best_by_fraction, interval,
    k_label, load_profiles, schedule, score, select,
)
from fit_predict import sha


D_VALUES = np.geomspace(.001, .2, 161)
N = 12000
BUDGET = 1200
OVERHEAD = .14


def surface(profile, drift, q=.50, overhead=OVERHEAD):
    gains, ks = [], []
    for d in D_VALUES:
        timing = Timing(N, d, overhead, BUDGET)
        if timing.full > BUDGET:
            gains.append(np.full(len(F_VALUES), np.nan))
            ks.append(np.ones(len(F_VALUES)))
        else:
            gain, k = best_by_fraction(profile, timing, drift, q=q)
            gains.append(gain)
            ks.append(k)
    return np.array(gains), np.array(ks)


def opt_indices(gains):
    values = np.where(np.isfinite(gains[:, :-1]), gains[:, :-1], np.inf)
    return values.shape[1] - 1 - np.argmin(values[:, ::-1], axis=1)


def crossovers(times, values, threshold):
    signs = values <= threshold
    pairs = np.flatnonzero(np.isfinite(values[:-1]) & np.isfinite(values[1:]) & (signs[:-1] != signs[1:]))
    result = []
    for index in pairs:
        x0, x1 = np.log(times[index:index+2])
        y0, y1 = values[index:index+2]
        crossing = np.exp(x0 + (threshold - y0) * (x1 - x0) / (y1 - y0))
        result.append((float(crossing), "entry" if signs[index+1] else "exit"))
    return result


def summarize(gains, ks, draws=None, drift=None):
    rows, samples = [], []
    for i, (d, j) in enumerate(zip(D_VALUES, opt_indices(gains), strict=True)):
        t = Timing(N, d, OVERHEAD, BUDGET)
        g = gains[i, j]
        if not np.isfinite(g):
            rows.append(dict(d_s=d, T_full_s=t.full, status="full scan exceeds budget"))
            samples.append(None)
            continue
        f, k = F_VALUES[j], ks[i, j]
        t_roi, refresh, _ = schedule(t, f, k)
        row = dict(d_s=d, T_full_s=t.full, f_roi=f, K_roi=k_label(k), T_roi_s=t_roi, G_roi=g,
                   refresh_s=refresh, f_star=f if g < 0 else 1., K_star=k_label(k) if g < 0 else 1,
                   T_star_s=t_roi if g < 0 else t.full, G_star=min(0., g),
                   status="ROI" if g < 0 else "fixed")
        if draws is not None:
            values, escaped = score(draws, t, f, k, drift, paired=True)
            row["G_roi_lo95"], row["G_roi_hi95"] = interval(values)
            row["Pr_G_lt_zero"] = float(np.mean(values < 0))
            row["Pr_G_le_minus_5pct"] = float(np.mean(values <= -.05))
            row["escaped_mass_lo95"], row["escaped_mass_hi95"] = interval(escaped)
            row["G_star_lo95"], row["G_star_hi95"] = interval(values) if g < 0 else (0., 0.)
            samples.append(values)
        rows.append(row)
    return pd.DataFrame(rows), samples


def threshold_summary(frame, threshold, samples=()):
    t = frame.T_full_s.to_numpy()
    g = frame.G_roi.to_numpy()
    crossings = crossovers(t, g, threshold)
    selected = np.isfinite(g) & (g <= threshold)
    finite = np.isfinite(g)
    result = {"crossings_s": crossings}
    if np.any(selected):
        sub = frame.loc[selected]
        first, last = sub.T_full_s.iloc[[0, -1]]
        result.update(first_grid_s=float(first), last_grid_s=float(last),
                      lower_truncated=bool(first == t[finite][0]), upper_truncated=bool(last == t[finite][-1]),
                      f_range=[float(sub.f_roi.min()), float(sub.f_roi.max())],
                      Troi_range_s=[float(sub.T_roi_s.min()), float(sub.T_roi_s.max())],
                      K_values=list(dict.fromkeys(sub.K_roi.to_list())))
        if "G_roi_hi95" in sub:
            robust = sub.loc[sub.G_roi_hi95 <= threshold]
            if len(robust):
                result["upper95_meets_target_grid_s"] = robust.T_full_s.to_list()
    if samples:
        valid = np.asarray([array is not None for array in samples])
        matrix = np.vstack([array for array in samples if array is not None])
        last_exits, first_entries, early_exits = [], [], []
        lower = upper = none = 0
        for draw in matrix.T:
            lower += draw[0] <= threshold
            upper += draw[-1] <= threshold
            none += not np.any(draw <= threshold)
            roots = crossovers(t[valid], draw, threshold)
            exits = [value for value, kind in roots if kind == "exit"]
            entries = [value for value, kind in roots if kind == "entry"]
            if exits and draw[-1] > threshold:
                last_exits.append(exits[-1])
            if exits and draw[0] <= threshold:
                early_exits.append(exits[0])
            if entries and draw[0] > threshold:
                first_entries.append(entries[0])
        result.update(draws=matrix.shape[1], below_target_at_first_grid=int(lower),
                      below_target_at_last_feasible_grid=int(upper), no_target_on_grid=int(none),
                      final_exit_observed_draws=len(last_exits), first_entry_observed_draws=len(first_entries),
                      lower_edge_exit_observed_draws=len(early_exits))
        if last_exits:
            result["final_exit_conditional_ci_s"] = interval(last_exits)
        if first_entries:
            result["first_entry_conditional_ci_s"] = interval(first_entries)
        if early_exits:
            result["lower_edge_exit_conditional_ci_s"] = interval(early_exits)
    return result


def plot(gains, name):
    palette = plt.get_cmap("RdBu_r").copy()
    palette.set_bad("#e6e8ec")
    norm = TwoSlopeNorm(vmin=-.18, vcenter=0, vmax=.30)
    figure, ax = plt.subplots(figsize=(12.0, 5.5), layout="constrained")
    mesh = ax.pcolormesh(D_VALUES, F_VALUES, gains.T * 100, shading="nearest", cmap=palette,
                         norm=TwoSlopeNorm(vmin=norm.vmin*100, vcenter=0, vmax=norm.vmax*100), rasterized=True)
    # The full-field row is exactly fixed. Trace genuine ROI crossings separately.
    handles = []
    labels = {0: "G = 0% (ROI boundary)", -5: "G = −5%"}
    for level, color, style in [(0, "#22282e", "-"), (-5, "#0059a6", "--")]:
        if np.nanmin(gains[:, :-1] * 100) < level < np.nanmax(gains[:, :-1] * 100):
            ax.contour(D_VALUES, F_VALUES[:-1], gains[:, :-1].T*100, levels=[level], colors=[color],
                       linestyles=[style], linewidths=1.7)
            handles.append(Line2D([0], [0], color=color, ls=style, lw=1.6, label=labels[level]))
    index = opt_indices(gains)
    run = np.arange(len(D_VALUES))
    chosen = gains[run, index] < 0
    ax.plot(D_VALUES, np.where(chosen, F_VALUES[index], np.nan), linewidth=1.8, color="#137b4d")
    if np.any(chosen):
        handles.append(Line2D([0], [0], color="#137b4d", lw=1.6, label="Best when ROI wins"))
    ax.set(xscale="log", xlim=(.001, .2), ylim=(.05, 1.11), ylabel="ROI fraction of FoV",
           xlabel="Effective dwell per point (s), 12,000-point reference grid")
    ax.set_xticks([.001, .002, .005, .01, .02, .05, .1, .2],
                  ["1 ms", "2 ms", "5 ms", "10 ms", "20 ms", "50 ms", "100 ms", "200 ms"])
    ax.tick_params(labelsize=12)
    ax.xaxis.label.set_size(13)
    ax.yaxis.label.set_size(13)
    cb = figure.colorbar(mesh, ax=ax, fraction=.05, pad=.025, extend="both")
    cb.set_label("Relative stale-error change G (%)", fontsize=12)
    cb.ax.tick_params(labelsize=11)
    fixed_max = D_VALUES[np.isfinite(gains[:, -1])][-1]
    ax.hlines(1, D_VALUES[0], fixed_max, color="#565f68", lw=1, zorder=2)
    marker = [
        (50/N, "50 s proposal", "#7e5300", (.0033, 1.060), "right", "o"),
        (60/N, "60 s target", "#7e5300", (.0061, 1.060), "left", "o"),
        (.01, "sim. 7.67 s¹", "#593679", (.0095, .925), "right", "D"),
        (152/N, "152 s code proxy", "#593679", (.014, 1.060), "left", "D"),
        (480/N, "480 s measured", "#1d2838", (.044, 1.060), "left", "s"),
    ]
    for x, title, color, (tx, ty), align, shape in marker:
        ax.scatter(x, 1, c=color, s=46, marker=shape, edgecolors="white", linewidths=.55, zorder=5)
        ax.annotate(title, (x, 1), (tx, ty), ha=align, va="center", fontsize=10.5, color=color,
                    arrowprops={"arrowstyle": "-", "color": color, "lw": .8})
    ax.annotate("← code clock: 0.2 ms\n← sim. equiv.: 0.64 ms¹", (.001006, .975), (.00109, .89),
                color="#513a65", fontsize=10, va="center",
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": .8},
                arrowprops={"arrowstyle": "-", "color": "#513a65", "lw": .7})
    ax.text(.139, .55, "Schedule\nexceeds budget", ha="center", va="center", color="#384450", fontsize=10)
    ax.text(.00106, .059, "¹ Native grid: 768 points at 10 ms.", fontsize=9, color="#202830", va="bottom",
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": .85})
    handles.insert(0, Line2D([0], [0], color="#565f68", lw=1, label="Fixed full field: G = 0%"))
    if not np.any(chosen):
        handles.append(Line2D([], [], linestyle="none", label="ROI contours (0%, −5%) absent"))
    ax.legend(handles=handles, loc="lower right", fontsize=10, framealpha=.94)
    if name != "middle":
        ax.set_title(f"{name.title()} geometry  |  wind-to-plume angle ratio {GEOMETRIES[name]:.2f}", fontsize=14)
    figure.savefig(OUT / f"design_{name}.png", dpi=185)
    plt.close(figure)


def main():
    profile, draws = load_profiles(OUT / "paired_profiles.npz")
    checks = {}
    selected_rows, under_ten = [], []
    for name, drift in GEOMETRIES.items():
        print(f"Computing {name} geometry", flush=True)
        gains, ks = surface(profile, drift)
        frame, samples = summarize(gains, ks, draws, drift)
        frame.to_csv(OUT / f"optimal_{name}.csv", index=False)
        checks[name] = {
            "zero": threshold_summary(frame, 0, samples),
            "minus_five_percent": threshold_summary(frame, -.05, samples),
        }
        plot(gains, name)
        np.savez_compressed(OUT / f"surface_{name}.npz", d_s=D_VALUES, fractions=F_VALUES, G=gains, K=ks)
        for full in (7.68, 12, 25, 37, 50, 60, 100, 152, 240, 480, 600, 900, 1150):
            t = Timing(N, full/N, OVERHEAD, BUDGET)
            chosen = select(profile, draws, t, drift)
            gains_a, ks_a = best_by_fraction(profile, t, drift)
            j = opt_indices(gains_a[None, :])[0]
            row = dict(geometry=name, d_s=t.dwell, **chosen)
            if np.isfinite(gains_a[j]):
                forced = score(draws, t, F_VALUES[j], ks_a[j], drift, paired=True)[0]
                lo, hi = interval(forced)
                row.update(forced_f=F_VALUES[j], forced_K=k_label(ks_a[j]),
                           forced_Troi_s=schedule(t, F_VALUES[j], ks_a[j])[0], forced_G=gains_a[j],
                           forced_G_lo95=lo, forced_G_hi95=hi)
            selected_rows.append(row)
            candidates = np.flatnonzero((F_VALUES < 1) & (F_VALUES * full + OVERHEAD <= 10) & np.isfinite(gains_a))
            row = dict(geometry=name, T_full_s=full, max_fraction_for_10s=(10 - OVERHEAD)/full)
            if candidates.size:
                j = candidates[np.argmin(gains_a[candidates])]
                forced = score(draws, t, F_VALUES[j], ks_a[j], drift, paired=True)[0]
                lo, hi = interval(forced)
                row.update(f=F_VALUES[j], K=k_label(ks_a[j]), T_roi_s=schedule(t, F_VALUES[j], ks_a[j])[0],
                           G=gains_a[j], G_lo95=lo, G_hi95=hi)
            under_ten.append(row)
    with np.load(OUT / "paired_profiles.npz") as bundle:
        alternatives = {
            "q=.25": (profile, .25, OVERHEAD),
            "q=.75": (profile, .75, OVERHEAD),
            "overhead=.08s": (profile, .5, .08),
            "overhead=.20s": (profile, .5, .20),
            "Q5 tail lower": (replace(profile, stale=bundle["tail_floor"]), .5, OVERHEAD),
            "Q5 tail upper": (replace(profile, stale=bundle["tail_ceiling"]), .5, OVERHEAD),
            "Q1 flat long tail": (replace(profile, flat_wind_tail=True), .5, OVERHEAD),
        }
    for label, (alt_profile, q, overhead) in alternatives.items():
        print(f"Computing sensitivity: {label}", flush=True)
        gains, ks = surface(alt_profile, GEOMETRIES["middle"], q=q, overhead=overhead)
        frame, _ = summarize(gains, ks)
        checks[label] = {"zero": threshold_summary(frame, 0), "minus_five_percent": threshold_summary(frame, -.05)}
    pd.DataFrame(selected_rows).to_csv(OUT / "selected_designs.csv", index=False)
    pd.DataFrame(under_ten).to_csv(OUT / "revisit_under_10s.csv", index=False)
    (OUT / "thresholds.json").write_text(json.dumps(checks, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    metadata = {
        "command": [sys.executable, *sys.argv],
        "geometry": GEOMETRIES, "budget_s": BUDGET, "overhead_s": OVERHEAD, "N": N, "grid_d": len(D_VALUES),
        "model_sha256": sha(OUT / "MODEL.md"), "predictions_sha256": sha(OUT / "PREDICTIONS.md"),
        "fit_run_sha256": sha(OUT / "FIT_RUN.json"), "profile_sha256": sha(OUT / "paired_profiles.npz"),
        "core_sha256": sha(OUT.parents[1] / "analysis/scan_design/scan_design.py"),
        "driver_sha256": sha(OUT.parents[1] / "analysis/scan_design/draw_design.py"),
    }
    (OUT / "DESIGN_RUN.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
