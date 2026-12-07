"""Select a budget-feasible fallback/ROI schedule from paired STFC profiles."""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/scan_design_20261206_001"
GEOMETRIES = {"far": .25, "middle": .50, "near": 1.00}
K_VALUES = np.r_[np.arange(1, 33), [40, 48, 64, 96, 128, 192, 256, 512, 1024, 1536, np.inf]]
F_VALUES = np.round(np.arange(.05, 1.001, .01), 2)
QUAD_X, QUAD_W = np.polynomial.legendre.leggauss(16)
QUAD_X, QUAD_W = (QUAD_X + 1) / 2, QUAD_W / 2


@dataclass(frozen=True)
class Timing:
    points: int
    dwell: float
    overhead: float
    budget: float
    width: float = 40.
    turnaround: float = 0.

    def __post_init__(self):
        values = (self.dwell, self.overhead, self.budget, self.width, self.turnaround)
        if not np.all(np.isfinite(values)) or self.points < 1 or min(self.dwell, self.budget, self.width) <= 0:
            raise ValueError("N, d, B and FoV width must be positive and times finite")
        if min(self.overhead, self.turnaround) < 0:
            raise ValueError("overhead and turnaround must be nonnegative")

    @property
    def full(self):
        return self.points * self.dwell + self.turnaround


@dataclass(frozen=True)
class Profile:
    age_grid: np.ndarray
    stale: np.ndarray
    wind_grid: np.ndarray
    clock: np.ndarray
    half_time: np.ndarray
    flat_wind_tail: bool = False

    def _lookup(self, sample, grid, values, *, paired):
        index = np.clip(np.searchsorted(grid, sample, side="right"), 1, len(grid) - 1)
        fraction = (sample - grid[index - 1]) / (grid[index] - grid[index - 1])
        if paired:
            rows = np.arange(len(values)).reshape((-1,) + (1,) * (index.ndim - 1))
            left, right = values[rows, index - 1], values[rows, index]
        else:
            left, right = values[index - 1], values[index]
        return left + fraction * (right - left)

    def age(self, seconds, *, rescale=False, paired=False):
        seconds = np.asarray(seconds, dtype=float)
        if paired:
            seconds = np.broadcast_to(seconds, self.half_time.shape)
        if rescale:
            seconds = seconds * self.half_time / 6
        capped = np.minimum(seconds, self.age_grid[-1])
        result = self._lookup(capped, self.age_grid, self.stale, paired=paired)
        if paired:
            tail = self.stale[:, -1]
        else:
            tail = self.stale[-1]
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(seconds > self.age_grid[-1],
                            2 + (tail - 2) * self.age_grid[-1] / seconds, result)

    def variance(self, seconds, *, paired=False):
        seconds = np.asarray(seconds, dtype=float)
        if paired:
            seconds = np.broadcast_to(seconds, (len(self.half_time),) + seconds.shape)
        capped = np.minimum(seconds, self.wind_grid[-1])
        result = self._lookup(capped, self.wind_grid, self.clock, paired=paired)
        if self.flat_wind_tail:
            return result
        last = self.clock[:, -1, None] if paired else self.clock[-1]
        return result + np.maximum(0, seconds / self.wind_grid[-1] - 1) * last


def exit_cdf(variance, margin):
    """Two-sided Brownian first exit using the stable series for each regime."""
    deviation = np.sqrt(variance)
    ratio = np.divide(margin, deviation, out=np.full_like(deviation, np.inf), where=deviation > 0)
    result = np.zeros_like(ratio)
    short = ratio >= 1
    a = ratio[short]
    result[short] = 4 * (ndtr(-a) - ndtr(-3*a) + ndtr(-5*a) - ndtr(-7*a))
    a = ratio[~short]
    survival = np.zeros_like(a)
    for n in range(5):
        odd = 2*n + 1
        survival += (-1)**n / odd * np.exp(-((np.pi*odd/a)**2) / 8)
    result[~short] = 1 - 4/np.pi * survival
    return np.clip(result, 0, 1)


def escape(profile, horizon, fraction, width, drift, *, paired=False):
    if drift == 0:
        z = np.zeros_like(horizon, dtype=float)
        return np.broadcast_to(z, profile.half_time.shape) if paired else z
    margin = (width / (2 * drift)) * np.sqrt(fraction)
    variance = profile.variance(np.asarray(horizon)[..., None] * QUAD_X, paired=paired)
    cdf = exit_cdf(variance, np.asarray(margin)[..., None])
    return cdf @ QUAD_W


def components(profile, full, roi, horizon, escape_horizon, fraction, width, drift, q=.50,
               *, paired=False, rescale=False):
    fixed = profile.age(full, rescale=rescale, paired=paired)
    outside = profile.age(horizon, rescale=rescale, paired=paired)
    local = profile.age(roi, rescale=rescale, paired=paired)
    alpha = full / horizon
    active = (1 - alpha) * local + alpha * fixed
    probability = fraction + (1 - fraction) * q
    exited = escape(profile, escape_horizon, fraction, width, drift, paired=paired)
    adapted = probability * ((1 - exited) * active + 2 * exited) + (1 - probability) * outside
    return fixed, adapted, probability * exited, active, outside


def best_by_fraction(profile, timing, drift, *, fractions=F_VALUES, q=.50, k_values=K_VALUES):
    fractions = np.asarray(fractions)
    k = np.asarray(k_values, dtype=float)
    full = timing.full
    roi = fractions[:, None] * timing.points * timing.dwell + timing.overhead
    horizon = full + k * roi
    remaining = timing.budget - full
    allowed = np.where(np.isfinite(k), horizon <= remaining, roi <= remaining)
    escape_horizon = np.where(np.isfinite(k), horizon, max(remaining, 0))
    fixed, adapted, _, _, _ = components(
        profile, full, roi, horizon, escape_horizon, fractions[:, None], timing.width, drift, q,
    )
    errors = np.where(allowed, adapted, np.inf)
    fixed_slot = fractions == 1
    errors[fixed_slot] = fixed if full <= timing.budget else np.inf
    choices = np.argmin(errors, axis=1)
    gains = errors[np.arange(len(fractions)), choices] / fixed - 1
    gains = np.where(np.isfinite(gains), gains, np.nan)
    return gains, k[choices]


def schedule(timing, fraction, k, *, local_points=None):
    full = timing.full
    if fraction == 1:
        return full, full, full
    points = fraction * timing.points if local_points is None else local_points
    roi = points * timing.dwell + timing.overhead
    horizon = full + k * roi
    escape_horizon = horizon if np.isfinite(k) else timing.budget - full
    return roi, horizon, escape_horizon


def score(profile, timing, fraction, k, drift, *, q=.50, paired=False, rescale=False,
          local_points=None):
    if fraction == 1:
        zero = np.zeros_like(profile.half_time) if paired else 0.
        return zero, zero
    roi, horizon, escape_horizon = schedule(timing, fraction, k, local_points=local_points)
    fixed, adapted, escaped, _, _ = components(
        profile, timing.full, roi, horizon, escape_horizon, fraction, timing.width, drift, q,
        paired=paired, rescale=rescale,
    )
    return adapted / fixed - 1, escaped


def interval(values):
    return np.quantile(values, [.025, .975]).tolist()


def load_profiles(path):
    with np.load(path) as data:
        age, wind = data["age_grid"], data["wind_grid"]
        return (
            Profile(age, data["stale"][0], wind, data["clock"][0], data["half_time"][0]),
            Profile(age, data["stale"][1:], wind, data["clock"][1:], data["half_time"][1:]),
        )


def k_label(k):
    return int(k) if np.isfinite(k) else "inf"


def select(profile, draws, timing, drift):
    gains, k = best_by_fraction(profile, timing, drift)
    result = {"T_full_s": timing.full, "budget_s": timing.budget}
    if not np.any(np.isfinite(gains)):
        return dict(result, status="full_scan_exceeds_budget")
    idx = len(gains) - 1 - np.nanargmin(gains[::-1])
    f = F_VALUES[idx]
    roi, horizon, _ = schedule(timing, f, k[idx])
    draw_gain, _ = score(draws, timing, f, k[idx], drift, paired=True)
    return dict(result, status="fixed" if f == 1 else "roi", f_star=float(f), K_star=k_label(k[idx]),
                T_roi_s=roi, refresh_s=horizon if np.isfinite(horizon) else "inf",
                G=float(gains[idx]), G_95_interval=interval(draw_gain))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sizing = parser.add_mutually_exclusive_group(required=True)
    sizing.add_argument("--points", "-N", type=int)
    sizing.add_argument("--fov", nargs=2, type=float, metavar=("WIDTH", "HEIGHT"))
    parser.add_argument("--spacing", nargs=2, type=float, metavar=("PAN", "TILT"))
    parser.add_argument("--width", type=float, default=40, help="horizontal FoV in degrees with --points")
    parser.add_argument("--dwell", "-d", type=float, required=True)
    parser.add_argument("--overhead", "-o", type=float, required=True)
    parser.add_argument("--budget", "-B", type=float, required=True)
    parser.add_argument("--turnaround", type=float, default=0.)
    parser.add_argument("--geometry", choices=GEOMETRIES, default="middle")
    parser.add_argument("--profiles", type=Path, default=OUT / "paired_profiles.npz")
    args = parser.parse_args()
    if args.fov:
        if not args.spacing or min(*args.spacing, *args.fov) <= 0:
            parser.error("--fov requires positive --spacing and FoV")
        points = int(np.prod(np.ceil(np.asarray(args.fov) / args.spacing)))
        width = args.fov[0]
    else:
        points, width = args.points, args.width
    timing = Timing(points, args.dwell, args.overhead, args.budget, width, args.turnaround)
    profile, draws = load_profiles(args.profiles)
    report = select(profile, draws, timing, GEOMETRIES[args.geometry])
    report.update(N=points, geometry=args.geometry, bootstrap_draws=len(draws.half_time))
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
