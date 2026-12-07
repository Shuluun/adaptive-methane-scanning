"""Development OU estimates and the discrete single-beam subsidy calculation."""

import math

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.signal import correlate
from scipy.stats import pearsonr, spearmanr


def cost(age_s, variance, tau_s):
    return -2 * variance * np.expm1(-age_s / tau_s)


def empirical_acf(values, max_lag=720):
    present = np.isfinite(values).astype(float)
    centered = np.where(present, values - np.nanmean(values), 0.)
    n = len(values)
    length = min(max_lag, n - 1)
    positive = slice(n - 1, n + length)
    negative = slice(n - 1, n - 2 - length, -1)
    if length == n - 1:
        negative = slice(n - 1, None, -1)
    count = np.rint(correlate(present, present, method='fft')[positive]).astype(int)
    sums = correlate(centered, present, method='fft')
    squares = correlate(centered ** 2, present, method='fft')
    products = correlate(centered, centered, method='fft')[positive]
    acf = [1.]
    for lag in range(1, length + 1):
        if count[lag] < 200:
            break
        s0, s1 = sums[negative][lag], sums[positive][lag]
        v0 = squares[negative][lag] - s0 ** 2 / count[lag]
        v1 = squares[positive][lag] - s1 ** 2 / count[lag]
        if min(v0, v1) <= 0:
            break
        acf.append(float(np.clip((products[lag] - s0 * s1 / count[lag]) / math.sqrt(v0 * v1), -1, 1)))
    if len(acf) < 2:
        raise ValueError('Expected a supported first development lag')
    return np.asarray(acf), count[:len(acf)]


def fit_beams(slots, truth, weights, variance, paths, step_s, drop4):
    dense = np.full((int(slots[-1] - slots[0] + 1), len(paths)), np.nan)
    dense[slots - slots[0]] = truth
    rows, acf_rows = [], []
    level = math.exp(-1)
    for column, path in enumerate(paths):
        acf, pairs = empirical_acf(dense[:, column])
        lag = np.arange(len(acf)) * step_s
        crossed = np.flatnonzero(acf <= level)
        status = 'resolved'
        tau_interp = None
        if len(crossed):
            i = int(crossed[0])
            tau_interp = float(lag[i - 1] + step_s * (acf[i - 1] - level) / (acf[i - 1] - acf[i]))
            tau = max(step_s, tau_interp)
            if acf[1] < level:
                status = 'left_censored'
        else:
            tau, status = float(lag[-1]), 'right_censored'

        def squared_fit(log_tau):
            return float(np.mean(np.square(acf[1:] - np.exp(-lag[1:] / np.exp(log_tau)))))

        fit = minimize_scalar(squared_fit, method='bounded',
                              bounds=(math.log(step_s / 100), math.log(lag[-1] * 100)),
                              options={'xatol': 1e-10})
        if not fit.success:
            raise ValueError(f'Exponential fit failed for path {path}')
        display = f'< {step_s:g}' if status == 'left_censored' else (
            f'> {lag[-1]:g}' if status == 'right_censored' else f'{tau:.8g}')
        rows.append(dict(drop_retro4=int(drop4), retro_id=int(path),
                         sigma_ppm=float(np.sqrt(variance[column])),
                         sigma2_ppm2=float(variance[column]), tau_report_s=display, tau_status=status,
                         tau_interp_s=tau_interp, tau_model_s=tau,
                         tau_exp_fit_s=float(np.exp(fit.x)), acf_exp_fit_rmse=math.sqrt(fit.fun),
                         n_valid=int(pairs[0]), lag1_pairs=int(pairs[1]), lag1_acf=acf[1],
                         acf_last_supported_lag_s=lag[-1], wfix_weight_ppm=weights[column],
                         ou_cost_at_base_grid_ppm2=cost(step_s, variance[column], tau),
                         evidence_scope='exploratory development only'))
        acf_rows.extend(dict(drop_retro4=int(drop4), retro_id=int(path), lag_s=t,
                             pairs=int(p), acf=r, fitted_acf=np.exp(-t / np.exp(fit.x)))
                        for t, p, r in zip(lag, pairs, acf))
    return rows, acf_rows


def weight_correlations(weights, variance, tau, step_s, strides, drop4):
    return [
        dict(drop_retro4=int(drop4), period_s=step_s * s, paths=len(weights),
             pearson_r=float(pearsonr(weights, prediction).statistic),
             spearman_rho=float(spearmanr(weights, prediction).statistic),
             evidence_scope='exploratory development only')
        for s in strides
        for prediction in [cost(s * step_s, variance, tau)]
    ]


def whittle_indices(variance, tau, period_s):
    """Average-cost subsidy roots of adjacent renewal thresholds, including never measuring."""
    tables = []
    for var, scale in zip(variance, tau):
        cap = max(1, math.ceil(math.log(100) * scale / period_s))
        n = np.arange(1, cap + 1, dtype=float)
        c = cost(n * period_s, var, scale)
        prefix = np.r_[0., np.cumsum(c[:-1])]
        analytic = n * c - prefix
        lo = np.zeros(cap)
        hi = np.full(cap, (cap + 1) * 2 * var)
        for _ in range(64):
            subsidy = (lo + hi) / 2
            g_now = (prefix + subsidy) / n
            g_later = np.r_[(prefix[1:] + subsidy[:-1]) / n[1:], c[-1]]
            earlier_is_cheaper = g_now < g_later
            lo = np.where(earlier_is_cheaper, subsidy, lo)
            hi = np.where(earlier_is_cheaper, hi, subsidy)
        index = (lo + hi) / 2
        tolerance = max(1e-12, float(2 * var * 1e-11))
        if not np.allclose(index, analytic, rtol=1e-9, atol=tolerance):
            raise AssertionError('Whittle subsidy/renewal check failed')
        if np.any(np.diff(index) < -tolerance):
            raise AssertionError('Whittle index is not nondecreasing')
        tables.append(index)
    caps = np.array([len(row) for row in tables], dtype=np.int64)
    indices = np.full((len(tables), max(caps)), np.nan)
    for beam, row in enumerate(tables):
        indices[beam, :len(row)] = row
    return caps, indices
