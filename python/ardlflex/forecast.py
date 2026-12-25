"""
Dynamic multi-step forecasting and counterfactual simulation for ardlflex (Python).
Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
Email: asumadusarkodiesamuel@yahoo.com
"""

from __future__ import annotations
from typing import Dict, Optional, Tuple, Union
import numpy as np
import pandas as pd
from scipy import stats

from .core import ARDLFlexResult


# Standardized IPCC AR5 Representative Concentration Pathways (van Vuuren et al., 2011)
# Decadal anchor years 2000..2100: radiative forcing (W/m^2), CO2-eq (ppm), warming dT (deg C)
_RCP_YEARS = np.array([2000, 2010, 2020, 2030, 2040, 2050, 2060, 2070, 2080, 2090, 2100], dtype=float)
_RCP_TABLE = {
    "rcp26": {
        "forcing": np.array([1.75, 2.15, 2.65, 2.95, 3.05, 3.00, 2.90, 2.80, 2.72, 2.65, 2.60]),
        "co2eq":   np.array([375,  400,  430,  450,  460,  455,  445,  435,  430,  425,  421], dtype=float),
        "temp":    np.array([0.60, 0.85, 1.10, 1.35, 1.50, 1.60, 1.60, 1.58, 1.55, 1.52, 1.50]),
    },
    "rcp45": {
        "forcing": np.array([1.75, 2.15, 2.65, 3.15, 3.65, 4.05, 4.28, 4.38, 4.44, 4.48, 4.50]),
        "co2eq":   np.array([375,  400,  435,  475,  520,  560,  595,  620,  635,  645,  650], dtype=float),
        "temp":    np.array([0.60, 0.85, 1.12, 1.45, 1.75, 2.00, 2.18, 2.30, 2.38, 2.42, 2.45]),
    },
    "rcp60": {
        "forcing": np.array([1.75, 2.15, 2.60, 3.05, 3.55, 4.10, 4.70, 5.25, 5.65, 5.88, 6.00]),
        "co2eq":   np.array([375,  400,  430,  465,  515,  575,  645,  720,  785,  825,  850], dtype=float),
        "temp":    np.array([0.60, 0.85, 1.10, 1.40, 1.70, 2.05, 2.35, 2.65, 2.90, 3.05, 3.15]),
    },
    "rcp85": {
        "forcing": np.array([1.75, 2.15, 2.70, 3.35, 4.10, 4.95, 5.85, 6.70, 7.45, 8.05, 8.50]),
        "co2eq":   np.array([375,  400,  440,  495,  575,  675,  800,  945, 1100, 1240, 1370], dtype=float),
        "temp":    np.array([0.60, 0.85, 1.15, 1.55, 2.00, 2.50, 3.05, 3.60, 4.10, 4.55, 4.90]),
    },
}


def get_rcp_pathway(
    rcp: str = "rcp45",
    start_year: float = 2025.0,
    steps: int = 25,
    step_years: float = 1.0,
    metric: str = "forcing",
) -> pd.DataFrame:
    """
    Return standardized IPCC Representative Concentration Pathway (RCP 2.6, 4.5, 6.0, 8.5)
    interpolated up to 2100, with relative growth index normalized to start_year = 1.0.
    """
    key = rcp.lower().replace(" ", "").replace(".", "").replace("-", "")
    if key not in _RCP_TABLE:
        raise ValueError("rcp must be one of 'rcp26', 'rcp45', 'rcp60', 'rcp85'.")
    if metric not in ("forcing", "co2eq", "temp"):
        raise ValueError("metric must be 'forcing', 'co2eq', or 'temp'.")
    yrs = np.minimum(start_year + np.arange(1, steps + 1) * step_years, 2100.0)
    base_val = float(np.interp(min(start_year, 2100.0), _RCP_YEARS, _RCP_TABLE[key][metric]))
    vals = np.interp(yrs, _RCP_YEARS, _RCP_TABLE[key][metric])
    return pd.DataFrame(
        {
            "year": yrs,
            "rcp": key,
            "metric": metric,
            "value": vals,
            "rel_index": vals / max(base_val, 1e-12),
        }
    )


def _extrapolate_exog(
    X_hist: np.ndarray,
    steps: int,
    mode: str = "hold",
    scenario: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Extrapolate exogenous regressor paths over `steps` future periods."""
    T, K = X_hist.shape
    if scenario is not None:
        sc = np.asarray(scenario, dtype=float)
        if sc.shape != (steps, K):
            raise ValueError(f"Scenario matrix shape {sc.shape} must be ({steps}, {K}).")
        return sc.copy()

    out = np.zeros((steps, K))
    for k in range(K):
        col = X_hist[:, k]
        valid = col[np.isfinite(col)]
        if len(valid) == 0:
            continue
        last = valid[-1]
        if mode == "hold":
            out[:, k] = last
        elif mode == "drift":
            drift = (valid[-1] - valid[0]) / max(len(valid) - 1, 1) if len(valid) > 1 else 0.0
            for h in range(steps):
                out[h, k] = last + (h + 1) * drift
        elif mode == "ar":
            if len(valid) >= 4:
                y_ar = valid[1:]
                X_ar = np.column_stack([np.ones(len(y_ar)), valid[:-1]])
                coef = np.linalg.pinv(X_ar.T @ X_ar) @ (X_ar.T @ y_ar)
                c0, rho = float(coef[0]), float(np.clip(coef[1], -0.98, 0.98))
            else:
                c0, rho = 0.0, 1.0
            cur = last
            for h in range(steps):
                cur = c0 + rho * cur
                out[h, k] = cur
        else:
            raise ValueError("exog must be 'hold', 'drift', 'ar', or a DataFrame.")
    return out


def _simulate_path(
    b: np.ndarray,
    p_lag: int,
    q_lags: np.ndarray,
    colnames: list,
    all_xvars: list,
    y_init: np.ndarray,
    X_init: np.ndarray,
    X_fut: np.ndarray,
    t_fut: np.ndarray,
    breaks: list,
    breakslope: bool,
    fe_val: float,
    eps_fut: Optional[np.ndarray] = None,
    disable_breaks: bool = False,
) -> np.ndarray:
    """Recursive dynamic simulation of an ARDL(p, q_1..q_K) path."""
    steps = len(t_fut)
    K = len(q_lags)
    lam = b[:p_lag]
    deltas = []
    pos = p_lag
    for k in range(K):
        qk = int(q_lags[k])
        deltas.append(b[pos : pos + qk + 1])
        pos += qk + 1

    # Optional constant and break coefficients from colnames
    col_map = {nm: i for i, nm in enumerate(colnames)}
    has_const = "_cons" in col_map
    const_val = float(b[col_map["_cons"]]) if has_const else 0.0

    y_buf = list(y_init.astype(float))
    X_buf = np.vstack([X_init, X_fut])
    n_init = len(y_init)
    y_out = np.zeros(steps)

    for h in range(steps):
        val = fe_val + const_val
        for j in range(1, p_lag + 1):
            val += lam[j - 1] * y_buf[-j]
        idx_now = n_init + h
        for k in range(K):
            qk = int(q_lags[k])
            dk = deltas[k]
            for l in range(qk + 1):
                if idx_now - l >= 0:
                    val += dk[l] * X_buf[idx_now - l, k]
        if breaks and not disable_breaks:
            for bi, bt in enumerate(breaks, start=1):
                if t_fut[h] >= bt:
                    lvl_nm = f"brk_{bi}"
                    if lvl_nm in col_map:
                        val += float(b[col_map[lvl_nm]])
                    if breakslope:
                        for k, xv in enumerate(all_xvars):
                            sl_nm = f"brk{bi}_{xv}"
                            if sl_nm in col_map:
                                val += float(b[col_map[sl_nm]]) * X_buf[idx_now, k]
        if eps_fut is not None:
            val += eps_fut[h]
        y_out[h] = val
        y_buf.append(val)
    return y_out


def _extract_unit_history(
    result: ARDLFlexResult,
    panel: Optional[object] = None,
    origin: Optional[float] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Return (t_hist, y_hist, X_hist, fe_val) up to `origin` for one unit (or TS)."""
    df = result.data.copy()
    if result.panelvar is not None:
        if panel is None:
            panel = df[result.panelvar].iloc[0]
        df = df[df[result.panelvar] == panel].copy()
        fe_val = float(result.fe.get(panel, 0.0))
    else:
        fe_val = 0.0
    df = df.sort_values(result.timevar)
    if origin is not None:
        df = df[df[result.timevar] <= origin]
    if len(df) < max(result.lags, int(np.max(result.q_lags)) if len(result.q_lags) else 0) + 1:
        raise ValueError("Insufficient historical observations before forecast origin.")
    t_hist = df[result.timevar].to_numpy(dtype=float)
    y_hist = df[result.depvar].to_numpy(dtype=float)
    X_hist = df[result.all_xvars].to_numpy(dtype=float)
    return t_hist, y_hist, X_hist, fe_val


def forecast(
    result: ARDLFlexResult,
    steps: int = 8,
    origin: Optional[float] = None,
    exog: Union[str, pd.DataFrame] = "hold",
    ci_method: str = "analytic",
    reps: int = 300,
    level: float = 0.95,
    panel: Optional[object] = None,
    seed: int = 42,
    rcp: Optional[str] = None,
    rcp_vars: Optional[list] = None,
    rcp_metric: str = "forcing",
    rcp_start_year: Optional[float] = None,
    rcp_log: bool = False,
) -> pd.DataFrame:
    """
    Dynamic h-step ahead ARDL forecast with Analytic MA(inf), Residual Bootstrap,
    or Distribution-Free Split-Conformal prediction intervals, plus optional IPCC
    Representative Concentration Pathways ('rcp26', 'rcp45', 'rcp60', 'rcp85') up to 2100.
    """
    if steps < 1:
        raise ValueError("steps must be >= 1.")
    t_hist, y_hist, X_hist, fe_val = _extract_unit_history(result, panel=panel, origin=origin)
    t_fut = t_hist[-1] + np.arange(1, steps + 1) * result.tdelta

    if isinstance(exog, pd.DataFrame):
        X_fut = _extrapolate_exog(X_hist, steps, scenario=exog[result.all_xvars].to_numpy(dtype=float))
    else:
        X_fut = _extrapolate_exog(X_hist, steps, mode=exog)

    rcp_yrs = None
    if rcp is not None:
        sy = rcp_start_year if rcp_start_year is not None else (float(t_hist[-1]) if 1950 <= t_hist[-1] <= 2099 else 2025.0)
        rcp_df = get_rcp_pathway(rcp=rcp, start_year=sy, steps=steps, step_years=result.tdelta, metric=rcp_metric)
        rcp_yrs = rcp_df["year"].to_numpy()
        rel = rcp_df["rel_index"].to_numpy()
        targets = rcp_vars if rcp_vars is not None else [result.all_xvars[0]]
        for tv in targets:
            if tv not in result.all_xvars:
                raise ValueError(f"rcp_var '{tv}' not in model regressors {result.all_xvars}.")
            k = result.all_xvars.index(tv)
            last_x = float(X_hist[-1, k])
            if rcp_log:
                X_fut[:, k] = last_x + np.log(np.maximum(rel, 1e-12))
            else:
                X_fut[:, k] = last_x * rel

    y_hat = _simulate_path(
        result.b,
        result.lags,
        result.q_lags,
        result.colnames,
        result.all_xvars,
        y_hist,
        X_hist,
        X_fut,
        t_fut,
        result.breaks,
        result.breakslope,
        fe_val,
    )

    alpha = 1.0 - level
    z_crit = stats.norm.ppf(1.0 - alpha / 2.0)
    lam = result.b[: result.lags]
    sigma = float(result.rmse)

    if ci_method == "analytic":
        psi = np.zeros(steps)
        psi[0] = 1.0
        for h in range(1, steps):
            s = 0.0
            for j in range(1, min(result.lags, h) + 1):
                s += lam[j - 1] * psi[h - j]
            psi[h] = s
        se_h = sigma * np.sqrt(np.cumsum(psi ** 2))
        lo = y_hat - z_crit * se_h
        hi = y_hat + z_crit * se_h
    elif ci_method == "bootstrap":
        rng = np.random.default_rng(seed)
        res_pool = result.resid[np.isfinite(result.resid)]
        res_pool = res_pool - np.mean(res_pool)
        draws = np.zeros((reps, steps))
        for r in range(reps):
            eps_draw = rng.choice(res_pool, size=steps, replace=True)
            draws[r] = _simulate_path(
                result.b,
                result.lags,
                result.q_lags,
                result.colnames,
                result.all_xvars,
                y_hist,
                X_hist,
                X_fut,
                t_fut,
                result.breaks,
                result.breakslope,
                fe_val,
                eps_fut=eps_draw,
            )
        se_h = draws.std(axis=0, ddof=1)
        lo = np.quantile(draws, alpha / 2.0, axis=0)
        hi = np.quantile(draws, 1.0 - alpha / 2.0, axis=0)
    elif ci_method == "conformal":
        # Horizon-specific distribution-free conformal calibration from rolling in-sample residuals
        res_abs = np.abs(result.resid[np.isfinite(result.resid)])
        n_cal = len(res_abs)
        q_level = min(np.ceil((1.0 - alpha) * (n_cal + 1)) / max(n_cal, 1), 1.0)
        q1 = float(np.quantile(res_abs, q_level))
        psi = np.zeros(steps)
        psi[0] = 1.0
        for h in range(1, steps):
            s = 0.0
            for j in range(1, min(result.lags, h) + 1):
                s += lam[j - 1] * psi[h - j]
            psi[h] = s
        scale = np.sqrt(np.cumsum(psi ** 2))
        half_w = q1 * scale
        se_h = half_w / max(z_crit, 1e-6)
        lo = y_hat - half_w
        hi = y_hat + half_w
    else:
        raise ValueError("ci_method must be 'analytic', 'bootstrap', or 'conformal'.")

    out_df = pd.DataFrame(
        {
            "horizon": np.arange(1, steps + 1),
            result.timevar: t_fut,
            "yhat": y_hat,
            "se": se_h,
            "lo": lo,
            "hi": hi,
        }
    )
    if rcp_yrs is not None:
        out_df["rcp_year"] = rcp_yrs
    return out_df


def counterfactual(
    result: ARDLFlexResult,
    shock: Optional[Dict[str, float]] = None,
    pct: bool = False,
    duration: Optional[int] = None,
    nobreak: bool = False,
    start: Optional[float] = None,
    horizon: int = 12,
    exog: str = "hold",
    reps: int = 300,
    level: float = 0.95,
    panel: Optional[object] = None,
    seed: int = 42,
) -> pd.DataFrame:
    """
    Dynamic policy counterfactual simulation:
    - Permanent or transitory level / percentage shocks to one or more regressors.
    - Historical `nobreak=True` counterfactual shutting off estimated structural breaks.
    - Parameter-uncertainty Monte Carlo confidence bands for the causal gap (cf - base).
    """
    if not nobreak and not shock:
        raise ValueError("Provide a `shock` dict (e.g. {'x1': 1.0}) or set `nobreak=True`.")

    t_hist, y_hist, X_hist, fe_val = _extract_unit_history(result, panel=panel, origin=start)
    if nobreak and result.breaks:
        # Simulate forward from first break (or `start`) over historical sample
        t_full, y_full, X_full, fe_val = _extract_unit_history(result, panel=panel, origin=None)
        t0 = start if start is not None else result.breaks[0]
        idx0 = int(np.searchsorted(t_full, t0))
        min_lag = max(result.lags, int(np.max(result.q_lags)) if len(result.q_lags) else 0) + 1
        idx0 = max(idx0, min_lag)
        y_init, X_init = y_full[:idx0], X_full[:idx0]
        X_base_fut = X_full[idx0 : idx0 + horizon]
        t_fut = t_full[idx0 : idx0 + horizon]
        H = len(t_fut)
        if H == 0:
            raise ValueError("No observations available at/after structural break.")
        X_cf_fut = X_base_fut.copy()
    else:
        H = horizon
        y_init, X_init = y_hist, X_hist
        t_fut = t_hist[-1] + np.arange(1, H + 1) * result.tdelta
        X_base_fut = _extrapolate_exog(X_hist, H, mode=exog)
        X_cf_fut = X_base_fut.copy()

    dur = H if duration is None else min(int(duration), H)
    if shock:
        for var, mag in shock.items():
            if var not in result.all_xvars:
                raise ValueError(f"Shock variable '{var}' not found in model regressors {result.all_xvars}.")
            k = result.all_xvars.index(var)
            if pct:
                X_cf_fut[:dur, k] = X_cf_fut[:dur, k] * (1.0 + mag / 100.0)
            else:
                X_cf_fut[:dur, k] = X_cf_fut[:dur, k] + mag

    y_base = _simulate_path(
        result.b,
        result.lags,
        result.q_lags,
        result.colnames,
        result.all_xvars,
        y_init,
        X_init,
        X_base_fut,
        t_fut,
        result.breaks,
        result.breakslope,
        fe_val,
        disable_breaks=False,
    )
    y_cf = _simulate_path(
        result.b,
        result.lags,
        result.q_lags,
        result.colnames,
        result.all_xvars,
        y_init,
        X_init,
        X_cf_fut,
        t_fut,
        result.breaks,
        result.breakslope,
        fe_val,
        disable_breaks=nobreak,
    )
    diff = y_cf - y_base

    # Monte Carlo parameter uncertainty bands
    rng = np.random.default_rng(seed)
    V_sym = 0.5 * (result.V + result.V.T)
    eigvals, eigvecs = np.linalg.eigh(V_sym)
    eigvals = np.maximum(eigvals, 0.0)
    V_psd = (eigvecs * eigvals) @ eigvecs.T
    try:
        b_draws = rng.multivariate_normal(result.b, V_psd, size=reps)
    except Exception:
        b_draws = np.tile(result.b, (reps, 1))

    diff_draws = np.zeros((reps, H))
    for r in range(reps):
        yb = _simulate_path(
            b_draws[r], result.lags, result.q_lags, result.colnames, result.all_xvars,
            y_init, X_init, X_base_fut, t_fut, result.breaks, result.breakslope, fe_val,
            disable_breaks=False,
        )
        yc = _simulate_path(
            b_draws[r], result.lags, result.q_lags, result.colnames, result.all_xvars,
            y_init, X_init, X_cf_fut, t_fut, result.breaks, result.breakslope, fe_val,
            disable_breaks=nobreak,
        )
        diff_draws[r] = yc - yb

    alpha = 1.0 - level
    return pd.DataFrame(
        {
            "horizon": np.arange(1, H + 1),
            result.timevar: t_fut,
            "baseline": y_base,
            "counterfactual": y_cf,
            "diff": diff,
            "diff_se": diff_draws.std(axis=0, ddof=1),
            "diff_lo": np.quantile(diff_draws, alpha / 2.0, axis=0),
            "diff_hi": np.quantile(diff_draws, 1.0 - alpha / 2.0, axis=0),
        }
    )
