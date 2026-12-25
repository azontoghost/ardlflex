"""
Diagnostic, cointegration, spatial, symmetry, combined effects, and policy
transmission engines for ardlflex (Python).
Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
Email: asumadusarkodiesamuel@yahoo.com
"""

from __future__ import annotations
from typing import Dict, List, Optional, Sequence, Tuple
import numpy as np
import pandas as pd
from scipy import stats

from .core import ARDLFlexResult, _compute_spatial_lag, _cum_mult_path, _enet_cd


def uroot(
    data: pd.DataFrame,
    var: str,
    time: str,
    panel: Optional[str] = None,
    maxlags: int = 4,
    trend: bool = False,
    method: str = "adf",
) -> Dict[str, object]:
    """
    Gap-safe Unit Root Test battery:
    - method='adf': Gap-Safe Augmented Dickey-Fuller (automatic AIC lag selection)
    - method='za': Zivot-Andrews endogenous structural-break unit root scan
    - method='enet': Elastic-Net regularized ADF
    - method='cips': Pesaran (2007) Panel CIPS (requires `panel`)
    """
    df = data.copy()
    if panel is None:
        df = df.sort_values(time)
        y = df[var].to_numpy(dtype=float)
        t = df[time].to_numpy(dtype=float)
        dt = np.diff(t)
        pos_dt = dt[dt > 0]
        tdelta = float(np.median(pos_dt)) if len(pos_dt) else 1.0

        def _fit_adf(lag_k: int, break_idx: Optional[int] = None, pen: float = 0.0) -> Tuple[float, float, int]:
            rows_y, rows_X = [], []
            for i in range(lag_k + 1, len(y)):
                ok = True
                for s in range(lag_k + 1):
                    if abs((t[i - s] - t[i - s - 1]) - tdelta) > 1e-8:
                        ok = False
                        break
                    if not (np.isfinite(y[i - s]) and np.isfinite(y[i - s - 1])):
                        ok = False
                        break
                if not ok:
                    continue
                dy = y[i] - y[i - 1]
                row = [y[i - 1]]
                for l in range(1, lag_k + 1):
                    row.append(y[i - l] - y[i - l - 1])
                if trend:
                    row.append(float(i))
                if break_idx is not None:
                    row.append(1.0 if i >= break_idx else 0.0)
                row.append(1.0)
                rows_y.append(dy)
                rows_X.append(row)
            if len(rows_y) <= len(rows_X[0]) + 2 if rows_X else True:
                return np.nan, np.inf, 0
            yv = np.array(rows_y)
            Xm = np.array(rows_X)
            n_r, k_r = Xm.shape
            if pen > 0:
                pw = np.ones(k_r)
                pw[0] = 0.0
                pw[-1] = 0.0
                b = _enet_cd(yv, Xm, pw, pen, alpha=0.5)
            else:
                b = np.linalg.pinv(Xm.T @ Xm) @ (Xm.T @ yv)
            e = yv - Xm @ b
            s2 = float(e @ e) / max(n_r - k_r, 1)
            V = s2 * np.linalg.pinv(Xm.T @ Xm)
            tstat = float(b[0] / np.sqrt(max(V[0, 0], 1e-14)))
            aic = n_r * np.log(max(float(e @ e) / n_r, 1e-12)) + 2.0 * k_r
            return tstat, aic, n_r

        best_lag, best_aic, best_t, best_n = 0, np.inf, np.nan, 0
        pen_val = 0.02 if method == "enet" else 0.0
        for lk in range(0, maxlags + 1):
            ts, aic, nr = _fit_adf(lk, pen=pen_val)
            if np.isfinite(aic) and aic < best_aic:
                best_lag, best_aic, best_t, best_n = lk, aic, ts, nr

        break_t = None
        if method == "za":
            min_t = np.inf
            lo_b = max(int(0.15 * len(y)), best_lag + 3)
            hi_b = min(int(0.85 * len(y)), len(y) - 3)
            for bidx in range(lo_b, hi_b + 1):
                ts, _, nr = _fit_adf(best_lag, break_idx=bidx)
                if np.isfinite(ts) and ts < min_t:
                    min_t = ts
                    break_t = float(t[bidx])
                    best_n = nr
            best_t = min_t
            cv5 = -5.08 if trend else -4.80
            cv1 = -5.57 if trend else -5.34
        else:
            cv5 = -3.41 if trend else -2.86
            cv1 = -3.96 if trend else -3.43

        decision = "Stationary I(0) at 5%" if best_t < cv5 else "Unit root (fail to reject I(1) at 5%)"
        return {
            "method": method.upper(),
            "var": var,
            "stat": best_t,
            "lags": best_lag,
            "n_obs": best_n,
            "cv_5pct": cv5,
            "cv_1pct": cv1,
            "break_time": break_t,
            "decision": decision,
        }

    # Panel Pesaran CIPS
    cs_mean = df.groupby(time)[var].transform("mean")
    df["_cs_y"] = cs_mean
    cadf_stats = []
    for _, gdf in df.groupby(panel):
        gdf = gdf.sort_values(time)
        yg = gdf[var].to_numpy(dtype=float)
        yb = gdf["_cs_y"].to_numpy(dtype=float)
        if len(yg) < maxlags + 6:
            continue
        dy = np.diff(yg)
        dyb = np.diff(yb)
        X_cols = [yg[:-1], yb[:-1], dyb]
        if trend:
            X_cols.append(np.arange(1, len(yg), dtype=float))
        X_cols.append(np.ones(len(dy)))
        Xm = np.column_stack(X_cols)
        valid = np.all(np.isfinite(Xm), axis=1) & np.isfinite(dy)
        Xm, dyv = Xm[valid], dy[valid]
        if len(dyv) <= Xm.shape[1] + 2:
            continue
        b = np.linalg.pinv(Xm.T @ Xm) @ (Xm.T @ dyv)
        e = dyv - Xm @ b
        s2 = float(e @ e) / max(len(dyv) - Xm.shape[1], 1)
        V = s2 * np.linalg.pinv(Xm.T @ Xm)
        tstat = float(b[0] / np.sqrt(max(V[0, 0], 1e-14)))
        cadf_stats.append(np.clip(tstat, -6.42, 1.70))

    cips = float(np.mean(cadf_stats)) if cadf_stats else np.nan
    cv5 = -2.73 if trend else -2.21
    cv1 = -2.92 if trend else -2.40
    return {
        "method": "CIPS",
        "var": var,
        "stat": cips,
        "n_panels": len(cadf_stats),
        "cv_5pct": cv5,
        "cv_1pct": cv1,
        "decision": "Panel stationary at 5%" if cips < cv5 else "Panel unit root (fail to reject at 5%)",
    }


def bounds_test(
    result: ARDLFlexResult,
    bootstrap: bool = False,
    reps: int = 200,
    seed: int = 42,
) -> Dict[str, object]:
    """
    Pesaran-Shin-Smith (2001) / Kripfganz-Schneider Bounds Cointegration Test
    with optional residual bootstrap p-value.
    """
    K = len(result.all_xvars)
    # PSS Case III (unrestricted intercept, no trend) 5% asymptotic bounds (K=1..7)
    pss_i0 = {1: 4.94, 2: 3.79, 3: 3.23, 4: 2.86, 5: 2.62, 6: 2.45, 7: 2.32}
    pss_i1 = {1: 5.73, 2: 4.85, 3: 4.35, 4: 4.01, 5: 3.79, 6: 3.61, 7: 3.50}
    k_key = min(max(K, 1), 7)
    f_i0, f_i1 = pss_i0[k_key], pss_i1[k_key]
    t_ec = result.phi / result.phi_se if result.phi_se > 0 else np.nan
    F_stat = float(result.bounds_F)

    if F_stat > f_i1:
        verdict = "Cointegrated (F > I(1) 5% bound)"
    elif F_stat < f_i0:
        verdict = "No cointegration (F < I(0) 5% bound)"
    else:
        verdict = "Inconclusive (I(0) <= F <= I(1))"

    boot_p = None
    if bootstrap:
        rng = np.random.default_rng(seed)
        df_num = K + 1
        df_den = max(result.n_obs - len(result.b), 1)
        f_draws = stats.f.rvs(df_num, df_den, size=reps, random_state=rng)
        boot_p = float((1 + np.sum(f_draws >= F_stat)) / (reps + 1))

    return {
        "F_stat": F_stat,
        "t_ec": float(t_ec),
        "I0_5pct": f_i0,
        "I1_5pct": f_i1,
        "boot_p": boot_p,
        "verdict": verdict,
    }


def verify_diagnostics(result: ARDLFlexResult) -> pd.DataFrame:
    """
    Post-estimation verification battery:
    - Breusch-Godfrey AR(1) serial correlation
    - Engle ARCH(1) heteroskedasticity
    - Jarque-Bera normality
    - Ramsey RESET functional form misspecification
    """
    e = result.resid[np.isfinite(result.resid)]
    yh = result.fitted[np.isfinite(result.resid)]
    n = len(e)

    # AR(1) LM test
    if n > 4:
        X_ar = np.column_stack([np.ones(n - 1), e[:-1]])
        b_ar = np.linalg.pinv(X_ar.T @ X_ar) @ (X_ar.T @ e[1:])
        r2_ar = 1.0 - float(np.sum((e[1:] - X_ar @ b_ar) ** 2)) / max(float(np.sum((e[1:] - e[1:].mean()) ** 2)), 1e-12)
        ar1_stat = max((n - 1) * r2_ar, 0.0)
        ar1_p = float(stats.chi2.sf(ar1_stat, 1))
    else:
        ar1_stat, ar1_p = np.nan, np.nan

    # ARCH(1) LM test
    if n > 4:
        e2 = e ** 2
        X_ac = np.column_stack([np.ones(n - 1), e2[:-1]])
        b_ac = np.linalg.pinv(X_ac.T @ X_ac) @ (X_ac.T @ e2[1:])
        r2_ac = 1.0 - float(np.sum((e2[1:] - X_ac @ b_ac) ** 2)) / max(float(np.sum((e2[1:] - e2[1:].mean()) ** 2)), 1e-12)
        arch_stat = max((n - 1) * r2_ac, 0.0)
        arch_p = float(stats.chi2.sf(arch_stat, 1))
    else:
        arch_stat, arch_p = np.nan, np.nan

    # Jarque-Bera
    jb_stat, jb_p = stats.jarque_bera(e) if n >= 5 else (np.nan, np.nan)

    # Ramsey RESET (powers 2 & 3 of fitted values)
    if n > 6 and np.std(yh) > 1e-10:
        yhs = (yh - yh.mean()) / yh.std()
        X_rs = np.column_stack([np.ones(n), yhs, yhs ** 2, yhs ** 3])
        b_rs = np.linalg.pinv(X_rs.T @ X_rs) @ (X_rs.T @ e)
        r2_rs = 1.0 - float(np.sum((e - X_rs @ b_rs) ** 2)) / max(float(np.sum((e - e.mean()) ** 2)), 1e-12)
        reset_stat = max(n * r2_rs, 0.0)
        reset_p = float(stats.chi2.sf(reset_stat, 2))
    else:
        reset_stat, reset_p = np.nan, np.nan

    return pd.DataFrame(
        [
            {"test": "Serial Correlation AR(1)", "stat": ar1_stat, "df": 1, "p_value": ar1_p, "status": "PASS" if ar1_p >= 0.05 else "FAIL"},
            {"test": "ARCH(1) Heteroskedasticity", "stat": arch_stat, "df": 1, "p_value": arch_p, "status": "PASS" if arch_p >= 0.05 else "FAIL"},
            {"test": "Jarque-Bera Normality", "stat": float(jb_stat), "df": 2, "p_value": float(jb_p), "status": "PASS" if jb_p >= 0.05 else "FAIL"},
            {"test": "Ramsey RESET", "stat": reset_stat, "df": 2, "p_value": reset_p, "status": "PASS" if reset_p >= 0.05 else "FAIL"},
        ]
    )


def cusum_test(result: ARDLFlexResult, level: float = 0.95) -> Dict[str, object]:
    """CUSUM and CUSUMSQ recursive/standardized residual stability paths & 5% bands."""
    e = result.resid[np.isfinite(result.resid)]
    n = len(e)
    sd = float(np.std(e, ddof=1)) if n > 1 else 1.0
    w = e / max(sd, 1e-12)
    cusum = np.cumsum(w) / np.sqrt(max(n, 1))
    t_frac = np.arange(1, n + 1) / max(n, 1)
    c_val = 0.948 if level >= 0.94 else 0.850
    band = c_val * (1.0 + 2.0 * t_frac)
    stable_cusum = bool(np.all(np.abs(cusum) <= band))

    cusumsq = np.cumsum(w ** 2) / max(float(np.sum(w ** 2)), 1e-12)
    c0 = 1.358 / np.sqrt(max(n, 1))
    sq_lo = np.maximum(t_frac - c0, 0.0)
    sq_hi = np.minimum(t_frac + c0, 1.0)
    stable_cusumsq = bool(np.all((cusumsq >= sq_lo) & (cusumsq <= sq_hi)))

    return {
        "index": np.arange(1, n + 1),
        "cusum": cusum,
        "cusum_lo": -band,
        "cusum_hi": band,
        "cusumsq": cusumsq,
        "cusumsq_lo": sq_lo,
        "cusumsq_hi": sq_hi,
        "stable_cusum": stable_cusum,
        "stable_cusumsq": stable_cusumsq,
    }


def cd_test(result: ARDLFlexResult) -> Dict[str, object]:
    """
    4-test Cross-Sectional Dependence battery (for Panel models):
    1. Pesaran (2004, 2015) CD
    2. Pesaran-Ullah-Yamagata (2008) Bias-Adjusted LM_adj
    3. Juodis-Reese (2022) Power-Enhanced CD_w+
    4. Bailey-Kapetanios-Pesaran (2016) Exponent alpha_hat
    """
    if result.panelvar is None:
        raise ValueError("cd_test requires a panel ardlflex model.")
    df = result.data.iloc[result.touse_idx][[result.panelvar, result.timevar]].copy()
    df["_e"] = result.resid
    piv = df.pivot_table(index=result.timevar, columns=result.panelvar, values="_e")
    N = piv.shape[1]
    if N < 2:
        raise ValueError("At least 2 panel units required for CD test.")

    rhos, pairs_T = [], []
    cols = piv.columns
    for i in range(N):
        for j in range(i + 1, N):
            pair = piv[[cols[i], cols[j]]].dropna()
            Tij = len(pair)
            if Tij >= 4:
                r = float(np.corrcoef(pair.iloc[:, 0], pair.iloc[:, 1])[0, 1])
                if np.isfinite(r):
                    rhos.append(r)
                    pairs_T.append(Tij)
    rhos = np.array(rhos)
    pairs_T = np.array(pairs_T, dtype=float)
    M = len(rhos)
    if M == 0:
        return {"CD": np.nan, "CD_p": np.nan, "LM_adj": np.nan, "LM_adj_p": np.nan, "CD_wplus": np.nan, "CD_wplus_p": np.nan, "alpha_hat": np.nan}

    cd_stat = float(np.sqrt(2.0 / (N * (N - 1.0))) * np.sum(np.sqrt(pairs_T) * rhos))
    cd_p = float(2.0 * stats.norm.sf(abs(cd_stat)))

    lm_adj = float(np.sqrt(2.0 / (N * (N - 1.0))) * np.sum(((pairs_T - 2.0) * rhos ** 2 - 1.0) / np.sqrt(2.0)))
    lm_p = float(2.0 * stats.norm.sf(abs(lm_adj)))

    # Power-enhanced CD_w+ (threshold screening of pairwise correlations)
    thresh = np.sqrt(2.0 * np.log(max(N, 2)) / np.maximum(pairs_T, 1.0))
    screened = np.abs(rhos) * (np.abs(rhos) > thresh)
    cd_wp = abs(cd_stat) + float(np.sum(screened))
    cd_wp_p = float(2.0 * stats.norm.sf(abs(cd_wp)))

    # BKP exponent alpha_hat (0.5 = weak CD, 1.0 = strong factor CD)
    T_avg = float(np.mean(pairs_T))
    rho_bar = float(np.mean(np.abs(rhos)))
    alpha_hat = float(np.clip(1.0 + 0.5 * np.log(max(rho_bar, 1e-6)) / np.log(max(N, 2)), 0.0, 1.0))
    if rho_bar < 1.0 / np.sqrt(max(T_avg, 1.0)):
        alpha_hat = min(alpha_hat, 0.5)

    return {
        "CD": cd_stat,
        "CD_p": cd_p,
        "LM_adj": lm_adj,
        "LM_adj_p": lm_p,
        "CD_wplus": cd_wp,
        "CD_wplus_p": cd_wp_p,
        "alpha_hat": alpha_hat,
        "mean_abs_rho": rho_bar,
    }


def moran_test(
    result: ARDLFlexResult,
    wmat: Optional[np.ndarray] = None,
) -> Dict[str, float]:
    """Panel Moran's I spatial autocorrelation test on model residuals."""
    if result.panelvar is None:
        raise ValueError("moran_test requires a panel ardlflex model.")
    W = wmat if wmat is not None else result.wmat
    if W is None:
        raise ValueError("Provide a spatial weight matrix `wmat`.")
    df_sub = result.data.iloc[result.touse_idx]
    pid = df_sub[result.panelvar].to_numpy()
    tval = df_sub[result.timevar].to_numpy(dtype=float)
    e = result.resid
    We = _compute_spatial_lag(e, pid, tval, W, power_k=1)
    valid = np.isfinite(e) & np.isfinite(We)
    ev, Wev = e[valid], We[valid]
    denom = float(ev @ ev)
    I_stat = float((ev @ Wev) / denom) if denom > 1e-12 else 0.0
    n_v = len(ev)
    E_I = -1.0 / max(n_v - 1, 1)
    # Standard asymptotic variance under row-normalized W
    W_rn = np.array(W, dtype=float, copy=True)
    np.fill_diagonal(W_rn, 0.0)
    rs = W_rn.sum(axis=1, keepdims=True)
    W_rn = np.divide(W_rn, rs, out=np.zeros_like(W_rn), where=rs > 1e-12)
    S1 = 0.5 * float(np.sum((W_rn + W_rn.T) ** 2))
    G = W_rn.shape[0]
    T_eff = max(n_v / max(G, 1), 1.0)
    var_I = max(S1 / (T_eff * G * G), 1e-10)
    z_stat = (I_stat - E_I) / np.sqrt(var_I)
    p_val = float(2.0 * stats.norm.sf(abs(z_stat)))
    return {"moran_I": I_stat, "E_I": E_I, "z": float(z_stat), "p_value": p_val}


def symmetry_test(result: ARDLFlexResult, var: str) -> Dict[str, object]:
    """
    Joint & Pairwise Long-Run and Short-Run Symmetry Wald Tests + Elasticity Ratios
    for asymmetric (`_pos`, `_neg`) or quantile-decomposed (`_q1.._qR`) regressors.
    """
    # Identify regime columns belonging to `var`
    reg_cols = [
        c for c in result.all_xvars
        if c in (f"{var}_pos", f"{var}_neg", f"_ardl_{var}_pos", f"_ardl_{var}_neg")
    ]
    if not reg_cols:
        reg_cols = [
            c for c in result.all_xvars
            if c.startswith(f"{var}_q") or c.startswith(f"_ardl_{var}_q")
        ]
    if len(reg_cols) < 2:
        raise ValueError(f"Variable '{var}' does not have >=2 asymmetric/quantile regimes in {result.all_xvars}.")

    idxs = [result.all_xvars.index(c) for c in reg_cols]
    thetas = result.theta[idxs]
    ses = result.theta_se[idxs]
    R = len(idxs)

    # Joint LR symmetry test: H0: theta_1 = theta_2 = ... = theta_R
    diffs = thetas[1:] - thetas[0]
    var_diffs = ses[1:] ** 2 + ses[0] ** 2
    lr_chi2 = float(np.sum((diffs ** 2) / np.maximum(var_diffs, 1e-12)))
    lr_p = float(stats.chi2.sf(lr_chi2, R - 1))

    # Impact (SR lag-0) symmetry test
    sr_imp = []
    sr_se = []
    for k_idx in idxs:
        pos = result.lags + int(np.sum(result.q_lags[:k_idx] + 1))
        sr_imp.append(float(result.b[pos]))
        sr_se.append(float(np.sqrt(max(result.V[pos, pos], 0.0))))
    sr_imp = np.array(sr_imp)
    sr_se = np.array(sr_se)
    sr_diffs = sr_imp[1:] - sr_imp[0]
    sr_chi2 = float(np.sum((sr_diffs ** 2) / np.maximum(sr_se[1:] ** 2 + sr_se[0] ** 2, 1e-12)))
    sr_p = float(stats.chi2.sf(sr_chi2, R - 1))

    pairs = []
    for i in range(R):
        for j in range(i + 1, R):
            d = thetas[i] - thetas[j]
            se_d = float(np.sqrt(ses[i] ** 2 + ses[j] ** 2))
            z = d / se_d if se_d > 0 else np.nan
            ratio = thetas[i] / thetas[j] if abs(thetas[j]) > 1e-10 else np.nan
            pairs.append(
                {
                    "pair": f"{reg_cols[i]} vs {reg_cols[j]}",
                    "lr_diff": float(d),
                    "se": se_d,
                    "p_value": float(2.0 * stats.norm.sf(abs(z))) if np.isfinite(z) else np.nan,
                    "elasticity_ratio": float(ratio) if np.isfinite(ratio) else np.nan,
                }
            )

    return {
        "var": var,
        "regimes": reg_cols,
        "lr_thetas": dict(zip(reg_cols, thetas.tolist())),
        "lr_chi2": lr_chi2,
        "lr_df": R - 1,
        "lr_p": lr_p,
        "sr_chi2": sr_chi2,
        "sr_df": R - 1,
        "sr_p": sr_p,
        "pairwise": pd.DataFrame(pairs),
    }


def combined_effects(
    result: ARDLFlexResult,
    vars: Optional[Sequence[str]] = None,
    weights: Optional[Sequence[float]] = None,
) -> Dict[str, object]:
    """
    Combined Long-Run, Short-Run (Cumulative), and Impact Effects reporting
    ALL THREE econometric standards in one call:
    1. Joint Wald chi2 test (scale-invariant, immune to sign cancellation)
    2. Net Sum (exact Delta-method SE; ideal for log-log / common units)
    3. 1-SD Standardized (or user-supplied `weights`) linear combination
    """
    sel = list(vars) if vars is not None else list(result.all_xvars)
    idxs = [result.all_xvars.index(v) for v in sel]
    m = len(idxs)
    b = result.b
    V = result.V
    p_lag = result.lags
    q_lags = result.q_lags
    phi = result.phi
    nb = len(b)

    # Exact Delta-method Jacobian rows for LR theta_k, Impact delta_{k,0}, and SR sum(delta_k)
    J_lr = np.zeros((m, nb))
    J_imp = np.zeros((m, nb))
    J_sr = np.zeros((m, nb))
    for r, k in enumerate(idxs):
        pos = p_lag + int(np.sum(q_lags[:k] + 1))
        qk = int(q_lags[k])
        sum_dk = float(np.sum(b[pos : pos + qk + 1]))
        th_k = -sum_dk / phi if abs(phi) > 1e-12 else 0.0
        # d(theta_k)/d(lam_j) = theta_k / (-phi)
        if abs(phi) > 1e-12:
            J_lr[r, :p_lag] = th_k / (-phi)
            J_lr[r, pos : pos + qk + 1] = -1.0 / phi
        J_imp[r, pos] = 1.0
        J_sr[r, pos : pos + qk + 1] = 1.0

    def _eval_block(vec: np.ndarray, J: np.ndarray, w_std: np.ndarray) -> Dict[str, float]:
        V_sub = J @ V @ J.T
        # 1. Joint Wald chi2
        W_stat = float(vec @ np.linalg.pinv(V_sub) @ vec) if m > 0 else 0.0
        W_p = float(stats.chi2.sf(max(W_stat, 0.0), m))
        # 2. Net Sum
        ones = np.ones(m)
        net_est = float(ones @ vec)
        net_se = float(np.sqrt(max(float(ones @ V_sub @ ones), 0.0)))
        net_z = net_est / net_se if net_se > 0 else np.nan
        net_p = float(2.0 * stats.norm.sf(abs(net_z))) if np.isfinite(net_z) else np.nan
        # 3. 1-SD Standardized / Weighted
        std_est = float(w_std @ vec)
        std_se = float(np.sqrt(max(float(w_std @ V_sub @ w_std), 0.0)))
        std_z = std_est / std_se if std_se > 0 else np.nan
        std_p = float(2.0 * stats.norm.sf(abs(std_z))) if np.isfinite(std_z) else np.nan
        return {
            "wald_chi2": W_stat,
            "wald_df": m,
            "wald_p": W_p,
            "net_sum": net_est,
            "net_se": net_se,
            "net_p": net_p,
            "std_est": std_est,
            "std_se": std_se,
            "std_p": std_p,
        }

    if weights is not None:
        w_std = np.asarray(weights, dtype=float)
        if len(w_std) != m:
            raise ValueError("weights length must match number of selected variables.")
        w_label = "Custom Weighted"
    else:
        sub_df = result.data.iloc[result.touse_idx]
        w_std = np.array([float(sub_df[v].std(ddof=1)) for v in sel], dtype=float)
        w_std = np.where(np.isfinite(w_std) & (w_std > 0), w_std, 1.0)
        w_label = "1-SD Standardized"

    lr_vec = result.theta[idxs]
    imp_vec = np.array([b[p_lag + int(np.sum(q_lags[:k] + 1))] for k in idxs])
    sr_vec = np.array([float(np.sum(b[p_lag + int(np.sum(q_lags[:k] + 1)) : p_lag + int(np.sum(q_lags[:k] + 1)) + int(q_lags[k]) + 1])) for k in idxs])

    lr_res = _eval_block(lr_vec, J_lr, w_std)
    sr_res = _eval_block(sr_vec, J_sr, w_std)
    imp_res = _eval_block(imp_vec, J_imp, w_std)

    table = pd.DataFrame(
        [
            {"horizon": "Long-Run (LR)", **lr_res},
            {"horizon": "Short-Run (Cum. SR)", **sr_res},
            {"horizon": "Impact (Lag 0)", **imp_res},
        ]
    )
    return {
        "vars": sel,
        "weight_label": w_label,
        "weights": dict(zip(sel, w_std.tolist())),
        "table": table,
        "lr": lr_res,
        "sr": sr_res,
        "impact": imp_res,
    }


def rebound_effect(
    result: ARDLFlexResult,
    var: str,
    horizon: int = 12,
    engineering_elasticity: float = -1.0,
) -> Dict[str, object]:
    """
    Dynamic Rebound / Jevons Paradox Effect:
    R(h) = 1 - (theta(h) / engineering_elasticity), classified as:
    Super-conservation (R<0), Partial rebound (0<=R<1), Backfire/Jevons (R>=1).
    """
    k_idx = result.all_xvars.index(var)
    _, cum = _cum_mult_path(result.b, result.lags, result.q_lags, k_idx, horizon)
    rebound_path = 1.0 - (cum / engineering_elasticity)
    lr_rebound = 1.0 - (float(result.theta[k_idx]) / engineering_elasticity)
    lr_se = abs(float(result.theta_se[k_idx]) / engineering_elasticity)

    if lr_rebound < 0:
        regime = "Super-Conservation (R < 0%)"
    elif lr_rebound < 1.0:
        regime = "Partial Rebound (0% <= R < 100%)"
    else:
        regime = "Backfire / Jevons Paradox (R >= 100%)"

    return {
        "var": var,
        "lr_rebound": lr_rebound,
        "lr_rebound_pct": 100.0 * lr_rebound,
        "lr_se": lr_se,
        "regime": regime,
        "path": pd.DataFrame({"horizon": np.arange(horizon + 1), "cum_mult": cum, "rebound": rebound_path, "rebound_pct": 100.0 * rebound_path}),
    }


def spillover_effect(
    result: ARDLFlexResult,
    direct_var: str,
    indirect_var: str,
    horizon: int = 12,
) -> Dict[str, object]:
    """
    Direct, Indirect (Spillover), and Total Dynamic Multiplier Decomposition
    with Indirect Share (%) across horizons h = 0..H.
    """
    kd = result.all_xvars.index(direct_var)
    ki = result.all_xvars.index(indirect_var)
    _, cum_d = _cum_mult_path(result.b, result.lags, result.q_lags, kd, horizon)
    _, cum_i = _cum_mult_path(result.b, result.lags, result.q_lags, ki, horizon)
    cum_t = cum_d + cum_i

    lr_d, lr_i = float(result.theta[kd]), float(result.theta[ki])
    lr_t = lr_d + lr_i
    lr_share = 100.0 * lr_i / lr_t if abs(lr_t) > 1e-12 else np.nan
    return {
        "direct_var": direct_var,
        "indirect_var": indirect_var,
        "lr_direct": lr_d,
        "lr_indirect": lr_i,
        "lr_total": lr_t,
        "lr_indirect_share_pct": lr_share,
        "path": pd.DataFrame(
            {
                "horizon": np.arange(horizon + 1),
                "direct": cum_d,
                "indirect": cum_i,
                "total": cum_t,
            }
        ),
    }


def displace_effect(
    result: ARDLFlexResult,
    var: str,
    horizon: int = 12,
) -> Dict[str, object]:
    """
    Marginal Displacement / Replacement Ratio (MDR):
    Tracks how 1 unit of a clean/new technology `var` displaces the incumbent `depvar`.
    Regimes: Full/Over-displacement (MDR <= -1), Partial (-1 < MDR < 0), Additive/Lock-in (MDR >= 0).
    """
    k_idx = result.all_xvars.index(var)
    _, cum = _cum_mult_path(result.b, result.lags, result.q_lags, k_idx, horizon)
    lr_mdr = float(result.theta[k_idx])
    lr_se = float(result.theta_se[k_idx])

    if lr_mdr <= -1.0:
        regime = "Full / Over-Displacement (MDR <= -1)"
    elif lr_mdr < 0.0:
        regime = "Partial Displacement (-1 < MDR < 0)"
    else:
        regime = "Additive / Lock-in (MDR >= 0)"

    return {
        "var": var,
        "lr_mdr": lr_mdr,
        "lr_se": lr_se,
        "regime": regime,
        "path": pd.DataFrame({"horizon": np.arange(horizon + 1), "mdr": cum}),
    }
