"""
Novel econometric modules for ardlflex (Python):
  1. decompose_effects  -- Dynamic Variance & Historical Level Contribution Decomposition
  2. decouple_effect    -- Dynamic Tapio (2005) Elasticity Decoupling / Coupling Index
  3. policy_effect      -- Dynamic Policy Intervention, Cumulative AUC & Persistence Evaluator
  4. endog_audit        -- Reverse Causality Ratio (RCR), Lead-Exogeneity & Oster (2019) OVB Audit
  5. flex_causality     -- Hybrid Nonlinear, Multi-Horizon & ECM Omnibus Causality (HNMS-Causality)
  6. shock_screen       -- Pre-NARDL Large-Shock, Heavy-Tail & Asymmetry Screening Test

Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
ORCID:  https://orcid.org/0000-0001-5035-5983
Email:  asumadusarkodiesamuel@yahoo.com
"""

from __future__ import annotations
from typing import Dict, List, Optional, Sequence
import numpy as np
import pandas as pd
from scipy import stats

from .core import ARDLFlex, ARDLFlexResult, _cum_mult_path
from .forecast import counterfactual


def decompose_effects(result: ARDLFlexResult) -> Dict[str, object]:
    """
    Dynamic Variance & Historical Level Contribution Decomposition of a fitted ARDL model.
    Partitions explained variation into AR inertia, each regressor's dynamic contribution,
    structural breaks / deterministic components, and unexplained residuals.
    """
    df_sub = result.data.iloc[result.touse_idx]
    y = df_sub[result.depvar].to_numpy(dtype=float)
    y_var = max(float(np.var(y, ddof=1)), 1e-12)
    resid = result.resid
    fitted = result.fitted

    # Reconstruct component contributions using long-run equilibrium & lag blocks
    y_full = result.data[result.depvar].to_numpy(dtype=float)
    t_idx = result.touse_idx
    p_lag = result.lags
    q_lags = result.q_lags
    b = result.b

    # AR persistence contribution
    ar_comp = np.zeros(len(t_idx))
    for j in range(1, p_lag + 1):
        ar_comp += b[j - 1] * y_full[t_idx - j]

    comps: Dict[str, np.ndarray] = {"AR_Persistence": ar_comp}
    pos = p_lag
    for k, xv in enumerate(result.all_xvars):
        x_full = result.data[xv].to_numpy(dtype=float)
        qk = int(q_lags[k])
        c_k = np.zeros(len(t_idx))
        for l in range(qk + 1):
            c_k += b[pos + l] * x_full[t_idx - l]
        comps[xv] = c_k
        pos += qk + 1

    # Remaining deterministic / break / FE contribution
    sum_tracked = sum(comps.values())
    det_comp = fitted - sum_tracked
    comps["Breaks_FE_Const"] = det_comp

    # Covariance-based exact variance share: Cov(comp_m, y) / Var(y) sums identically to R^2
    rows = []
    for name, vec in comps.items():
        cov_vy = float(np.cov(vec, y, ddof=1)[0, 1]) if len(y) > 1 else 0.0
        var_share_pct = 100.0 * cov_vy / y_var
        lvl_change = float(vec[-1] - vec[0]) if len(vec) > 1 else 0.0
        rows.append(
            {
                "component": name,
                "var_share_pct": var_share_pct,
                "mean_level": float(np.mean(vec)),
                "net_change": lvl_change,
            }
        )
    res_cov = float(np.cov(resid, y, ddof=1)[0, 1]) if len(y) > 1 else 0.0
    rows.append(
        {
            "component": "Unexplained_Residual",
            "var_share_pct": 100.0 * res_cov / y_var,
            "mean_level": float(np.mean(resid)),
            "net_change": float(resid[-1] - resid[0]) if len(resid) > 1 else 0.0,
        }
    )

    tab = pd.DataFrame(rows)
    return {
        "r2_pct": 100.0 * result.r2,
        "table": tab,
        "components": comps,
    }


def _classify_tapio(elast: float, driver_growth: float = 1.0) -> str:
    """Classify an elasticity into one of the 8 Tapio (2005) decoupling/coupling states."""
    if driver_growth >= 0:
        if elast < 0.0:
            return "Strong Decoupling (e < 0, growth > 0)"
        if elast < 0.8:
            return "Weak Decoupling (0 <= e < 0.8)"
        if elast <= 1.2:
            return "Expansive Coupling (0.8 <= e <= 1.2)"
        return "Expansive Negative Decoupling (e > 1.2)"
    else:
        if elast < 0.0:
            return "Strong Negative Decoupling (e < 0, growth < 0)"
        if elast < 0.8:
            return "Weak Negative Decoupling (0 <= e < 0.8)"
        if elast <= 1.2:
            return "Recessive Coupling (0.8 <= e <= 1.2)"
        return "Recessive Decoupling (e > 1.2)"


def decouple_effect(
    result: ARDLFlexResult,
    driver_var: str,
    horizon: int = 12,
    driver_growth: Optional[float] = None,
) -> Dict[str, object]:
    """
    Dynamic Tapio (2005) Decoupling / Coupling Analysis derived directly from ARDL
    dynamic cumulative elasticities e(h) and Long-Run equilibrium theta.
    """
    if driver_var not in result.all_xvars:
        raise ValueError(f"driver_var '{driver_var}' not in {result.all_xvars}.")
    k_idx = result.all_xvars.index(driver_var)
    _, cum = _cum_mult_path(result.b, result.lags, result.q_lags, k_idx, horizon)

    if driver_growth is None:
        xv = result.data.iloc[result.touse_idx][driver_var].to_numpy(dtype=float)
        driver_growth = float(xv[-1] - xv[0]) if len(xv) > 1 else 1.0

    lr_e = float(result.theta[k_idx])
    lr_se = float(result.theta_se[k_idx])
    sr_e = float(cum[0])

    # Wald test against Coupling threshold e = 1.0 and Decoupling threshold e = 0.0
    z_vs_1 = (lr_e - 1.0) / lr_se if lr_se > 0 else np.nan
    p_vs_1 = float(2.0 * stats.norm.sf(abs(z_vs_1))) if np.isfinite(z_vs_1) else np.nan

    path_df = pd.DataFrame(
        {
            "horizon": np.arange(horizon + 1),
            "elasticity": cum,
            "state": [_classify_tapio(float(e), driver_growth) for e in cum],
        }
    )

    return {
        "driver_var": driver_var,
        "driver_growth": driver_growth,
        "sr_elasticity": sr_e,
        "sr_state": _classify_tapio(sr_e, driver_growth),
        "lr_elasticity": lr_e,
        "lr_se": lr_se,
        "lr_ci95": (lr_e - 1.96 * lr_se, lr_e + 1.96 * lr_se),
        "lr_state": _classify_tapio(lr_e, driver_growth),
        "p_diff_from_coupling_1": p_vs_1,
        "path": path_df,
    }


def policy_effect(
    result: ARDLFlexResult,
    policy_var: Optional[str] = None,
    shock_mag: float = 1.0,
    pct: bool = False,
    nobreak: bool = False,
    horizon: int = 12,
    reps: int = 200,
    seed: int = 42,
) -> Dict[str, object]:
    """
    Dynamic Policy Intervention & Cumulative Impact Evaluator:
    Computes Immediate Impact, Long-Run Equilibrium Policy Effect, Cumulative AUC
    (Total Policy Effect over h=1..H), and Monte Carlo 95% CIs.
    """
    if nobreak:
        cf = counterfactual(result, nobreak=True, horizon=horizon, reps=reps, seed=seed)
        # Policy effect = Actual (with break) - No-Break Counterfactual = -diff
        eff = -cf["diff"].to_numpy()
        eff_lo = -cf["diff_hi"].to_numpy()
        eff_hi = -cf["diff_lo"].to_numpy()
        lr_eff = float(eff[-1])
        label = "Structural Policy Break Intervention"
    else:
        if policy_var is None:
            policy_var = result.all_xvars[0]
        cf = counterfactual(result, shock={policy_var: shock_mag}, pct=pct, horizon=horizon, reps=reps, seed=seed)
        eff = cf["diff"].to_numpy()
        eff_lo = cf["diff_lo"].to_numpy()
        eff_hi = cf["diff_hi"].to_numpy()
        k_idx = result.all_xvars.index(policy_var)
        lr_eff = float(result.theta[k_idx] * shock_mag) if not pct else float(eff[-1])
        label = f"Policy Shock ({policy_var}: {shock_mag:+.2f}{'%' if pct else ''})"

    imm = float(eff[0])
    cum_auc = float(np.sum(eff))
    cum_lo = float(np.sum(eff_lo))
    cum_hi = float(np.sum(eff_hi))

    return {
        "policy": label,
        "immediate_impact": imm,
        "long_run_effect": lr_eff,
        "cumulative_auc": cum_auc,
        "cumulative_auc_ci95": (cum_lo, cum_hi),
        "halflife": result.halflife,
        "path": pd.DataFrame(
            {
                "horizon": np.arange(1, len(eff) + 1),
                "policy_effect": eff,
                "ci_lo": eff_lo,
                "ci_hi": eff_hi,
                "cumulative_effect": np.cumsum(eff),
            }
        ),
    }


def endog_audit(
    result: ARDLFlexResult,
    var: str,
    rmax_mult: float = 1.3,
) -> Dict[str, object]:
    """
    Novel Reverse Causality & Omitted-Variable Bias (OVB) Audit:
    1. Reverse Causality Ratio (RCR): Compares forward (var -> depvar) vs. reverse
       (depvar -> var) dynamic ARDL Wald F-statistics + Lead-Exogeneity test (var_{t+1}).
    2. Oster (2019) OVB Sensitivity Audit: Computes breakdown point delta* and
       bias-adjusted long-run elasticity theta*(delta=1, R_max), plus Robustness Value (RV).
    """
    if var not in result.all_xvars:
        raise ValueError(f"Variable '{var}' not found in {result.all_xvars}.")

    df = result.data.copy()
    k_idx = result.all_xvars.index(var)
    other_x = [v for v in result.all_xvars if v != var]

    # --- Part A: Reverse Causality & Lead-Exogeneity ---
    # Forward F (joint significance of var lags in main model)
    pos = result.lags + int(np.sum(result.q_lags[:k_idx] + 1))
    qk = int(result.q_lags[k_idx])
    idx_fwd = np.arange(pos, pos + qk + 1)
    bf = result.b[idx_fwd]
    Vf = result.V[np.ix_(idx_fwd, idx_fwd)]
    F_fwd = float(bf @ np.linalg.pinv(Vf) @ bf) / max(len(idx_fwd), 1)
    p_fwd = float(stats.f.sf(max(F_fwd, 0.0), len(idx_fwd), max(result.n_obs - len(result.b), 1)))

    # Reverse ARDL: var on depvar (+ controls)
    rev_indep = [result.depvar] + other_x
    rev_res = ARDLFlex(
        var, rev_indep, timevar=result.timevar, panelvar=result.panelvar,
        lags=result.lags, alags=int(qk), model_type=result.model_type, vce=result.vce,
    ).fit(df)
    idx_rev = np.arange(rev_res.lags, rev_res.lags + int(rev_res.q_lags[0]) + 1)
    br = rev_res.b[idx_rev]
    Vr = rev_res.V[np.ix_(idx_rev, idx_rev)]
    F_rev = float(br @ np.linalg.pinv(Vr) @ br) / max(len(idx_rev), 1)
    p_rev = float(stats.f.sf(max(F_rev, 0.0), len(idx_rev), max(rev_res.n_obs - len(rev_res.b), 1)))

    rcr = F_rev / max(F_fwd + F_rev, 1e-12)
    if p_fwd < 0.05 and p_rev >= 0.05:
        rc_verdict = f"Unidirectional ({var} -> {result.depvar}; no reverse causality)"
    elif p_fwd >= 0.05 and p_rev < 0.05:
        rc_verdict = f"Reverse Causality Detected ({result.depvar} -> {var})"
    elif p_fwd < 0.05 and p_rev < 0.05:
        rc_verdict = f"Bidirectional Feedback ({var} <-> {result.depvar}; IV recommended)"
    else:
        rc_verdict = "Weak/Independent Dynamic Link"

    # Lead-exogeneity test: regress residuals on lead x_{t+1}
    x_full = df[var].to_numpy(dtype=float)
    lead_x = np.full(len(df), np.nan)
    lead_x[:-1] = x_full[1:]
    if result.panelvar is not None:
        ids = df[result.panelvar].to_numpy()
        lead_x[:-1] = np.where(ids[:-1] == ids[1:], x_full[1:], np.nan)
    lx_sub = lead_x[result.touse_idx]
    ok_l = np.isfinite(lx_sub) & np.isfinite(result.resid)
    if np.sum(ok_l) > 5:
        Xl = np.column_stack([np.ones(np.sum(ok_l)), lx_sub[ok_l]])
        bl = np.linalg.pinv(Xl.T @ Xl) @ (Xl.T @ result.resid[ok_l])
        el = result.resid[ok_l] - Xl @ bl
        s2l = float(el @ el) / max(len(el) - 2, 1)
        Vl = s2l * np.linalg.pinv(Xl.T @ Xl)
        t_lead = float(bl[1] / np.sqrt(max(Vl[1, 1], 1e-12)))
        p_lead = float(2.0 * stats.norm.sf(abs(t_lead)))
    else:
        t_lead, p_lead = np.nan, np.nan

    # --- Part B: Oster (2019) Omitted-Variable Bias Sensitivity ---
    # Short (uncontrolled) ARDL: depvar on var only
    short_res = ARDLFlex(
        result.depvar, [var], timevar=result.timevar, panelvar=result.panelvar,
        lags=result.lags, alags=int(qk), model_type=result.model_type, vce=result.vce,
    ).fit(df)
    beta_tilde = float(result.theta[k_idx])
    beta_short = float(short_res.theta[0])
    R_tilde = float(result.r2)
    R_short = float(short_res.r2)
    R_max = min(rmax_mult * R_tilde, 1.0)

    denom_oster = (beta_short - beta_tilde) * max(R_max - R_tilde, 1e-8)
    if abs(denom_oster) > 1e-10 and abs(R_tilde - R_short) > 1e-8:
        oster_delta = (beta_tilde * (R_tilde - R_short)) / denom_oster
        beta_adj = beta_tilde - (beta_short - beta_tilde) * ((R_max - R_tilde) / max(R_tilde - R_short, 1e-8))
    else:
        oster_delta = np.inf
        beta_adj = beta_tilde

    # Cinelli-Hazlett style partial R^2 Robustness Value (RV)
    t_lr = abs(beta_tilde / max(float(result.theta_se[k_idx]), 1e-12))
    df_r = max(result.n_obs - len(result.b), 1)
    f2 = (t_lr ** 2) / df_r
    rv = 0.5 * (np.sqrt(f2 ** 2 + 4.0 * f2) - f2)

    ovb_verdict = (
        "Robust to OVB (|delta*| >= 1)"
        if (not np.isfinite(oster_delta) or abs(oster_delta) >= 1.0)
        else "Sensitive to OVB (|delta*| < 1; add controls or IV)"
    )

    return {
        "var": var,
        "F_forward": F_fwd,
        "p_forward": p_fwd,
        "F_reverse": F_rev,
        "p_reverse": p_rev,
        "reverse_causality_ratio": rcr,
        "lead_exog_t": t_lead,
        "lead_exog_p": p_lead,
        "rc_verdict": rc_verdict,
        "beta_short": beta_short,
        "beta_controlled": beta_tilde,
        "R_short": R_short,
        "R_controlled": R_tilde,
        "R_max": R_max,
        "oster_delta": float(oster_delta),
        "oster_beta_adj": float(beta_adj),
        "robustness_value_rv": float(rv),
        "ovb_verdict": ovb_verdict,
    }


def flex_causality(
    data: pd.DataFrame,
    cause: str,
    effect: str,
    timevar: str,
    panelvar: Optional[str] = None,
    lags: int = 2,
    dmax: int = 1,
    controls: Optional[Sequence[str]] = None,
) -> Dict[str, object]:
    """
    ARDL-Flex Hybrid Nonlinear, Multi-Horizon & ECM Omnibus Causality Test (HNMS-Causality).
    Combines three orthogonal dimensions via the Cauchy Combination Test (valid under
    arbitrary cross-test dependence, strictly more powerful than linear Granger/TY):
      1. Lag-Augmented Toda-Yamamoto (1995) Linear Wald (p + dmax, safe for I(0)/I(1))
      2. Nonlinear Asymmetric / Tail-Regime Causality Wald (x+, x- partial sums)
      3. Long-Run ECM Cointegrating Causality (phi * theta_x != 0)
    """
    ctrls = list(controls) if controls else []
    mtype = "dfe" if panelvar else "ts"

    # 1. Toda-Yamamoto (p + dmax) linear Wald on first `lags` lags of `cause`
    ty_res = ARDLFlex(
        effect, [cause] + ctrls, timevar=timevar, panelvar=panelvar,
        lags=lags + dmax, alags=lags + dmax, model_type=mtype, vce="hac" if not panelvar else "cluster",
    ).fit(data)
    pos_c = ty_res.lags
    idx_ty = np.arange(pos_c + 1, pos_c + lags + 1)  # L1..Lp of cause
    b_ty = ty_res.b[idx_ty]
    V_ty = ty_res.V[np.ix_(idx_ty, idx_ty)]
    chi2_ty = float(b_ty @ np.linalg.pinv(V_ty) @ b_ty)
    p_ty = float(stats.chi2.sf(max(chi2_ty, 0.0), lags))

    # 2. Nonlinear Asymmetric Causality (asymmetric partial sums of cause)
    nl_res = ARDLFlex(
        effect, [cause] + ctrls, timevar=timevar, panelvar=panelvar,
        lags=lags, alags=lags, asymmetric=[cause], model_type=mtype,
        vce="hac" if not panelvar else "cluster",
    ).fit(data)
    # Test joint significance of all pos & neg lags of cause
    n_nl_terms = int(nl_res.q_lags[0] + 1 + nl_res.q_lags[1] + 1)
    idx_nl = np.arange(nl_res.lags, nl_res.lags + n_nl_terms)
    b_nl = nl_res.b[idx_nl]
    V_nl = nl_res.V[np.ix_(idx_nl, idx_nl)]
    chi2_nl = float(b_nl @ np.linalg.pinv(V_nl) @ b_nl)
    p_nl = float(stats.chi2.sf(max(chi2_nl, 0.0), n_nl_terms))

    # 3. Long-Run ECM Cointegrating Causality: H0: phi = 0 or theta_cause = 0
    lr_res = ARDLFlex(
        effect, [cause] + ctrls, timevar=timevar, panelvar=panelvar,
        lags=lags, alags=lags, model_type=mtype, vce="hac" if not panelvar else "cluster",
    ).fit(data)
    z_phi = abs(lr_res.phi / max(lr_res.phi_se, 1e-12))
    z_th = abs(lr_res.theta[0] / max(lr_res.theta_se[0], 1e-12))
    # Joint long-run transmission test via minimum z-score (intersection-union) & Wald product
    prod = lr_res.phi * lr_res.theta[0]
    se_prod = np.sqrt((lr_res.theta[0] * lr_res.phi_se) ** 2 + (lr_res.phi * lr_res.theta_se[0]) ** 2)
    z_lr = abs(prod / max(se_prod, 1e-12))
    p_lr = float(2.0 * stats.norm.sf(z_lr))

    # 4. Cauchy Combination Omnibus Test (Liu & Xie 2020)
    pvals = np.clip([p_ty, p_nl, p_lr], 1e-15, 1.0 - 1e-15)
    T_cauchy = float(np.mean(np.tan((0.5 - pvals) * np.pi)))
    p_omnibus = float(0.5 - np.arctan(T_cauchy) / np.pi)
    p_omnibus = float(np.clip(p_omnibus, 0.0, 1.0))

    if p_omnibus < 0.05:
        if p_nl < 0.05 and p_ty >= 0.05:
            channel = "Purely Nonlinear / Asymmetric Causality (missed by linear Granger/TY!)"
        elif p_lr < 0.05 and p_ty < 0.05:
            channel = "Strong Both Short-Run & Long-Run Causality"
        elif p_lr < 0.05:
            channel = "Long-Run Equilibrium Causality"
        else:
            channel = "Short-Run / Dynamic Causality"
        verdict = f"CAUSALITY DETECTED ({cause} -> {effect}): {channel}"
    else:
        verdict = f"No significant causality detected ({cause} -/-> {effect})"

    return {
        "cause": cause,
        "effect": effect,
        "ty_linear_chi2": chi2_ty,
        "ty_linear_p": p_ty,
        "nonlinear_chi2": chi2_nl,
        "nonlinear_p": p_nl,
        "lr_ecm_z": float(z_lr),
        "lr_ecm_p": p_lr,
        "omnibus_cauchy_stat": T_cauchy,
        "omnibus_p": p_omnibus,
        "verdict": verdict,
    }


def shock_screen(
    data: pd.DataFrame,
    var: str,
    timevar: str,
    panelvar: Optional[str] = None,
    depvar: Optional[str] = None,
    threshold_sd: float = 2.0,
) -> Dict[str, object]:
    """
    Pre-NARDL Large-Shock, Heavy-Tail & Asymmetry Screening Diagnostic.
    Tells researchers BEFORE estimating NARDL/QARDL whether the regressor exhibits
    large shocks, sign/magnitude asymmetry, or nonlinear pass-through.
    """
    df = data.sort_values([panelvar, timevar] if panelvar else [timevar]).copy()
    if panelvar:
        dx = df.groupby(panelvar)[var].diff().dropna().to_numpy(dtype=float)
    else:
        dx = df[var].diff().dropna().to_numpy(dtype=float)

    n = len(dx)
    if n < 8:
        raise ValueError("Insufficient observations for shock screening.")
    sd = float(np.std(dx, ddof=1))
    z = (dx - float(np.mean(dx))) / max(sd, 1e-12)
    n_gt2 = int(np.sum(np.abs(z) > threshold_sd))
    n_gt3 = int(np.sum(np.abs(z) > 3.0))
    pct_gt2 = 100.0 * n_gt2 / n
    pct_gt3 = 100.0 * n_gt3 / n

    skew = float(stats.skew(dx))
    ex_kurt = float(stats.kurtosis(dx))  # Fisher excess kurtosis (Normal = 0)
    jb_stat, jb_p = stats.jarque_bera(dx)

    pos_dx = dx[dx > 0]
    neg_dx = np.abs(dx[dx < 0])
    pos_mean = float(np.mean(pos_dx)) if len(pos_dx) else 0.0
    neg_mean = float(np.mean(neg_dx)) if len(neg_dx) else 0.0
    asym_ratio = pos_mean / max(neg_mean, 1e-12) if neg_mean > 0 else np.nan

    # Optional Terasvirta quadratic/cubic nonlinearity test against depvar
    nl_F, nl_p = np.nan, np.nan
    if depvar is not None and depvar in df.columns:
        if panelvar:
            dy = df.groupby(panelvar)[depvar].diff().to_numpy(dtype=float)
            dx_full = df.groupby(panelvar)[var].diff().to_numpy(dtype=float)
        else:
            dy = df[depvar].diff().to_numpy(dtype=float)
            dx_full = df[var].diff().to_numpy(dtype=float)
        ok = np.isfinite(dy) & np.isfinite(dx_full)
        dyv, dxv = dy[ok], dx_full[ok]
        dxs = (dxv - dxv.mean()) / max(dxv.std(), 1e-12)
        X0 = np.column_stack([np.ones(len(dyv)), dxs])
        X1 = np.column_stack([np.ones(len(dyv)), dxs, dxs ** 2, dxs ** 3])
        b0 = np.linalg.pinv(X0.T @ X0) @ (X0.T @ dyv)
        b1 = np.linalg.pinv(X1.T @ X1) @ (X1.T @ dyv)
        rss0 = float(np.sum((dyv - X0 @ b0) ** 2))
        rss1 = max(float(np.sum((dyv - X1 @ b1) ** 2)), 1e-12)
        nl_F = ((rss0 - rss1) / 2.0) / (rss1 / max(len(dyv) - 4, 1))
        nl_p = float(stats.f.sf(max(nl_F, 0.0), 2, max(len(dyv) - 4, 1)))

    # Decision engine
    large_shocks = (pct_gt2 >= 6.0) or (n_gt3 >= 2) or (ex_kurt > 1.5)
    asym_flag = (abs(skew) > 0.5) or (np.isfinite(asym_ratio) and (asym_ratio > 1.25 or asym_ratio < 0.80))
    nl_flag = np.isfinite(nl_p) and nl_p < 0.05

    if large_shocks and (asym_flag or nl_flag):
        rec = "Multi-Threshold Quantile-Decomposed ARDL (qdecomp, nq=4) STRONGLY RECOMMENDED (heavy-tailed large shocks + asymmetry)"
    elif asym_flag or nl_flag:
        rec = "2-Regime Asymmetric NARDL (asymmetric) RECOMMENDED"
    elif large_shocks:
        rec = "Large shocks detected: consider breaks='auto' or qdecomp (nq=3/4)"
    else:
        rec = "Linear ARDL sufficient (no severe large shocks or asymmetry detected)"

    return {
        "var": var,
        "n_diffs": n,
        "n_large_shocks_2sd": n_gt2,
        "pct_large_shocks_2sd": pct_gt2,
        "n_extreme_shocks_3sd": n_gt3,
        "pct_extreme_shocks_3sd": pct_gt3,
        "skewness": skew,
        "excess_kurtosis": ex_kurt,
        "jb_p": float(jb_p),
        "pos_neg_magnitude_ratio": float(asym_ratio) if np.isfinite(asym_ratio) else np.nan,
        "nonlinearity_F": float(nl_F) if np.isfinite(nl_F) else np.nan,
        "nonlinearity_p": float(nl_p) if np.isfinite(nl_p) else np.nan,
        "has_large_shocks": large_shocks,
        "recommendation": rec,
    }
