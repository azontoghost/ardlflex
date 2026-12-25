"""
Publication-quality graphics (journal themes) and table export for ardlflex (Python).
Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
Email: asumadusarkodiesamuel@yahoo.com
"""

from __future__ import annotations
from typing import Dict, List, Optional, Sequence, Union
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats

from .core import ARDLFlexResult, _cum_mult_path


THEMES = {
    "default": {"primary": "#1f4e79", "secondary": "#c0392b", "accent": "#27ae60", "band": "#5dade2", "grid": "#e5e8e8", "font": "DejaVu Sans"},
    "aer": {"primary": "#1b365d", "secondary": "#8b2635", "accent": "#2e6f40", "band": "#7fa1c3", "grid": "#e8eaed", "font": "DejaVu Serif"},
    "nature": {"primary": "#0072b2", "secondary": "#d55e00", "accent": "#009e73", "band": "#56b4e9", "grid": "#eceff1", "font": "DejaVu Sans"},
    "econometrica": {"primary": "#111111", "secondary": "#666666", "accent": "#333333", "band": "#bbbbbb", "grid": "#e0e0e0", "font": "DejaVu Serif"},
    "bw": {"primary": "#000000", "secondary": "#444444", "accent": "#777777", "band": "#cccccc", "grid": "#dddddd", "font": "DejaVu Sans"},
}


def _apply_theme(ax, theme: str = "default"):
    pal = THEMES.get(theme, THEMES["default"])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle="--", alpha=0.6, color=pal["grid"])
    ax.set_axisbelow(True)
    return pal


def plot_multiplier(
    result: ARDLFlexResult,
    var: Optional[str] = None,
    horizon: int = 12,
    theme: str = "default",
    save: Optional[str] = None,
    ax=None,
):
    """Plot dynamic cumulative multiplier path with LR equilibrium reference line."""
    v = var or result.all_xvars[0]
    k_idx = result.all_xvars.index(v)
    _, cum = _cum_mult_path(result.b, result.lags, result.q_lags, k_idx, horizon)
    h = np.arange(horizon + 1)

    created = ax is None
    if created:
        fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=150)
    else:
        fig = ax.figure
    pal = _apply_theme(ax, theme)
    ax.plot(h, cum, marker="o", lw=2.2, color=pal["primary"], label=f"Cumulative Multiplier ({v})")
    ax.axhline(result.theta[k_idx], ls="--", lw=1.4, color=pal["secondary"], label=f"LR Equilibrium ({result.theta[k_idx]:.3f})")
    ax.axhline(0.0, ls=":", lw=1.0, color="#666666")
    ax.set_title(f"Dynamic Cumulative Multiplier: {v} -> {result.depvar}", fontweight="bold")
    ax.set_xlabel("Horizon (h)")
    ax.set_ylabel("Cumulative Effect")
    ax.legend(frameon=False)
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, ax


def plot_fcast(
    fcast_df: pd.DataFrame,
    time_col: Optional[str] = None,
    theme: str = "default",
    save: Optional[str] = None,
    ax=None,
):
    """Plot dynamic h-step forecast with fan/confidence band."""
    tcol = time_col or [c for c in fcast_df.columns if c not in ("horizon", "yhat", "se", "lo", "hi")][0]
    created = ax is None
    if created:
        fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=150)
    else:
        fig = ax.figure
    pal = _apply_theme(ax, theme)
    x = fcast_df[tcol].to_numpy()
    ax.fill_between(x, fcast_df["lo"], fcast_df["hi"], color=pal["band"], alpha=0.28, label="Prediction Band")
    ax.plot(x, fcast_df["yhat"], marker="o", lw=2.2, color=pal["primary"], label="Forecast")
    ax.set_title("Dynamic ARDL Forecast", fontweight="bold")
    ax.set_xlabel(tcol)
    ax.set_ylabel("Predicted Value")
    ax.legend(frameon=False)
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, ax


def plot_counterfactual(
    cf_df: pd.DataFrame,
    theme: str = "default",
    save: Optional[str] = None,
):
    """Two-panel counterfactual plot: Baseline vs Counterfactual + Causal Gap with MC CI."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2), dpi=150)
    pal = _apply_theme(ax1, theme)
    _apply_theme(ax2, theme)
    h = cf_df["horizon"].to_numpy()

    ax1.plot(h, cf_df["baseline"], lw=2.0, ls="--", color=pal["secondary"], label="Baseline")
    ax1.plot(h, cf_df["counterfactual"], lw=2.2, color=pal["primary"], label="Counterfactual")
    ax1.set_title("Baseline vs. Counterfactual Path", fontweight="bold")
    ax1.set_xlabel("Horizon (h)")
    ax1.legend(frameon=False)

    ax2.fill_between(h, cf_df["diff_lo"], cf_df["diff_hi"], color=pal["band"], alpha=0.30, label="MC CI")
    ax2.plot(h, cf_df["diff"], marker="o", lw=2.2, color=pal["accent"], label="Causal Gap (CF - Base)")
    ax2.axhline(0.0, ls=":", lw=1.0, color="#666666")
    ax2.set_title("Dynamic Causal Treatment Effect", fontweight="bold")
    ax2.set_xlabel("Horizon (h)")
    ax2.legend(frameon=False)

    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, (ax1, ax2)


def plot_regimes(
    result: ARDLFlexResult,
    var: str,
    horizon: int = 12,
    theme: str = "default",
    save: Optional[str] = None,
    ax=None,
):
    """Overlay dynamic cumulative multiplier paths across asymmetric / quantile regimes."""
    reg_cols = [
        c for c in result.all_xvars
        if c in (f"{var}_pos", f"{var}_neg", f"_ardl_{var}_pos", f"_ardl_{var}_neg")
        or c.startswith(f"{var}_q") or c.startswith(f"_ardl_{var}_q")
    ]
    if not reg_cols:
        raise ValueError(f"No asymmetric or quantile regime columns found for '{var}'.")
    created = ax is None
    if created:
        fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=150)
    else:
        fig = ax.figure
    pal = _apply_theme(ax, theme)
    colors = [pal["primary"], pal["secondary"], pal["accent"], "#8e44ad", "#d35400"]
    h = np.arange(horizon + 1)
    for i, rc in enumerate(reg_cols):
        k = result.all_xvars.index(rc)
        _, cum = _cum_mult_path(result.b, result.lags, result.q_lags, k, horizon)
        ax.plot(h, cum, marker="o", lw=2.0, color=colors[i % len(colors)], label=rc)
    ax.axhline(0.0, ls=":", lw=1.0, color="#666666")
    ax.set_title(f"Nonlinear / Quantile Regime Multipliers: {var}", fontweight="bold")
    ax.set_xlabel("Horizon (h)")
    ax.set_ylabel("Cumulative Multiplier")
    ax.legend(frameon=False)
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, ax


def plot_rebound(rebound_res: Dict[str, object], theme: str = "default", save: Optional[str] = None, ax=None):
    """Plot dynamic Rebound / Jevons Paradox percentage trajectory."""
    df = rebound_res["path"]
    created = ax is None
    if created:
        fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=150)
    else:
        fig = ax.figure
    pal = _apply_theme(ax, theme)
    ax.plot(df["horizon"], df["rebound_pct"], marker="o", lw=2.2, color=pal["primary"], label="Rebound (%)")
    ax.axhline(0.0, ls=":", color="#666666")
    ax.axhline(100.0, ls="--", color=pal["secondary"], label="Backfire Threshold (100%)")
    ax.set_title(f"Dynamic Rebound Effect: {rebound_res['var']} ({rebound_res['regime']})", fontweight="bold")
    ax.set_xlabel("Horizon (h)")
    ax.set_ylabel("Rebound (%)")
    ax.legend(frameon=False)
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, ax


def plot_spillover(spill_res: Dict[str, object], theme: str = "default", save: Optional[str] = None, ax=None):
    """Plot Direct, Indirect (Spillover), and Total cumulative multiplier paths."""
    df = spill_res["path"]
    created = ax is None
    if created:
        fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=150)
    else:
        fig = ax.figure
    pal = _apply_theme(ax, theme)
    ax.plot(df["horizon"], df["direct"], lw=2.0, color=pal["primary"], label=f"Direct ({spill_res['direct_var']})")
    ax.plot(df["horizon"], df["indirect"], lw=2.0, ls="--", color=pal["secondary"], label=f"Indirect ({spill_res['indirect_var']})")
    ax.plot(df["horizon"], df["total"], lw=2.3, color=pal["accent"], label="Total")
    ax.axhline(0.0, ls=":", color="#666666")
    ax.set_title("Direct vs. Indirect Spillover Decomposition", fontweight="bold")
    ax.set_xlabel("Horizon (h)")
    ax.set_ylabel("Cumulative Effect")
    ax.legend(frameon=False)
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, ax


def plot_displace(disp_res: Dict[str, object], theme: str = "default", save: Optional[str] = None, ax=None):
    """Plot Marginal Displacement / Replacement Ratio (MDR) trajectory."""
    df = disp_res["path"]
    created = ax is None
    if created:
        fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=150)
    else:
        fig = ax.figure
    pal = _apply_theme(ax, theme)
    ax.plot(df["horizon"], df["mdr"], marker="o", lw=2.2, color=pal["primary"], label="MDR(h)")
    ax.axhline(-1.0, ls="--", color=pal["accent"], label="Full Displacement (-1.0)")
    ax.axhline(0.0, ls=":", color=pal["secondary"], label="Zero Displacement (0.0)")
    ax.set_title(f"Displacement Ratio: {disp_res['var']} ({disp_res['regime']})", fontweight="bold")
    ax.set_xlabel("Horizon (h)")
    ax.set_ylabel("MDR")
    ax.legend(frameon=False)
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, ax


def plot_cusum(cusum_res: Dict[str, object], theme: str = "default", save: Optional[str] = None):
    """Two-panel CUSUM and CUSUMSQ parameter stability diagnostic plot."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2), dpi=150)
    pal = _apply_theme(ax1, theme)
    _apply_theme(ax2, theme)
    idx = cusum_res["index"]

    ax1.plot(idx, cusum_res["cusum"], lw=2.0, color=pal["primary"], label="CUSUM")
    ax1.plot(idx, cusum_res["cusum_hi"], ls="--", color=pal["secondary"], label="5% Band")
    ax1.plot(idx, cusum_res["cusum_lo"], ls="--", color=pal["secondary"])
    ax1.axhline(0.0, ls=":", color="#666666")
    ax1.set_title("CUSUM Stability Test", fontweight="bold")
    ax1.legend(frameon=False)

    ax2.plot(idx, cusum_res["cusumsq"], lw=2.0, color=pal["primary"], label="CUSUMSQ")
    ax2.plot(idx, cusum_res["cusumsq_hi"], ls="--", color=pal["secondary"], label="5% Band")
    ax2.plot(idx, cusum_res["cusumsq_lo"], ls="--", color=pal["secondary"])
    ax2.set_title("CUSUMSQ Stability Test", fontweight="bold")
    ax2.legend(frameon=False)

    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, (ax1, ax2)


def plot_coef(
    models: Union[ARDLFlexResult, Sequence[ARDLFlexResult]],
    names: Optional[Sequence[str]] = None,
    which: str = "lr",
    vars: Optional[Sequence[str]] = None,
    exp_scale: bool = False,
    ref: Optional[float] = None,
    theme: str = "aer",
    title: Optional[str] = None,
    save: Optional[str] = None,
    ax=None,
):
    """
    Modern, publication-grade Coefficient / Forest (Dot-Whisker) Plot across
    predictors or multiple models.
    - Dual-tier precision whiskers (thick 90% CI + crisp 95% CI with caps)
    - Reference line at 0 (additive) or 1 (multiplicative / exp_scale=True)
    - Significance asterisks (* p<0.10, ** p<0.05, *** p<0.01) + numeric labels
    """
    mlist = [models] if isinstance(models, ARDLFlexResult) else list(models)
    mnames = list(names) if names is not None else [f"({i + 1}) {m.model_type.upper()}" for i, m in enumerate(mlist)]

    def _extract(m: ARDLFlexResult):
        if which == "lr":
            nms = [r"EC Speed ($\phi$)"] + list(m.all_xvars)
            est = np.concatenate([[m.phi], m.theta])
            ses = np.concatenate([[m.phi_se], m.theta_se])
        elif which == "sr":
            nms = list(m.sr_names)
            est = np.array(m.sr, dtype=float)
            ses = np.array(m.sr_se, dtype=float)
        else:
            nms = list(m.colnames)
            est = np.array(m.b, dtype=float)
            ses = np.sqrt(np.maximum(np.diag(m.V), 0.0))
        return nms, est, ses

    all_terms: List[str] = []
    extracted = []
    for m in mlist:
        nms, est, ses = _extract(m)
        extracted.append((nms, est, ses))
        for nm in nms:
            if (vars is None or nm in vars) and nm not in all_terms:
                all_terms.append(nm)

    n_terms = len(all_terms)
    n_mod = len(mlist)
    created = ax is None
    if created:
        fig, ax = plt.subplots(figsize=(8.2, max(3.6, 0.62 * n_terms + 1.4)), dpi=160)
    else:
        fig = ax.figure
    pal = _apply_theme(ax, theme)
    colors = [pal["primary"], pal["secondary"], pal["accent"], "#7c3aed", "#d97706"]
    ref_val = (1.0 if exp_scale else 0.0) if ref is None else float(ref)

    y_base = np.arange(n_terms, dtype=float)
    offsets = np.linspace(-0.22, 0.22, n_mod) if n_mod > 1 else [0.0]

    for mi, (mn, (nms, est, ses)) in enumerate(zip(mnames, extracted)):
        col = colors[mi % len(colors)]
        nm_map = {nm: idx for idx, nm in enumerate(nms)}
        first_lbl = True
        for ti, term in enumerate(all_terms):
            if term not in nm_map:
                continue
            idx = nm_map[term]
            c, s = float(est[idx]), float(ses[idx])
            z = c / s if s > 0 else np.nan
            p = float(2.0 * stats.norm.sf(abs(z))) if np.isfinite(z) else np.nan
            st = _stars(p)

            lo95, hi95 = c - 1.96 * s, c + 1.96 * s
            lo90, hi90 = c - 1.645 * s, c + 1.645 * s
            if exp_scale:
                pt, lo95, hi95, lo90, hi90 = np.exp(c), np.exp(lo95), np.exp(hi95), np.exp(lo90), np.exp(hi90)
            else:
                pt = c

            yp = y_base[ti] + offsets[mi]
            # Outer 95% whisker + caps
            ax.plot([lo95, hi95], [yp, yp], color=col, lw=1.4, alpha=0.85, zorder=2)
            ax.plot([lo95, lo95], [yp - 0.06, yp + 0.06], color=col, lw=1.2, alpha=0.85, zorder=2)
            ax.plot([hi95, hi95], [yp - 0.06, yp + 0.06], color=col, lw=1.2, alpha=0.85, zorder=2)
            # Inner 90% thick precision bar
            ax.plot([lo90, hi90], [yp, yp], color=col, lw=3.6, alpha=0.55, zorder=3)
            # Central dot
            ax.scatter([pt], [yp], s=52, color=col, edgecolor="#ffffff", linewidth=0.9,
                       zorder=4, label=mn if first_lbl else None)
            first_lbl = False
            # Numeric + asterisk callout
            ax.text(hi95, yp, f"  {pt:.3f}{st}", va="center", ha="left", fontsize=8.5,
                    color="#1e293b", fontweight="semibold" if st else "normal")

    ax.axvline(ref_val, ls="--", lw=1.3, color="#64748b", zorder=1)
    ax.set_yticks(y_base)
    ax.set_yticklabels(all_terms, fontsize=9.5, fontweight="medium")
    ax.invert_yaxis()
    # Add breathing room on right for text callouts
    xmin, xmax = ax.get_xlim()
    ax.set_xlim(xmin - 0.06 * (xmax - xmin), xmax + 0.24 * (xmax - xmin))
    ax.set_xlabel("Exponentiated Ratio (90% / 95% CI)" if exp_scale else "Point Estimate (90% / 95% CI)", labelpad=8)
    ax.set_title(title or f"Coefficient / Forest Plot ({which.upper()} Estimates)", fontweight="bold", pad=10)
    if n_mod > 1:
        ax.legend(frameon=False, loc="lower right")
    fig.tight_layout(rect=[0.0, 0.07, 1.0, 1.0])
    fig.text(
        0.5, 0.015,
        "Notes: Thick bar = 90% CI, whisker = 95% CI. * p < 0.10, ** p < 0.05, *** p < 0.01.",
        ha="center", va="bottom", fontsize=8.2, color="#475569",
    )
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, ax


def plot_groups(
    result: ARDLFlexResult,
    var: Optional[str] = None,
    ref: float = 0.0,
    group_labels: Optional[Dict[object, str]] = None,
    label_col: Optional[str] = None,
    theme: str = "aer",
    title: Optional[str] = None,
    save: Optional[str] = None,
    ax=None,
):
    """
    Panel Group-Comparison Estimation Plot (Dot-Whisker across Panel Units):
    Estimates unit-specific ARDL long-run elasticities & 95% CIs for each panel group,
    sorted by magnitude, overlaid with the pooled/PMG mean and 95% shaded band.
    Uses real group names via `group_labels` dict, `label_col` column, or string panel IDs.
    """
    if result.panelvar is None:
        raise ValueError("plot_groups requires a panel ardlflex model.")
    from .core import ARDLFlex

    v = var or result.all_xvars[0]
    k_idx = result.all_xvars.index(v)
    units = list(result.data[result.panelvar].unique())
    rows = []
    for u in units:
        udf = result.data[result.data[result.panelvar] == u].copy()
        if group_labels is not None and u in group_labels:
            u_lbl = str(group_labels[u])
        elif label_col is not None and label_col in udf.columns:
            u_lbl = str(udf[label_col].iloc[0])
        else:
            u_lbl = str(u)
        try:
            ur = ARDLFlex(
                result.depvar, result.all_xvars, timevar=result.timevar,
                lags=result.lags, alags=result.q_lags.tolist(), model_type="ts", vce="ols",
            ).fit(udf)
            c, s = float(ur.theta[k_idx]), float(ur.theta_se[k_idx])
            if np.isfinite(c) and np.isfinite(s) and s < 1e4:
                z = c / s if s > 0 else np.nan
                p = float(2.0 * stats.norm.sf(abs(z))) if np.isfinite(z) else np.nan
                rows.append({"unit": u_lbl, "est": c, "se": s, "stars": _stars(p)})
        except Exception:
            continue
    if not rows:
        raise ValueError("Could not fit unit-specific ARDL models (insufficient T per group).")
    gdf = pd.DataFrame(rows).sort_values("est", ascending=False).reset_index(drop=True)

    pooled_est = float(result.theta[k_idx])
    pooled_se = float(result.theta_se[k_idx])

    created = ax is None
    if created:
        fig, ax = plt.subplots(figsize=(8.2, max(4.0, 0.45 * len(gdf) + 1.5)), dpi=160)
    else:
        fig = ax.figure
    pal = _apply_theme(ax, theme)

    # Pooled / PMG mean shaded 95% band + vertical line
    ax.axvspan(pooled_est - 1.96 * pooled_se, pooled_est + 1.96 * pooled_se,
               color=pal["band"], alpha=0.22, label=f"Pooled LR 95% CI ({pooled_est:.3f})")
    ax.axvline(pooled_est, color=pal["secondary"], lw=1.8, ls="-", zorder=2, label="Pooled LR Mean")
    ax.axvline(ref, color="#64748b", lw=1.2, ls="--", zorder=1)

    y_pos = np.arange(len(gdf))
    for i, r in gdf.iterrows():
        lo95, hi95 = r["est"] - 1.96 * r["se"], r["est"] + 1.96 * r["se"]
        lo90, hi90 = r["est"] - 1.645 * r["se"], r["est"] + 1.645 * r["se"]
        ax.plot([lo95, hi95], [i, i], color=pal["primary"], lw=1.3, alpha=0.85, zorder=3)
        ax.plot([lo90, hi90], [i, i], color=pal["primary"], lw=3.4, alpha=0.50, zorder=3)
        ax.scatter([r["est"]], [i], s=46, color=pal["primary"], edgecolor="#ffffff", lw=0.8, zorder=4)
        ax.text(hi95, i, f"  {r['est']:.3f}{r['stars']}", va="center", ha="left", fontsize=8.2, color="#1e293b")

    ax.set_yticks(y_pos)
    ax.set_yticklabels(gdf["unit"], fontsize=9)
    ax.invert_yaxis()
    xmin, xmax = ax.get_xlim()
    ax.set_xlim(xmin - 0.05 * (xmax - xmin), xmax + 0.22 * (xmax - xmin))
    ax.set_xlabel(f"Unit-Specific Long-Run Elasticity of {v} (90% / 95% CI)")
    ylab_txt = str(result.panelvar).replace("_", " ").strip()
    ylab_txt = ylab_txt[0].upper() + ylab_txt[1:] if ylab_txt else ""
    ax.set_ylabel(ylab_txt)
    ax.set_title(title or f"Panel Group-Comparison Forest Plot: LR Effect of {v}", fontweight="bold", pad=10)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, ax


def plot_decompose(decomp_res: Dict[str, object], theme: str = "aer", save: Optional[str] = None, ax=None):
    """Horizontal bar chart of exact Variance Decomposition Shares (%)."""
    df = decomp_res["table"].sort_values("var_share_pct", ascending=True)
    created = ax is None
    if created:
        fig, ax = plt.subplots(figsize=(7.6, max(3.4, 0.55 * len(df) + 1.2)), dpi=150)
    else:
        fig = ax.figure
    pal = _apply_theme(ax, theme)
    colors = [pal["secondary"] if v < 0 else pal["primary"] for v in df["var_share_pct"]]
    ax.barh(df["component"], df["var_share_pct"], color=colors, alpha=0.88, height=0.6)
    ax.axvline(0.0, color="#64748b", lw=1.0, ls="--")
    for i, (_, r) in enumerate(df.iterrows()):
        ax.text(r["var_share_pct"], i, f"  {r['var_share_pct']:.1f}%", va="center", fontsize=8.8)
    ax.set_xlabel("Share of Total Outcome Variance (%)")
    ax.set_title("Dynamic ARDL Variance Decomposition", fontweight="bold")
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, ax


def plot_decouple(decouple_res: Dict[str, object], theme: str = "nature", save: Optional[str] = None, ax=None):
    """Dynamic Tapio (2005) Decoupling trajectory with shaded decoupling/coupling zones."""
    df = decouple_res["path"]
    created = ax is None
    if created:
        fig, ax = plt.subplots(figsize=(7.6, 4.4), dpi=150)
    else:
        fig = ax.figure
    pal = _apply_theme(ax, theme)
    ax.axhspan(-5, 0.0, color="#dcfce7", alpha=0.45, label="Strong Decoupling (<0)")
    ax.axhspan(0.0, 0.8, color="#e0f2fe", alpha=0.45, label="Weak Decoupling (0–0.8)")
    ax.axhspan(0.8, 1.2, color="#fef3c7", alpha=0.55, label="Coupling (0.8–1.2)")
    ax.plot(df["horizon"], df["elasticity"], marker="o", lw=2.3, color=pal["primary"], label="Elasticity e(h)")
    ax.axhline(decouple_res["lr_elasticity"], ls="--", lw=1.4, color=pal["secondary"],
               label=f"LR Equilibrium ({decouple_res['lr_elasticity']:.3f})")
    ymin = min(float(df["elasticity"].min()), -0.2) - 0.15
    ymax = max(float(df["elasticity"].max()), 1.35) + 0.15
    ax.set_ylim(ymin, ymax)
    ax.set_xlabel("Horizon (h)")
    ax.set_ylabel("Tapio Elasticity e(h)")
    ax.set_title(f"Dynamic Tapio Decoupling: {decouple_res['driver_var']} ({decouple_res['lr_state']})", fontweight="bold")
    ax.legend(frameon=False, fontsize=8, loc="best")
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, ax


def _format_rcp_label(label: str) -> str:
    key = label.lower().replace(" ", "").replace(".", "").replace("-", "")
    mapping = {"rcp26": "RCP2.6", "rcp45": "RCP4.5", "rcp60": "RCP6.0", "rcp85": "RCP8.5"}
    return mapping.get(key, label.upper())


def plot_rcp(
    rcp_forecasts: Dict[str, pd.DataFrame],
    history: Optional[tuple] = None,
    theme: str = "nature",
    title: str = "IPCC RCP Scenario Projections (to 2100)",
    ylabel: str = "Projected Outcome",
    save: Optional[str] = None,
    ax=None,
):
    """
    Overlay multiple IPCC RCP forecast pathways (RCP2.6, RCP4.5, RCP6.0, RCP8.5)
    with calendar years on the x-axis. Optionally pass `history=(hist_years, hist_y)`
    to render a combined Historical Data + RCP Extension chart!
    """
    created = ax is None
    if created:
        fig, ax = plt.subplots(figsize=(8.4, 4.7), dpi=160)
    else:
        fig = ax.figure
    _apply_theme(ax, theme)
    rcp_colors = {"rcp26": "#0f766e", "rcp45": "#0284c7", "rcp60": "#d97706", "rcp85": "#b42318"}

    h_last_x, h_last_y = None, None
    if history is not None:
        hx, hy = np.asarray(history[0], dtype=float), np.asarray(history[1], dtype=float)
        ax.plot(hx, hy, lw=2.3, color="#0f172a", label="Observed History", zorder=4)
        h_last_x, h_last_y = float(hx[-1]), float(hy[-1])
        ax.axvline(h_last_x, ls="--", lw=1.2, color="#64748b", zorder=2)

    for label, fdf in rcp_forecasts.items():
        key = label.lower().replace(" ", "").replace(".", "").replace("-", "")
        col = rcp_colors.get(key, "#1f4e79")
        pretty = _format_rcp_label(label)
        if "rcp_year" in fdf.columns:
            x = fdf["rcp_year"].to_numpy(dtype=float)
        else:
            tcol = [c for c in fdf.columns if c not in ("horizon", "yhat", "se", "lo", "hi")][0]
            x = fdf[tcol].to_numpy(dtype=float)
        yh = fdf["yhat"].to_numpy(dtype=float)
        lo = fdf["lo"].to_numpy(dtype=float)
        hi = fdf["hi"].to_numpy(dtype=float)
        if h_last_x is not None:
            x_plot = np.concatenate([[h_last_x], x])
            y_plot = np.concatenate([[h_last_y], yh])
            lo_plot = np.concatenate([[h_last_y], lo])
            hi_plot = np.concatenate([[h_last_y], hi])
        else:
            x_plot, y_plot, lo_plot, hi_plot = x, yh, lo, hi
        ax.fill_between(x_plot, lo_plot, hi_plot, color=col, alpha=0.14)
        ax.plot(x_plot, y_plot, lw=2.2, color=col, label=pretty)

    ax.set_xlabel("Year")
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontweight="bold")
    ax.legend(frameon=False, loc="upper left", ncol=2 if history is not None else 1)
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
    return fig, ax


def _stars(p: float) -> str:
    if not np.isfinite(p):
        return ""
    if p < 0.01:
        return "***"
    if p < 0.05:
        return "**"
    if p < 0.10:
        return "*"
    return ""


def export_table(
    models: Union[ARDLFlexResult, Sequence[ARDLFlexResult]],
    names: Optional[Sequence[str]] = None,
    fmt: str = "markdown",
    path: Optional[str] = None,
    title: str = "ARDL-Flex Estimation Results",
    digits: int = 3,
) -> str:
    """
    Export single or multi-model publication tables in LaTeX (booktabs),
    Markdown, CSV, or HTML.
    """
    mlist = [models] if isinstance(models, ARDLFlexResult) else list(models)
    mnames = list(names) if names is not None else [f"({i + 1}) {m.model_type.upper()}" for i, m in enumerate(mlist)]

    # Collect union of LR variables
    all_vars: List[str] = []
    for m in mlist:
        for v in m.all_xvars:
            if v not in all_vars:
                all_vars.append(v)

    rows = []
    # EC Speed (phi)
    row_phi = {"Term": "EC Speed (phi)"}
    row_phi_se = {"Term": ""}
    for nm, m in zip(mnames, mlist):
        z = m.phi / m.phi_se if m.phi_se > 0 else np.nan
        p = 2.0 * stats.norm.sf(abs(z)) if np.isfinite(z) else np.nan
        row_phi[nm] = f"{m.phi:.{digits}f}{_stars(p)}"
        row_phi_se[nm] = f"({m.phi_se:.{digits}f})"
    rows.extend([row_phi, row_phi_se])

    # LR coefficients
    for v in all_vars:
        r_c = {"Term": f"LR: {v}"}
        r_s = {"Term": ""}
        for nm, m in zip(mnames, mlist):
            if v in m.all_xvars:
                k = m.all_xvars.index(v)
                c, s = m.theta[k], m.theta_se[k]
                z = c / s if s > 0 else np.nan
                p = 2.0 * stats.norm.sf(abs(z)) if np.isfinite(z) else np.nan
                r_c[nm] = f"{c:.{digits}f}{_stars(p)}"
                r_s[nm] = f"({s:.{digits}f})"
            else:
                r_c[nm] = ""
                r_s[nm] = ""
        rows.extend([r_c, r_s])

    # Summary stats
    for label, fn in [
        ("Observations", lambda m: f"{m.n_obs}"),
        ("Panels", lambda m: f"{m.n_panels}"),
        ("R-squared", lambda m: f"{m.r2:.{digits}f}"),
        ("Bounds F", lambda m: f"{m.bounds_F:.2f}"),
        ("Half-Life", lambda m: f"{m.halflife:.2f}"),
    ]:
        r = {"Term": label}
        for nm, m in zip(mnames, mlist):
            r[nm] = fn(m)
        rows.append(r)

    df = pd.DataFrame(rows)

    if fmt == "csv":
        out = df.to_csv(index=False)
    elif fmt == "markdown":
        header = "| " + " | ".join(df.columns) + " |"
        sep = "| " + " | ".join(["---"] * len(df.columns)) + " |"
        body = ["| " + " | ".join(str(v) for v in r) + " |" for r in df.to_numpy()]
        out = f"### {title}\n\n" + "\n".join([header, sep] + body) + "\n\n*Notes: * p<0.10, ** p<0.05, *** p<0.01.*\n"
    elif fmt == "latex":
        cols_spec = "l" + "c" * len(mnames)
        lines = [
            r"\begin{table}[htbp]\centering",
            f"\\caption{{{title}}}",
            f"\\begin{{tabular}}{{{cols_spec}}}",
            r"\toprule",
            " & ".join(df.columns) + r" \\",
            r"\midrule",
        ]
        for idx_r, r in enumerate(df.to_numpy()):
            if r[0] == "Observations":
                lines.append(r"\midrule")
            lines.append(" & ".join(str(v).replace("_", r"\_") for v in r) + r" \\")
        lines += [
            r"\bottomrule",
            f"\\multicolumn{{{len(df.columns)}}}{{l}}{{\\footnotesize Notes: Standard errors in parentheses. * $p<0.10$, ** $p<0.05$, *** $p<0.01$.}}\\\\",
            r"\end{tabular}",
            r"\end{table}",
        ]
        out = "\n".join(lines) + "\n"
    elif fmt == "html":
        out = f"<h3>{title}</h3>\n" + df.to_html(index=False, border=0)
    else:
        raise ValueError("fmt must be 'markdown', 'latex', 'csv', or 'html'.")

    if path:
        with open(path, "w", encoding="utf-8") as f:
            f.write(out)
    return out
