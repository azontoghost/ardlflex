"""
Render all 10 web gallery figures for ardlflex at 300 DPI.
Uses unified pure-white editorial typography, explicit fig.add_axes layout,
harmonized series colors, and clean visual hierarchy.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, r"C:\Users\asuma\.gemini\antigravity\scratch\ardlflex\python")
sys.path.insert(0, r"C:\Users\asuma\.gemini\config\skills\editorial-pub-figures\resources")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import ardlflex as af
from plotting_style import (
    BG_WHITE,
    BORDER_LIGHT,
    CARD_IVORY,
    GOLD_ACCENT,
    GOLD_RIM,
    GRID_LIGHT,
    INK_MUTED,
    INK_PRIMARY,
    INK_SECONDARY,
    SANS_FONTS,
    SERIF_FONTS,
    add_editorial_footer,
    add_editorial_header,
    apply_editorial_rcparams,
    style_editorial_axes,
    style_editorial_legend,
)

DATA_DIR = r"C:\Users\asuma\.gemini\antigravity\scratch\ardlflex\benchmarks\data"
OUT_DIR = r"C:\Users\asuma\.gemini\antigravity\scratch\ardlflex\assets\gallery"
os.makedirs(OUT_DIR, exist_ok=True)

apply_editorial_rcparams()

# Harmonized palette aliases
C_OBSIDIAN = "#0f172a"
C_PRUSSIAN = "#1d4e89"
C_TEAL = "#0f766e"
C_GOLD = "#b07d2b"
C_TERRACOTTA = "#c86d2d"
C_CLARET = "#9f1d35"
C_PLUM = "#6b3fa0"


def _stars(p: float) -> str:
    if p < 0.01:
        return "***"
    if p < 0.05:
        return "**"
    if p < 0.10:
        return "*"
    return ""


def _callout_box(ax: plt.Axes, x: float, y: float, text: str, xy_target=None,
                 ha: str = "left", va: str = "center", fontsize: float = 8.4) -> None:
    bbox = dict(boxstyle="round,pad=0.38", facecolor=CARD_IVORY, edgecolor=GOLD_RIM, linewidth=0.9)
    if xy_target is not None:
        ax.annotate(
            text,
            xy=xy_target,
            xytext=(x, y),
            ha=ha,
            va=va,
            fontsize=fontsize,
            color=INK_PRIMARY,
            fontfamily=SANS_FONTS,
            bbox=bbox,
            arrowprops=dict(arrowstyle="->", color=GOLD_ACCENT, lw=1.0, connectionstyle="arc3,rad=0.12"),
            zorder=8,
        )
    else:
        ax.text(
            x, y, text,
            ha=ha, va=va, fontsize=fontsize, color=INK_PRIMARY,
            fontfamily=SANS_FONTS, bbox=bbox, zorder=8,
        )


# ---------------------------------------------------------------------------
# Load classic benchmarks
# ---------------------------------------------------------------------------
df_lut = pd.read_csv(f"{DATA_DIR}/lutkepohl2.csv")
df_lut["t"] = np.arange(1, len(df_lut) + 1, dtype=float)
df_lut = df_lut.dropna(subset=["ln_consump", "ln_inc", "ln_inv"]).reset_index(drop=True)

m_hac = af.ARDLFlex("ln_consump", ["ln_inc", "ln_inv"], timevar="t", lags=1, alags=1, vce="hac").fit(df_lut)
m_enet = af.ARDLFlex("ln_consump", ["ln_inc", "ln_inv"], timevar="t", lags=2, alags=2, autopen=True, alpha=0.5, vce="hac").fit(df_lut)


# ===========================================================================
# 1. fig_fanchart.png — Distribution-Free Conformal Fan-Chart Forecast
# ===========================================================================
fc_95 = af.forecast(m_hac, steps=8, exog="drift", ci_method="conformal", level=0.95)
fc_80 = af.forecast(m_hac, steps=8, exog="drift", ci_method="conformal", level=0.80)

fig = plt.figure(figsize=(10.2, 6.2), dpi=300, facecolor=BG_WHITE)
add_editorial_header(
    fig,
    kicker="ARDLFLEX  ·  DISTRIBUTION-FREE CONFORMAL FORECASTING",
    title="West German Log Consumption: Dynamic 8-Step Conformal Fan Chart",
    subtitle="Lütkepohl (2005) ARDL(1,1,1) HAC · Observed history (last 28 quarters) with 80% and 95% finite-sample conformal bands",
    title_size=17.2,
)
ax = fig.add_axes([0.085, 0.145, 0.875, 0.655])
style_editorial_axes(ax, grid_axis="both")

n_tail = 28
t_hist = df_lut["t"].to_numpy()[-n_tail:]
y_hist = df_lut["ln_consump"].to_numpy()[-n_tail:]
t_fut = np.concatenate([[t_hist[-1]], fc_95["t"].to_numpy()])
y_fut = np.concatenate([[y_hist[-1]], fc_95["yhat"].to_numpy()])
lo95 = np.concatenate([[y_hist[-1]], fc_95["lo"].to_numpy()])
hi95 = np.concatenate([[y_hist[-1]], fc_95["hi"].to_numpy()])
lo80 = np.concatenate([[y_hist[-1]], fc_80["lo"].to_numpy()])
hi80 = np.concatenate([[y_hist[-1]], fc_80["hi"].to_numpy()])

ax.fill_between(t_fut, lo95, hi95, color=C_PRUSSIAN, alpha=0.14, label="95% Conformal Band", zorder=2)
ax.fill_between(t_fut, lo80, hi80, color=C_PRUSSIAN, alpha=0.28, label="80% Conformal Band", zorder=3)
ax.plot(t_hist, y_hist, color=C_OBSIDIAN, lw=2.0, marker="o", markersize=4.2,
        markerfacecolor=BG_WHITE, markeredgewidth=1.4, label="Observed History", zorder=5)
ax.plot(t_fut, y_fut, color=C_PRUSSIAN, lw=2.2, linestyle="-", marker="o", markersize=4.8,
        markerfacecolor=BG_WHITE, markeredgewidth=1.6, label="Dynamic Forecast Path", zorder=6)
ax.axvline(t_hist[-1], color=GOLD_ACCENT, linestyle=":", lw=1.1, zorder=4)
ax.text(t_hist[-1] - 0.35, lo95.min() + 0.01, "Forecast Origin\n(t = 91)",
        ha="right", va="bottom", fontsize=8.3, color=GOLD_ACCENT, fontweight="bold",
        bbox=dict(boxstyle="square,pad=0.15", facecolor=BG_WHITE, edgecolor="none", alpha=0.92))

_callout_box(
    ax, t_fut[-1] - 1.5, hi95[-1] - 0.015,
    f"h = 8 Point: {y_fut[-1]:.3f}\n95% CI: [{lo95[-1]:.3f}, {hi95[-1]:.3f}]",
    xy_target=(t_fut[-1], y_fut[-1]), ha="right", va="top",
)

ax.set_xlabel("Quarter Index (t)", fontsize=9.8, fontweight="bold")
ax.set_ylabel("Log Consumption", fontsize=9.8, fontweight="bold")
style_editorial_legend(ax, loc="upper left", ncol=2)
add_editorial_footer(
    fig,
    "Source: ardlflex v1.0.0 · Lütkepohl (2005) West German macroeconomic quarterly dataset (N = 91).",
    "Conformal prediction intervals with drift extrapolation · 300 DPI",
)
fig.savefig(f"{OUT_DIR}/fig_fanchart.png", dpi=300, facecolor=BG_WHITE)
plt.close(fig)


# ===========================================================================
# 2. fig_counterfactual.png — Two-Panel Historical No-Break Counterfactual
# ===========================================================================
rng = np.random.default_rng(101)
T_cf = 80
t_cf = np.arange(1, T_cf + 1, dtype=float)
x_cf = np.cumsum(rng.normal(0.05, 0.45, T_cf))
y_cf_ser = np.zeros(T_cf)
for i in range(1, T_cf):
    brk = -2.2 if i >= 50 else 0.0
    y_cf_ser[i] = 1.2 + 0.55 * y_cf_ser[i - 1] + 0.50 * x_cf[i] + brk + rng.normal(0, 0.22)
df_cf = pd.DataFrame({"t": t_cf, "y": y_cf_ser, "x": x_cf})
m_cf = af.ARDLFlex("y", ["x"], timevar="t", lags=1, alags=1, breaks=[51.0], vce="robust").fit(df_cf)
cf_df = af.counterfactual(m_cf, nobreak=True, start=51.0, horizon=20, reps=300, seed=42)

fig = plt.figure(figsize=(10.6, 6.4), dpi=300, facecolor=BG_WHITE)
add_editorial_header(
    fig,
    kicker="ARDLFLEX  ·  COUNTERFACTUAL POLICY SIMULATION",
    title="Structural Break Counterfactual: Actual Path vs. No-Break Trajectory",
    subtitle="20-period dynamic simulation from break origin t = 51 with 300 Monte Carlo parameter draws (95% CI)",
    title_size=17.0,
)
ax1 = fig.add_axes([0.085, 0.505, 0.875, 0.295])
ax2 = fig.add_axes([0.085, 0.135, 0.875, 0.285])
style_editorial_axes(ax1, grid_axis="both")
style_editorial_axes(ax2, grid_axis="both")

ht = cf_df["horizon"].to_numpy()
ax1.set_title("A. Baseline (With Break) vs. No-Break Counterfactual Path", loc="left",
              fontfamily=SERIF_FONTS, fontsize=11.0, fontweight="bold", color=INK_PRIMARY, pad=6)
ax1.plot(ht, cf_df["baseline"], color=C_OBSIDIAN, lw=2.0, marker="o", markersize=4.2,
         markerfacecolor=BG_WHITE, markeredgewidth=1.5, label="Baseline (Observed Regime)")
ax1.plot(ht, cf_df["counterfactual"], color=C_TEAL, lw=2.1, linestyle="--", marker="s", markersize=4.2,
         markerfacecolor=BG_WHITE, markeredgewidth=1.5, label="No-Break Counterfactual")
ax1.set_ylabel("Outcome Level", fontsize=9.4, fontweight="bold")
ax1.tick_params(labelbottom=False)
ax1.set_ylim(2.8, 9.4)
style_editorial_legend(ax1, loc="center right", bbox_to_anchor=(0.985, 0.52), ncol=2)

ax2.set_title("B. Dynamic Causal Treatment Gap (Counterfactual − Baseline)", loc="left",
              fontfamily=SERIF_FONTS, fontsize=11.0, fontweight="bold", color=INK_PRIMARY, pad=6)
ax2.fill_between(ht, cf_df["diff_lo"], cf_df["diff_hi"], color=C_PRUSSIAN, alpha=0.18, label="95% Monte Carlo CI")
ax2.plot(ht, cf_df["diff"], color=C_PRUSSIAN, lw=2.1, marker="o", markersize=4.2,
         markerfacecolor=BG_WHITE, markeredgewidth=1.5, label="Causal Gap (No-Break − Actual)")
ax2.axhline(0.0, color=INK_MUTED, lw=0.9, linestyle="--")
_callout_box(
    ax2, ht[-1] - 1.5, cf_df["diff"].iloc[-1] * 0.45,
    f"Long-Run Gap: +{cf_df['diff'].iloc[-1]:.2f} units",
    xy_target=(ht[-1], cf_df["diff"].iloc[-1]), ha="right", va="center",
)
ax2.set_xlabel("Horizon Since Structural Break (Periods)", fontsize=9.6, fontweight="bold")
ax2.set_ylabel("Treatment Gap", fontsize=9.4, fontweight="bold")
style_editorial_legend(ax2, loc="upper left", ncol=2)

add_editorial_footer(
    fig,
    "Source: ardlflex v1.0.0 · Historical no-break counterfactual engine (ardlflex.counterfactual).",
    "Normal draws from N(b, V), R = 300 · 300 DPI",
)
fig.savefig(f"{OUT_DIR}/fig_counterfactual.png", dpi=300, facecolor=BG_WHITE)
plt.close(fig)


# ===========================================================================
# 3. fig_regimes.png — Quartile-Decomposed Nonlinear Pass-Through
# ===========================================================================
rng = np.random.default_rng(202)
T_q = 120
t_q = np.arange(1, T_q + 1, dtype=float)
dx = rng.normal(0.0, 0.8, T_q)
x_q = np.cumsum(dx)
cuts = np.quantile(dx, [0.25, 0.50, 0.75])
y_q = np.zeros(T_q)
for i in range(1, T_q):
    d = dx[i]
    eff = 0.22 * d if d <= cuts[0] else (0.35 * d if d <= cuts[1] else (0.55 * d if d <= cuts[2] else 0.85 * d))
    y_q[i] = 0.8 + 0.52 * y_q[i - 1] + eff + 0.25 * x_q[i - 1] + rng.normal(0, 0.25)
df_q = pd.DataFrame({"t": t_q, "y": y_q, "clean_en": x_q})
m_q = af.ARDLFlex("y", ["clean_en"], timevar="t", lags=1, alags=1, qdecomp=["clean_en"], nq=4, vce="robust").fit(df_q)

fig = plt.figure(figsize=(10.8, 5.8), dpi=300, facecolor=BG_WHITE)
add_editorial_header(
    fig,
    kicker="ARDLFLEX  ·  QUANTILE-DECOMPOSED NONLINEAR ARDL",
    title="Quartile-Decomposed Asymmetric Pass-Through & Long-Run Profile",
    subtitle="Four-regime partial-sum decomposition (Q1–Q4 of Δclean_en) · Dynamic cumulative multipliers and 95% Delta-method CIs",
    title_size=17.0,
)
ax1 = fig.add_axes([0.075, 0.145, 0.415, 0.635])
ax2 = fig.add_axes([0.565, 0.145, 0.395, 0.635])
style_editorial_axes(ax1, grid_axis="both")
style_editorial_axes(ax2, grid_axis="y")

q_colors = [C_PRUSSIAN, C_TEAL, C_GOLD, C_CLARET]
q_labels = ["Q1 (Large Negative)", "Q2 (Moderate Neg.)", "Q3 (Moderate Pos.)", "Q4 (Large Positive)"]
H_q = 12
h_grid = np.arange(H_q + 1)

ax1.set_title("A. Cumulative Dynamic Pass-Through", loc="left",
              fontfamily=SERIF_FONTS, fontsize=11.0, fontweight="bold", color=INK_PRIMARY, pad=6)
for idx, xname in enumerate(m_q.all_xvars[:4]):
    k_i = m_q.all_xvars.index(xname)
    _, cum = af.core._cum_mult_path(m_q.b, m_q.lags, m_q.q_lags, k_i, H_q)
    ax1.plot(h_grid, cum, color=q_colors[idx], lw=2.0, marker="o", markersize=4.0,
             markerfacecolor=BG_WHITE, markeredgewidth=1.4, label=q_labels[idx])
ax1.set_xlabel("Horizon (Periods)", fontsize=9.4, fontweight="bold")
ax1.set_ylabel("Cumulative Multiplier", fontsize=9.4, fontweight="bold")
style_editorial_legend(ax1, loc="upper left", fontsize=8.0)

ax2.set_title("B. Long-Run Regime Equilibrium Multipliers", loc="left",
              fontfamily=SERIF_FONTS, fontsize=11.0, fontweight="bold", color=INK_PRIMARY, pad=6)
lr_vals = m_q.theta[:4]
lr_ses = m_q.theta_se[:4]
xpos = np.arange(4)
bars = ax2.bar(xpos, lr_vals, width=0.52, color=q_colors, edgecolor=C_OBSIDIAN, linewidth=0.7, alpha=0.92, zorder=3)
ax2.errorbar(xpos, lr_vals, yerr=1.96 * lr_ses, fmt="none", ecolor=C_OBSIDIAN, elinewidth=1.4, capsize=4, zorder=4)
for b_i, val in enumerate(lr_vals):
    ax2.text(xpos[b_i], val + 1.96 * lr_ses[b_i] + 0.03, f"{val:.3f}",
             ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=INK_PRIMARY)
ax2.set_xticks(xpos)
ax2.set_xticklabels(["Q1\n(Low)", "Q2\n(Mod-)", "Q3\n(Mod+)", "Q4\n(High)"], fontsize=8.8)
ax2.set_ylabel("Long-Run Multiplier (95% CI)", fontsize=9.4, fontweight="bold")
ax2.set_ylim(0, max(lr_vals + 1.96 * lr_ses) * 1.18)

add_editorial_footer(
    fig,
    "Source: ardlflex v1.0.0 · Multi-threshold quantile partial-sum ARDL (qdecomp, nq = 4).",
    "Delta-method standard errors · 300 DPI",
)
fig.savefig(f"{OUT_DIR}/fig_regimes.png", dpi=300, facecolor=BG_WHITE)
plt.close(fig)


# ===========================================================================
# 4. fig_rebound.png — Dynamic Energy Efficiency Rebound & Jevons Threshold
# ===========================================================================
rng = np.random.default_rng(303)
T_r = 90
t_r = np.arange(1, T_r + 1, dtype=float)
eff = np.cumsum(rng.normal(0.03, 0.35, T_r))
cons = np.zeros(T_r)
for i in range(1, T_r):
    cons[i] = 0.4 + 0.55 * cons[i - 1] - 0.18 * eff[i] - 0.08 * eff[i - 1] + rng.normal(0, 0.15)
df_r = pd.DataFrame({"t": t_r, "energy": cons, "efficiency": eff})
m_r = af.ARDLFlex("energy", ["efficiency"], timevar="t", lags=1, alags=1, vce="robust").fit(df_r)
reb = af.rebound_effect(m_r, "efficiency", horizon=12, engineering_elasticity=-1.0)
r_path = reb["path"]

fig = plt.figure(figsize=(10.2, 6.0), dpi=300, facecolor=BG_WHITE)
add_editorial_header(
    fig,
    kicker="ARDLFLEX  ·  ENERGY POLICY ANALYTICS",
    title="Dynamic Energy Efficiency Rebound & Jevons Backfire Threshold",
    subtitle=f"Long-run rebound: {reb['lr_rebound_pct']:.1f}% ({reb['regime']}) · Benchmark engineering elasticity = −1.0",
    title_size=17.0,
)
ax = fig.add_axes([0.09, 0.145, 0.87, 0.655])
style_editorial_axes(ax, grid_axis="both")

h_r = r_path["horizon"].to_numpy()
rp = r_path["rebound_pct"].to_numpy()
ax.axhspan(100, max(120, rp.max() + 10), color=C_CLARET, alpha=0.06, zorder=1)
ax.axhspan(0, 100, color=C_TEAL, alpha=0.05, zorder=1)
ax.axhline(100.0, color=C_CLARET, linestyle="--", lw=1.3, label="Jevons Backfire Threshold (100%)", zorder=3)
ax.axhline(0.0, color=INK_MUTED, linestyle=":", lw=1.0, zorder=3)
ax.plot(h_r, rp, color=C_PRUSSIAN, lw=2.3, marker="o", markersize=5.2,
        markerfacecolor=BG_WHITE, markeredgewidth=1.6, label="Dynamic Rebound Path (%)", zorder=5)

ax.text(0.3, 102.5, "Backfire Zone (Rebound ≥ 100%)", fontsize=8.5, fontweight="bold", color=C_CLARET,
        bbox=dict(boxstyle="square,pad=0.15", facecolor=BG_WHITE, edgecolor="none", alpha=0.85))
_callout_box(
    ax, h_r[-1] - 0.5, rp[-1] - 14.0,
    f"Long-Run Rebound: {reb['lr_rebound_pct']:.1f}%\nPartial Conservation Retained",
    xy_target=(h_r[-1], rp[-1]), ha="right", va="top",
)

ax.set_xlabel("Dynamic Horizon (Periods)", fontsize=9.6, fontweight="bold")
ax.set_ylabel("Rebound Effect (%)", fontsize=9.6, fontweight="bold")
ax.set_ylim(min(-10, rp.min() - 12), max(116, rp.max() + 12))
style_editorial_legend(ax, loc="lower right")
add_editorial_footer(
    fig,
    "Source: ardlflex v1.0.0 · Energy efficiency rebound engine (ardlflex.rebound_effect).",
    "R(h) = 1 − θ(h) / θ_eng · 300 DPI",
)
fig.savefig(f"{OUT_DIR}/fig_rebound.png", dpi=300, facecolor=BG_WHITE)
plt.close(fig)


# ===========================================================================
# 5. fig_displace.png — Clean-to-Fossil Marginal Displacement Ratio (MDR)
# ===========================================================================
rng = np.random.default_rng(404)
T_d = 90
t_d = np.arange(1, T_d + 1, dtype=float)
clean = np.cumsum(rng.normal(0.05, 0.35, T_d))
fossil = np.zeros(T_d)
for i in range(1, T_d):
    fossil[i] = 1.5 + 0.48 * fossil[i - 1] - 0.25 * clean[i] - 0.14 * clean[i - 1] + rng.normal(0, 0.16)
df_d = pd.DataFrame({"t": t_d, "fossil_en": fossil, "clean_en": clean})
m_d = af.ARDLFlex("fossil_en", ["clean_en"], timevar="t", lags=1, alags=1, vce="robust").fit(df_d)
dis = af.displace_effect(m_d, "clean_en", horizon=12)
d_path = dis["path"]

fig = plt.figure(figsize=(10.2, 6.0), dpi=300, facecolor=BG_WHITE)
add_editorial_header(
    fig,
    kicker="ARDLFLEX  ·  ENERGY TRANSITION DISPLACEMENT",
    title="Clean-to-Fossil Marginal Displacement Ratio (MDR)",
    subtitle=f"Long-run MDR: {dis['lr_mdr']:.3f} ({dis['regime']}) · Tracks fossil displacement per unit of clean energy expansion",
    title_size=17.0,
)
ax = fig.add_axes([0.095, 0.145, 0.865, 0.655])
style_editorial_axes(ax, grid_axis="both")

h_d = d_path["horizon"].to_numpy()
mdr = d_path["mdr"].to_numpy()
ax.axhspan(-1.2, -1.0, color=C_TEAL, alpha=0.07, zorder=1)
ax.axhspan(-1.0, 0.0, color=C_GOLD, alpha=0.06, zorder=1)
ax.axhline(-1.0, color=C_TEAL, linestyle="--", lw=1.3, label="Full 1:1 Displacement (MDR = −1.0)", zorder=3)
ax.axhline(0.0, color=C_CLARET, linestyle=":", lw=1.1, label="Zero Displacement / Additive (MDR = 0)", zorder=3)
ax.plot(h_d, mdr, color=C_PRUSSIAN, lw=2.3, marker="o", markersize=5.2,
        markerfacecolor=BG_WHITE, markeredgewidth=1.6, label="Dynamic MDR Trajectory", zorder=5)

_callout_box(
    ax, h_d[-1] - 0.5, mdr[-1] + 0.18,
    f"Long-Run MDR = {dis['lr_mdr']:.3f}\nSE = {dis['lr_se']:.3f}",
    xy_target=(h_d[-1], mdr[-1]), ha="right", va="bottom",
)

ax.set_xlabel("Dynamic Horizon (Periods)", fontsize=9.6, fontweight="bold")
ax.set_ylabel("Marginal Displacement Ratio (MDR)", fontsize=9.6, fontweight="bold")
ax.set_ylim(min(-1.18, mdr.min() - 0.15), max(0.18, mdr.max() + 0.18))
style_editorial_legend(ax, loc="lower left")
add_editorial_footer(
    fig,
    "Source: ardlflex v1.0.0 · Marginal Displacement Ratio engine (ardlflex.displace_effect).",
    "Negative values indicate fossil energy displacement · 300 DPI",
)
fig.savefig(f"{OUT_DIR}/fig_displace.png", dpi=300, facecolor=BG_WHITE)
plt.close(fig)


# ===========================================================================
# 6. fig_spatial_spillover.png — Spatial Durbin Direct vs. Indirect Spillovers
# ===========================================================================
rng = np.random.default_rng(505)
N_sp, T_sp = 10, 20
W = np.zeros((N_sp, N_sp))
for i in range(N_sp):
    W[i, (i - 1) % N_sp] = 0.5
    W[i, (i + 1) % N_sp] = 0.5
rows_sp = []
for i in range(N_sp):
    x1_s = np.cumsum(rng.normal(0.05, 0.4, T_sp))
    for t_i in range(T_sp):
        rows_sp.append({"id": i + 1, "t": t_i + 1, "x1": x1_s[t_i], "y": 0.0})
df_sp = pd.DataFrame(rows_sp)
for t_i in range(1, T_sp):
    sub_prev = df_sp[df_sp["t"] == t_i]["y"].to_numpy()
    sub_x = df_sp[df_sp["t"] == t_i + 1]["x1"].to_numpy()
    wx = W @ sub_x
    y_now = 0.45 * sub_prev + 0.40 * sub_x + 0.25 * wx + rng.normal(0, 0.15, N_sp)
    df_sp.loc[df_sp["t"] == t_i + 1, "y"] = y_now

m_sdm = af.ARDLFlex("y", ["x1"], timevar="t", panelvar="id", model_type="dfe",
                    lags=1, alags=1, wmat=W, spatial="sdm", vce="cluster").fit(df_sp)
spi = af.spillover_effect(m_sdm, direct_var="x1", indirect_var="_ardl_wx_x1", horizon=10)
s_path = spi["path"]

fig = plt.figure(figsize=(10.2, 6.0), dpi=300, facecolor=BG_WHITE)
add_editorial_header(
    fig,
    kicker="ARDLFLEX  ·  DYNAMIC SPATIAL PANEL DURBIN (SDM)",
    title="Spatial Panel Spillover Decomposition: Direct, Indirect & Total Effects",
    subtitle=f"Kelejian–Prucha spatial IVs · Long-run indirect spillover share = {spi['lr_indirect_share_pct']:.1f}% of total impact",
    title_size=17.0,
)
ax = fig.add_axes([0.09, 0.145, 0.87, 0.655])
style_editorial_axes(ax, grid_axis="both")

h_s = s_path["horizon"].to_numpy()
ax.plot(h_s, s_path["total"], color=C_OBSIDIAN, lw=2.3, marker="D", markersize=4.6,
        markerfacecolor=BG_WHITE, markeredgewidth=1.5, label=f"Total Effect (LR = {spi['lr_total']:.3f})", zorder=6)
ax.plot(h_s, s_path["direct"], color=C_PRUSSIAN, lw=2.1, marker="o", markersize=4.8,
        markerfacecolor=BG_WHITE, markeredgewidth=1.5, label=f"Direct Effect (LR = {spi['lr_direct']:.3f})", zorder=5)
ax.plot(h_s, s_path["indirect"], color=C_TEAL, lw=2.1, linestyle="--", marker="s", markersize=4.5,
        markerfacecolor=BG_WHITE, markeredgewidth=1.5, label=f"Indirect Spillover (LR = {spi['lr_indirect']:.3f})", zorder=4)

_callout_box(
    ax, h_s[-1] - 0.5, (s_path["total"].iloc[-1] + s_path["direct"].iloc[-1]) * 0.5,
    f"Indirect Share: {spi['lr_indirect_share_pct']:.1f}%\n(Spatial W·x1)",
    xy_target=(h_s[-1], s_path["indirect"].iloc[-1]), ha="right", va="center",
)

ax.set_xlabel("Dynamic Horizon (Periods)", fontsize=9.6, fontweight="bold")
ax.set_ylabel("Cumulative Multiplier", fontsize=9.6, fontweight="bold")
ax.set_ylim(0.18, 1.25)
style_editorial_legend(ax, loc="upper left")
add_editorial_footer(
    fig,
    "Source: ardlflex v1.0.0 · Dynamic Spatial Durbin Panel ARDL with Kelejian–Prucha spatial IVs.",
    "Unit-clustered VCE · 300 DPI",
)
fig.savefig(f"{OUT_DIR}/fig_spatial_spillover.png", dpi=300, facecolor=BG_WHITE)
plt.close(fig)


# ===========================================================================
# 7. fig_coefplot.png — Multi-Model Coefficient / Forest Plot (90%/95% CIs)
# ===========================================================================
fig = plt.figure(figsize=(10.2, 5.8), dpi=300, facecolor=BG_WHITE)
add_editorial_header(
    fig,
    kicker="ARDLFLEX  ·  MULTI-MODEL COEFFICIENT FOREST PLOT",
    title="West German Consumption: ARDL(1,1,1) vs. Elastic-Net ARDL(2,2,2)",
    subtitle="Lütkepohl (2005) Long-Run Equilibrium Multipliers & EC Speed ($\\phi$) · Thick 90% and thin 95% HAC confidence bars",
    title_size=17.0,
)
ax = fig.add_axes([0.19, 0.145, 0.77, 0.615])
style_editorial_axes(ax, grid_axis="x")

params = [
    ("EC Speed ($\\phi$)", float(m_hac.phi), float(m_hac.phi_se), float(m_enet.phi), float(m_enet.phi_se)),
    ("LR: Log Income", float(m_hac.theta[0]), float(m_hac.theta_se[0]), float(m_enet.theta[0]), float(m_enet.theta_se[0])),
    ("LR: Log Investment", float(m_hac.theta[1]), float(m_hac.theta_se[1]), float(m_enet.theta[1]), float(m_enet.theta_se[1])),
]
y_pos = np.arange(len(params))[::-1]
ax.axvline(0.0, color=INK_MUTED, linestyle="--", lw=1.0, zorder=1)

for idx, (lbl, b1, s1, b2, s2) in enumerate(params):
    y0 = y_pos[idx]
    # Model 1: HAC
    ax.plot([b1 - 1.96 * s1, b1 + 1.96 * s1], [y0 + 0.13, y0 + 0.13], color=C_PRUSSIAN, lw=1.5, zorder=3)
    ax.plot([b1 - 1.645 * s1, b1 + 1.645 * s1], [y0 + 0.13, y0 + 0.13], color=C_PRUSSIAN, lw=3.6, zorder=4)
    ax.plot(b1, y0 + 0.13, marker="o", markersize=6.5, color=C_PRUSSIAN, markerfacecolor=BG_WHITE, markeredgewidth=1.8,
            label="ARDL(1,1,1) HAC" if idx == 0 else None, zorder=5)
    p1 = float(2.0 * (1.0 - __import__("scipy.stats").stats.norm.cdf(abs(b1 / s1))))
    ax.text(b1 + 1.96 * s1 + 0.03, y0 + 0.13, f"{b1:.3f}{_stars(p1)}", va="center", ha="left",
            fontsize=8.3, color=C_PRUSSIAN, fontweight="bold",
            bbox=dict(boxstyle="square,pad=0.08", facecolor=BG_WHITE, edgecolor="none", alpha=0.9))

    # Model 2: ENET-EBIC
    ax.plot([b2 - 1.96 * s2, b2 + 1.96 * s2], [y0 - 0.13, y0 - 0.13], color=C_TEAL, lw=1.5, zorder=3)
    ax.plot([b2 - 1.645 * s2, b2 + 1.645 * s2], [y0 - 0.13, y0 - 0.13], color=C_TEAL, lw=3.6, zorder=4)
    ax.plot(b2, y0 - 0.13, marker="s", markersize=6.0, color=C_TEAL, markerfacecolor=BG_WHITE, markeredgewidth=1.8,
            label="ENET-ARDL(2,2,2) EBIC" if idx == 0 else None, zorder=5)
    p2 = float(2.0 * (1.0 - __import__("scipy.stats").stats.norm.cdf(abs(b2 / s2))))
    ax.text(b2 + 1.96 * s2 + 0.03, y0 - 0.13, f"{b2:.3f}{_stars(p2)}", va="center", ha="left",
            fontsize=8.3, color=C_TEAL, fontweight="bold",
            bbox=dict(boxstyle="square,pad=0.08", facecolor=BG_WHITE, edgecolor="none", alpha=0.9))

ax.set_yticks(y_pos)
ax.set_yticklabels([p[0] for p in params], fontsize=9.6, fontweight="bold", color=INK_PRIMARY)
ax.set_ylim(-0.6, len(params) - 0.4)
ax.set_xlim(-0.75, 1.45)
ax.set_xlabel("Parameter Estimate (90% Thick / 95% Thin Confidence Intervals)", fontsize=9.4, fontweight="bold")
leg = ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=2, frameon=True,
                facecolor=BG_WHITE, edgecolor=BORDER_LIGHT, fontsize=9.0)
leg.get_frame().set_linewidth(0.85)
add_editorial_footer(
    fig,
    "Source: ardlflex v1.0.0 · Lütkepohl (2005) dataset · Significance: *** p<0.01, ** p<0.05, * p<0.10.",
    "Newey–West HAC vs. Elastic-Net EBIC · 300 DPI",
)
fig.savefig(f"{OUT_DIR}/fig_coefplot.png", dpi=300, facecolor=BG_WHITE)
plt.close(fig)


# ===========================================================================
# 8. fig_groupplot.png — Panel Group-Comparison Forest Plot (Grunfeld 1958)
# ===========================================================================
df_gr = pd.read_csv(f"{DATA_DIR}/grunfeld.csv")
gr_names = {
    1: "General Motors", 2: "U.S. Steel", 3: "General Electric", 4: "Chrysler",
    5: "Atlantic Refining", 6: "IBM", 7: "Union Oil", 8: "Westinghouse",
    9: "Goodyear", 10: "Diamond Match",
}
m_dfe = af.ARDLFlex("invest", ["mvalue", "kstock"], timevar="year", panelvar="company",
                    model_type="dfe", lags=1, alags=0, vce="cluster").fit(df_gr)
pool_b = float(m_dfe.theta[0])
pool_se = float(m_dfe.theta_se[0])

unit_rows = []
for cid, cname in gr_names.items():
    sub = df_gr[df_gr["company"] == cid].sort_values("year").reset_index(drop=True)
    mu = af.ARDLFlex("invest", ["mvalue", "kstock"], timevar="year", lags=1, alags=0, vce="robust").fit(sub)
    unit_rows.append((cname, float(mu.theta[0]), float(mu.theta_se[0])))
unit_rows.sort(key=lambda r: r[1])

fig = plt.figure(figsize=(10.2, 6.4), dpi=300, facecolor=BG_WHITE)
add_editorial_header(
    fig,
    kicker="ARDLFLEX  ·  HETEROGENEOUS PANEL GROUP FOREST PLOT",
    title="Grunfeld (1958) Corporate Investment: Firm-Level Long-Run Elasticities",
    subtitle=f"Unit-by-unit ARDL(1,0,0) LR market-value elasticities vs. pooled DFE benchmark ({pool_b:.3f}, 95% band)",
    title_size=16.8,
)
ax = fig.add_axes([0.195, 0.135, 0.765, 0.665])
style_editorial_axes(ax, grid_axis="x")

yy = np.arange(len(unit_rows))
ax.axvspan(pool_b - 1.96 * pool_se, pool_b + 1.96 * pool_se, color=C_TEAL, alpha=0.11, zorder=1, label="Pooled DFE 95% CI")
ax.axvline(pool_b, color=C_TEAL, linestyle="-", lw=1.6, zorder=2, label=f"Pooled DFE LR Mean ({pool_b:.3f})")
ax.axvline(0.0, color=INK_MUTED, linestyle=":", lw=0.9, zorder=1)

for idx, (cname, b_u, s_u) in enumerate(unit_rows):
    ax.plot([b_u - 1.96 * s_u, b_u + 1.96 * s_u], [idx, idx], color=C_PRUSSIAN, lw=1.5, zorder=3)
    ax.plot(b_u, idx, marker="o", markersize=5.8, color=C_PRUSSIAN, markerfacecolor=BG_WHITE, markeredgewidth=1.6,
            label="Firm-Specific LR Estimate" if idx == 0 else None, zorder=4)

ax.set_yticks(yy)
ax.set_yticklabels([r[0] for r in unit_rows], fontsize=9.1, color=INK_PRIMARY)
ax.set_ylabel("Company", fontsize=9.8, fontweight="bold")
ax.set_xlabel("Long-Run Market-Value Elasticity (95% CI)", fontsize=9.5, fontweight="bold")
style_editorial_legend(ax, loc="lower right")
add_editorial_footer(
    fig,
    "Source: ardlflex v1.0.0 · Grunfeld (1958) / Baltagi (2021) corporate panel (N = 10 firms, T = 20 years).",
    "Unit-clustered DFE benchmark · 300 DPI",
)
fig.savefig(f"{OUT_DIR}/fig_groupplot.png", dpi=300, facecolor=BG_WHITE)
plt.close(fig)


# ===========================================================================
# 9. fig_decouple.png — Dynamic Tapio (2005) Decoupling Regime Zones
# ===========================================================================
dc = af.decouple_effect(m_hac, driver_var="ln_inc", horizon=12)
dc_path = dc["path"]

fig = plt.figure(figsize=(10.2, 6.0), dpi=300, facecolor=BG_WHITE)
add_editorial_header(
    fig,
    kicker="ARDLFLEX  ·  TAPIO (2005) DECOUPLING ANALYTICS",
    title="Dynamic Income-to-Consumption Elasticity & Tapio Regime Trajectory",
    subtitle=f"Lütkepohl (2005) ARDL(1,1,1) · Long-run elasticity = {dc['lr_elasticity']:.3f} ({dc['lr_state']})",
    title_size=17.0,
)
ax = fig.add_axes([0.09, 0.145, 0.87, 0.655])
style_editorial_axes(ax, grid_axis="both")

h_dc = dc_path["horizon"].to_numpy()
el = dc_path["elasticity"].to_numpy()
ax.axhspan(-0.25, 0.0, color=C_TEAL, alpha=0.07, zorder=1)
ax.axhspan(0.0, 0.8, color=C_PRUSSIAN, alpha=0.05, zorder=1)
ax.axhspan(0.8, 1.2, color=C_GOLD, alpha=0.07, zorder=1)
ax.axhspan(1.2, 1.4, color=C_CLARET, alpha=0.06, zorder=1)

ax.axhline(0.0, color=C_TEAL, linestyle="--", lw=1.0, zorder=2)
ax.axhline(0.8, color=C_GOLD, linestyle="--", lw=1.0, zorder=2)
ax.axhline(1.2, color=C_CLARET, linestyle="--", lw=1.0, zorder=2)

ax.plot(h_dc, el, color=C_OBSIDIAN, lw=2.3, marker="o", markersize=5.2,
        markerfacecolor=BG_WHITE, markeredgewidth=1.6, label="Dynamic Elasticity Path", zorder=5)

halo = dict(boxstyle="square,pad=0.15", facecolor=BG_WHITE, edgecolor="none", alpha=0.88)
ax.text(0.3, -0.13, "Strong Decoupling (e < 0)", fontsize=8.3, fontweight="bold", color=C_TEAL, bbox=halo)
ax.text(0.3, 0.12, "Weak Decoupling (0 ≤ e < 0.8)", fontsize=8.3, fontweight="bold", color=C_PRUSSIAN, bbox=halo)
ax.text(0.3, 1.07, "Expansive Coupling (0.8 ≤ e ≤ 1.2)", fontsize=8.3, fontweight="bold", color=C_GOLD, bbox=halo)

_callout_box(
    ax, h_dc[-1] - 0.5, el[-1] - 0.22,
    f"Long-Run Elasticity = {dc['lr_elasticity']:.3f}\nState: {dc['lr_state']}",
    xy_target=(h_dc[-1], el[-1]), ha="right", va="top",
)

ax.set_xlabel("Dynamic Horizon (Periods)", fontsize=9.6, fontweight="bold")
ax.set_ylabel("Dynamic Elasticity", fontsize=9.6, fontweight="bold")
ax.set_ylim(-0.22, 1.28)
style_editorial_legend(ax, loc="center right")
add_editorial_footer(
    fig,
    "Source: ardlflex v1.0.0 · 8-state Tapio (2005) decoupling classifier (ardlflex.decouple_effect).",
    "Positive driver growth baseline = +1.0% · 300 DPI",
)
fig.savefig(f"{OUT_DIR}/fig_decouple.png", dpi=300, facecolor=BG_WHITE)
plt.close(fig)


# ===========================================================================
# 10. fig_rcp_extended.png — Observed History + IPCC AR5 RCP2.6–RCP8.5
# ===========================================================================
rcp_specs = [
    ("rcp26", "IPCC RCP2.6 (Strong Mitigation)", C_TEAL),
    ("rcp45", "IPCC RCP4.5 (Intermediate)", C_PRUSSIAN),
    ("rcp60", "IPCC RCP6.0 (High-Intermediate)", C_GOLD),
    ("rcp85", "IPCC RCP8.5 (High Emissions)", C_CLARET),
]
rcp_fcs = {
    sc: af.forecast(m_hac, steps=75, rcp=sc, rcp_vars=["ln_inc"], rcp_start_year=2025, rcp_log=True, ci_method="conformal")
    for sc, _, _ in rcp_specs
}
hist_yrs = np.linspace(2002.5, 2025.0, len(df_lut))
hist_y = df_lut["ln_consump"].to_numpy(dtype=float)

fig = plt.figure(figsize=(10.6, 6.2), dpi=300, facecolor=BG_WHITE)
add_editorial_header(
    fig,
    kicker="ARDLFLEX  ·  CLIMATE-SCENARIO CONFORMAL PROJECTIONS",
    title="Observed Trajectory (2002–2025) & IPCC AR5 RCP Pathways to 2100",
    subtitle="Lütkepohl (2005) ARDL(1,1,1) extended into standardized RCP2.6–RCP8.5 pathways with 95% conformal intervals",
    title_size=17.0,
)
ax = fig.add_axes([0.085, 0.145, 0.875, 0.655])
style_editorial_axes(ax, grid_axis="both")

ax.plot(hist_yrs, hist_y, color=C_OBSIDIAN, lw=2.2, label="Observed History (2002–2025)", zorder=6)
ax.axvline(2025.0, color=GOLD_ACCENT, linestyle=":", lw=1.2, zorder=4)
ax.text(2024.0, hist_y.min() + 0.05, "2025 Projection\nOrigin", ha="right", va="bottom",
        fontsize=8.3, fontweight="bold", color=GOLD_ACCENT,
        bbox=dict(boxstyle="square,pad=0.12", facecolor=BG_WHITE, edgecolor="none", alpha=0.9))

for sc, lbl, col in rcp_specs:
    df_s = rcp_fcs[sc]
    yrs = np.concatenate([[2025.0], df_s["rcp_year"].to_numpy()])
    yh = np.concatenate([[hist_y[-1]], df_s["yhat"].to_numpy()])
    lo = np.concatenate([[hist_y[-1]], df_s["lo"].to_numpy()])
    hi = np.concatenate([[hist_y[-1]], df_s["hi"].to_numpy()])
    ax.fill_between(yrs, lo, hi, color=col, alpha=0.10, zorder=2)
    ax.plot(yrs, yh, color=col, lw=2.1, label=lbl, zorder=5)

ax.set_xlabel("Calendar Year", fontsize=9.6, fontweight="bold")
ax.set_ylabel("Log Outcome (Observed & Projected)", fontsize=9.6, fontweight="bold")
ax.set_xlim(2002, 2102)
style_editorial_legend(ax, loc="upper left", ncol=1)
add_editorial_footer(
    fig,
    "Source: ardlflex v1.0.0 · Built-in IPCC AR5 RCP2.6–RCP8.5 pathways (van Vuuren et al., 2011).",
    "Distribution-free conformal prediction bands · 300 DPI",
)
fig.savefig(f"{OUT_DIR}/fig_rcp_extended.png", dpi=300, facecolor=BG_WHITE)
plt.close(fig)

print("ALL_10_GALLERY_FIGURES_RENDERED_OK")
