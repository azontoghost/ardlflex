"""
Empirical Benchmark Replications for ardlflex across 4 Published Studies:
  1. Lutkepohl (2005) - West German Macro Quarterly (Time-Series ARDL/ECM + Combined + ENET)
  2. Grunfeld (1958) / Baltagi (2021) - Corporate Investment Panel (DFE, PMG, CS-ARDL vs Classic FE)
  3. Arellano & Bond (1991) - UK Firm Employment Panel (DFE vs 2SLS vs Post-Lasso Panel IV)
  4. Harvey & Durbin (1986) - UK Seatbelts Law (Sup-Wald Auto Break + Nobreak Counterfactual + QDecomp)
"""
import sys
sys.path.insert(0, r"C:\Users\asuma\.gemini\antigravity\scratch\ardlflex-python")

import numpy as np
import pandas as pd
import ardlflex as af

DATA_DIR = r"C:\Users\asuma\.gemini\antigravity\scratch\ardlflex\benchmarks\data"

print("=" * 80)
print("BENCHMARK 1: Lutkepohl (2005) West German Macro (1960Q1-1982Q4)")
print("=" * 80)
df1 = pd.read_csv(f"{DATA_DIR}/lutkepohl2.csv")
df1["t"] = np.arange(1, len(df1) + 1, dtype=float)
df1 = df1.dropna(subset=["ln_consump", "ln_inc", "ln_inv"]).reset_index(drop=True)

# Classic ARDL(1,1,1) vs Elastic-Net EBIC ARDL(2,2,2)
m1_base = af.ARDLFlex("ln_consump", ["ln_inc", "ln_inv"], timevar="t", lags=1, alags=1, vce="ols").fit(df1)
m1_hac  = af.ARDLFlex("ln_consump", ["ln_inc", "ln_inv"], timevar="t", lags=1, alags=1, vce="hac").fit(df1)
m1_enet = af.ARDLFlex("ln_consump", ["ln_inc", "ln_inv"], timevar="t", lags=2, alags=2, autopen=True, alpha=0.5, vce="hac").fit(df1)
b1 = af.bounds_test(m1_base, bootstrap=True, reps=500)
c1 = af.combined_effects(m1_hac, vars=["ln_inc", "ln_inv"])
v1 = af.verify_diagnostics(m1_base)
fc1 = af.forecast(m1_hac, steps=4, exog="drift", ci_method="conformal")
print(f"N={m1_base.n_obs}, R2={m1_base.r2:.4f}, RMSE={m1_base.rmse:.5f}")
print(f"EC phi={m1_base.phi:.4f} (SE={m1_base.phi_se:.4f}), Half-life={m1_base.halflife:.2f} qtrs, Bounds F={b1['F_stat']:.2f} ({b1['verdict']})")
print(f"LR ln_inc={m1_base.theta[0]:.4f} (SE={m1_base.theta_se[0]:.4f}), LR ln_inv={m1_base.theta[1]:.4f} (SE={m1_base.theta_se[1]:.4f})")
print(f"SR D.ln_inc={m1_base.sr[0]:.4f} (SE={m1_base.sr_se[0]:.4f}), SR D.ln_inv={m1_base.sr[1]:.4f} (SE={m1_base.sr_se[1]:.4f})")
print(f"ENET(2,2,2) autopen lam={m1_enet.penalize:.5f}: LR ln_inc={m1_enet.theta[0]:.4f}, LR ln_inv={m1_enet.theta[1]:.4f}, R2={m1_enet.r2:.4f}")
print(f"Combined LR: Wald chi2={c1['lr']['wald_chi2']:.2f} (p={c1['lr']['wald_p']:.4f}), NetSum={c1['lr']['net_sum']:.4f} (SE={c1['lr']['net_se']:.4f}), 1-SD={c1['lr']['std_est']:.4f}")
print("Verify:", v1[["test", "stat", "p_value", "status"]].to_dict(orient="records"))
print(f"Conformal 4-step forecast last yhat={fc1['yhat'].iloc[-1]:.4f} [{fc1['lo'].iloc[-1]:.4f}, {fc1['hi'].iloc[-1]:.4f}]")

print("\n" + "=" * 80)
print("BENCHMARK 2: Grunfeld (1958) / Baltagi (2021) Investment Panel (N=10, T=20)")
print("=" * 80)
df2 = pd.read_csv(f"{DATA_DIR}/grunfeld.csv")
# Static FE baseline (Baltagi Table 2.1: mvalue=0.1101, kstock=0.3101)
df2_dm = df2.copy()
for col in ["invest", "mvalue", "kstock"]:
    df2_dm[col] = df2[col] - df2.groupby("company")[col].transform("mean")
X_fe = df2_dm[["mvalue", "kstock"]].to_numpy()
b_fe = np.linalg.lstsq(X_fe, df2_dm["invest"].to_numpy(), rcond=None)[0]
print(f"Static Within-FE (Baltagi benchmark): mvalue={b_fe[0]:.4f}, kstock={b_fe[1]:.4f}")

m2_dfe = af.ARDLFlex("invest", ["mvalue", "kstock"], timevar="year", panelvar="company", model_type="dfe", lags=1, alags=0, vce="cluster").fit(df2)
m2_pmg = af.ARDLFlex("invest", ["mvalue", "kstock"], timevar="year", panelvar="company", model_type="pmg", lags=1, alags=0).fit(df2)
m2_csa = af.ARDLFlex("invest", ["mvalue", "kstock"], timevar="year", panelvar="company", model_type="csardl", lags=1, alags=0, vce="cluster").fit(df2)
cd2_dfe = af.cd_test(m2_dfe)
cd2_csa = af.cd_test(m2_csa)
for nm, m in [("DFE", m2_dfe), ("PMG", m2_pmg), ("CS-ARDL", m2_csa)]:
    print(f"{nm:8s}: N={m.n_obs}, phi={m.phi:.4f} (SE={m.phi_se:.4f}), LR_mvalue={m.theta[0]:.4f} (SE={m.theta_se[0]:.4f}), LR_kstock={m.theta[1]:.4f} (SE={m.theta_se[1]:.4f}), R2={m.r2:.4f}")
print(f"CD(DFE): CD={cd2_dfe['CD']:.3f} (p={cd2_dfe['CD_p']:.4f}), alpha_hat={cd2_dfe['alpha_hat']:.3f}")
print(f"CD(CS-ARDL): CD={cd2_csa['CD']:.3f} (p={cd2_csa['CD_p']:.4f}), alpha_hat={cd2_csa['alpha_hat']:.3f}")

print("\n" + "=" * 80)
print("BENCHMARK 3: Arellano & Bond (1991) UK Employment Unbalanced Panel (N=140)")
print("=" * 80)
df3 = pd.read_csv(f"{DATA_DIR}/abdata.csv")
df3 = df3.dropna(subset=["id", "year", "n", "w", "k", "ys"]).reset_index(drop=True)
m3_dfe   = af.ARDLFlex("n", ["w", "k", "ys"], timevar="year", panelvar="id", model_type="dfe", lags=1, alags=0, vce="cluster").fit(df3)
m3_2sls  = af.ARDLFlex("n", ["w", "k", "ys"], timevar="year", panelvar="id", model_type="dfe", lags=1, alags=0,
                       endog=["w"], ivlags=[1, 2], ivmethod="2sls", vce="cluster").fit(df3)
m3_lasso = af.ARDLFlex("n", ["w", "k", "ys"], timevar="year", panelvar="id", model_type="dfe", lags=1, alags=0,
                       endog=["w"], ivlags=[1, 2], ivmethod="lasso", vce="cluster").fit(df3)
for nm, m in [("DFE-OLS", m3_dfe), ("Panel-2SLS", m3_2sls), ("Post-Lasso IV", m3_lasso)]:
    iv_s = f" | FS-F={m.iv_stats['iv_F']:.2f}, WH-p={m.iv_stats['iv_whp']:.4f}, J-p={m.iv_stats['iv_Jp']:.4f}" if m.iv_stats else ""
    print(f"{nm:14s}: N={m.n_obs}, G={m.n_panels}, L1.n={m.b[0]:.4f}, w={m.b[1]:.4f}, k={m.b[2]:.4f}, ys={m.b[3]:.4f} | LR_w={m.theta[0]:.4f}, LR_k={m.theta[1]:.4f}{iv_s}")

print("\n" + "=" * 80)
print("BENCHMARK 4: Harvey & Durbin (1986) UK Road Casualties & Seatbelt Law (T=192)")
print("=" * 80)
df4 = pd.read_csv(f"{DATA_DIR}/seatbelts.csv")
df4["ln_dk"]  = np.log(df4["DriversKilled"])
df4["ln_kms"] = np.log(df4["kms"])
df4["ln_pp"]  = np.log(df4["PetrolPrice"])
# Published Jan 1983 seatbelt law corresponds to t=170 (1983.083)
m4_exp  = af.ARDLFlex("ln_dk", ["ln_kms", "ln_pp"], timevar="t", lags=1, alags=1, breaks=[170.0], vce="hac").fit(df4)
m4_auto = af.ARDLFlex("ln_dk", ["ln_kms", "ln_pp"], timevar="t", lags=1, alags=1, breaks="auto", vce="hac").fit(df4)
m4_qd   = af.ARDLFlex("ln_dk", ["ln_kms", "ln_pp"], timevar="t", lags=1, alags=1, qdecomp=["ln_pp"], nq=3, breaks=[170.0], vce="hac").fit(df4)
cf4     = af.counterfactual(m4_exp, nobreak=True, start=170.0, horizon=12, reps=400)
sym4    = af.symmetry_test(m4_qd, "ln_pp")
brk_idx_e = m4_exp.colnames.index("brk_1")
brk_se_e  = np.sqrt(m4_exp.V[brk_idx_e, brk_idx_e])
brk_pct   = 100.0 * (np.exp(m4_exp.b[brk_idx_e]) - 1.0)
print(f"Explicit Jan 1983 Law (t=170): brk_1={m4_exp.b[brk_idx_e]:.4f} (SE={brk_se_e:.4f}) => immediate {brk_pct:.1f}% drop | LR break = {m4_exp.b[brk_idx_e]/(-m4_exp.phi):.4f} ({100*(np.exp(m4_exp.b[brk_idx_e]/(-m4_exp.phi))-1):.1f}%)")
print(f"Auto Sup-Wald Break Scan: detected t={m4_auto.breaks[0]:.0f} (year={df4.loc[df4['t']==m4_auto.breaks[0], 'year'].iloc[0]:.2f}), Sup-Wald F={m4_auto.supwald_F:.2f}")
print(f"No-Break 12-month Counterfactual: mean log-diff (no-law minus law) = {cf4['diff'].mean():.4f} => +{100*(np.exp(cf4['diff'].mean())-1):.1f}% more deaths without law")
print(f"Quantile-Decomp (ln_pp, nq=3): LR symmetry chi2={sym4['lr_chi2']:.3f} (p={sym4['lr_p']:.4f}), thetas={sym4['lr_thetas']}")
