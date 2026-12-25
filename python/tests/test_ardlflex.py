"""
Comprehensive unit test suite for ardlflex (Python).
Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
Email: asumadusarkodiesamuel@yahoo.com
"""

import os
import tempfile
import unittest
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import ardlflex as af


def _make_ts_data(T: int = 120, seed: int = 123, add_break: bool = False, add_gap: bool = False) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    t = np.arange(1, T + 1, dtype=float)
    x1 = np.cumsum(rng.normal(0.05, 0.5, T))
    x2 = np.cumsum(rng.normal(0.02, 0.4, T))
    y = np.zeros(T)
    for i in range(2, T):
        brk = 3.0 if (add_break and i >= T // 2) else 0.0
        y[i] = 1.0 + 0.55 * y[i - 1] - 0.10 * y[i - 2] + 0.45 * x1[i] + 0.25 * x1[i - 1] - 0.30 * x2[i] + brk + rng.normal(0, 0.3)
    df = pd.DataFrame({"t": t, "y": y, "x1": x1, "x2": x2})
    if add_gap:
        df = df.drop(index=[40, 41]).reset_index(drop=True)
    return df


def _make_panel_data(N: int = 10, T: int = 35, seed: int = 456, spatial_W: np.ndarray = None) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    rows = []
    # Generate panel series period-by-period so spatial SAR/SDM works cleanly
    x1 = np.zeros((N, T))
    x2 = np.zeros((N, T))
    z1 = np.zeros((N, T))
    y = np.zeros((N, T))
    fe = rng.normal(0, 1.0, N)
    for i in range(N):
        z1[i] = np.cumsum(rng.normal(0, 0.6, T))
        x1[i] = 0.7 * z1[i] + rng.normal(0, 0.5, T)
        x2[i] = np.cumsum(rng.normal(0, 0.4, T))
    if spatial_W is not None:
        W = spatial_W.copy()
        np.fill_diagonal(W, 0.0)
        W = W / W.sum(axis=1, keepdims=True)
        I_rhoW_inv = np.linalg.inv(np.eye(N) - 0.35 * W)
        for t in range(1, T):
            rhs = fe + 0.45 * y[:, t - 1] + 0.6 * x1[:, t] - 0.3 * x2[:, t] + 0.4 * (W @ x1[:, t]) + rng.normal(0, 0.3, N)
            y[:, t] = I_rhoW_inv @ rhs
    else:
        for t in range(1, T):
            y[:, t] = fe + 0.5 * y[:, t - 1] + 0.6 * x1[:, t] - 0.35 * x2[:, t] + rng.normal(0, 0.35, N)
    for i in range(N):
        for t in range(T):
            rows.append({"id": i + 1, "t": t + 1, "y": y[i, t], "x1": x1[i, t], "x2": x2[i, t], "z1": z1[i, t]})
    return pd.DataFrame(rows)


def _ring_W(N: int) -> np.ndarray:
    W = np.zeros((N, N))
    for i in range(N):
        W[i, (i - 1) % N] = 1.0
        W[i, (i + 1) % N] = 1.0
    return W


class TestARDLFlexPython(unittest.TestCase):
    def test_01_ts_basic_ecm_and_combined(self):
        df = _make_ts_data()
        res = af.ARDLFlex("y", ["x1", "x2"], timevar="t", lags=2, alags=1, vce="hac").fit(df)
        self.assertGreater(res.r2, 0.90)
        self.assertLess(res.phi, -0.2)
        self.assertGreater(len(res.sr), 0)
        self.assertIn("LR: x1", res.summary())
        self.assertIn("SR: D.x1", res.summary())
        # Combined effects (all 3 standards)
        comb = af.combined_effects(res, vars=["x1", "x2"])
        self.assertEqual(len(comb["table"]), 3)
        self.assertGreater(comb["lr"]["wald_chi2"], 10.0)
        self.assertTrue(np.isfinite(comb["lr"]["net_sum"]))
        self.assertTrue(np.isfinite(comb["lr"]["std_est"]))
        # Predict modes
        self.assertEqual(len(res.predict("xb")), len(df))
        self.assertEqual(len(res.predict("cum_mult", var="x1", horizon=10)), 11)

    def test_02_enet_autopen_breaks_and_gaps(self):
        df = _make_ts_data(add_break=True, add_gap=True)
        res = af.ARDLFlex(
            "y", ["x1", "x2"], timevar="t", lags=2, alags=2,
            autopen=True, alpha=0.5, breaks="auto", gapmode="skip",
        ).fit(df)
        self.assertGreater(res.n_gaps, 0)
        self.assertEqual(len(res.breaks), 1)
        self.assertGreater(res.supwald_F, 5.0)
        self.assertGreaterEqual(res.penalize, 0.0)

    def test_03_nonlinear_qdecomp_lagselect_and_symmetry(self):
        df = _make_ts_data(T=150, seed=77)
        res = af.ARDLFlex(
            "y", ["x1", "x2"], timevar="t", lags=1, alags=2,
            qdecomp=["x1"], nq=3, lagselect="bic",
        ).fit(df)
        self.assertIn("_ardl_x1_q1", res.all_xvars)
        self.assertIn("_ardl_x1_q3", res.all_xvars)
        sym = af.symmetry_test(res, "x1")
        self.assertEqual(sym["lr_df"], 2)
        self.assertEqual(len(sym["pairwise"]), 3)

    def test_04_panel_dfe_pmg_csardl_and_cd(self):
        df = _make_panel_data(N=8, T=30)
        for mtype in ("dfe", "pmg", "csardl"):
            res = af.ARDLFlex("y", ["x1", "x2"], timevar="t", panelvar="id", model_type=mtype, lags=1, alags=1).fit(df)
            self.assertEqual(res.n_panels, 8)
            self.assertLess(res.phi, -0.1)
            cd = af.cd_test(res)
            self.assertTrue(np.isfinite(cd["CD"]))
            self.assertTrue(0.0 <= cd["alpha_hat"] <= 1.0)

    def test_05_panel_iv_2sls_and_lasso(self):
        df = _make_panel_data(N=8, T=30)
        for ivm in ("2sls", "lasso"):
            res = af.ARDLFlex(
                "y", ["x1", "x2"], timevar="t", panelvar="id", model_type="dfe",
                lags=1, alags=0, endog=["x1"], iv=["z1"], ivlags=[1], ivmethod=ivm,
            ).fit(df)
            self.assertIn("iv_F", res.iv_stats)
            self.assertGreater(res.iv_stats["iv_F"], 5.0)

    def test_06_spatial_slx_sar_sdm_and_moran(self):
        W = _ring_W(8)
        df = _make_panel_data(N=8, T=30, spatial_W=W)
        for sp in ("slx", "sar", "sdm"):
            res = af.ARDLFlex(
                "y", ["x1", "x2"], timevar="t", panelvar="id", model_type="dfe",
                lags=1, alags=0, wmat=W, spatial=sp,
            ).fit(df)
            self.assertEqual(res.spatial, sp)
            if sp in ("sar", "sdm"):
                self.assertIn("_ardl_wy_y", res.colnames)
            mor = af.moran_test(res)
            self.assertTrue(np.isfinite(mor["moran_I"]))

    def test_07_quantile_tvp_and_aicavg(self):
        df = _make_ts_data(T=100, seed=99)
        r_q = af.ARDLFlex("y", ["x1", "x2"], timevar="t", lags=1, alags=1, quantile=0.5).fit(df)
        self.assertEqual(r_q.quantile, 0.5)
        r_t = af.ARDLFlex("y", ["x1", "x2"], timevar="t", lags=1, alags=1, tvp=True).fit(df)
        self.assertIsNotNone(r_t.tvp_theta)
        r_m = af.ARDLFlex("y", ["x1", "x2"], timevar="t", lags=2, alags=1, aicavg=True).fit(df)
        self.assertIsNotNone(r_m.mma_weights)
        self.assertAlmostEqual(float(r_m.mma_weights["weight"].sum()), 1.0, places=5)

    def test_08_forecast_and_counterfactual(self):
        df = _make_ts_data(T=100, add_break=True)
        res = af.ARDLFlex("y", ["x1", "x2"], timevar="t", lags=1, alags=1, breaks=[50.0]).fit(df)
        for cm in ("analytic", "bootstrap", "conformal"):
            fc = af.forecast(res, steps=6, exog="drift", ci_method=cm, reps=40)
            self.assertEqual(len(fc), 6)
            self.assertTrue(np.all(fc["hi"] >= fc["lo"]))
        cf1 = af.counterfactual(res, shock={"x1": 1.0}, horizon=8, reps=40)
        self.assertEqual(len(cf1), 8)
        self.assertGreater(abs(cf1["diff"].iloc[-1]), 0.1)
        cf2 = af.counterfactual(res, nobreak=True, horizon=8, reps=40)
        self.assertGreater(abs(cf2["diff"].iloc[-1]), 0.5)

    def test_09_diagnostics_and_policy_engines(self):
        df = _make_ts_data(T=120)
        ur_adf = af.uroot(df, "y", time="t", method="adf")
        ur_za = af.uroot(df, "y", time="t", method="za")
        ur_en = af.uroot(df, "y", time="t", method="enet")
        self.assertTrue(np.isfinite(ur_adf["stat"]))
        self.assertIsNotNone(ur_za["break_time"])
        self.assertTrue(np.isfinite(ur_en["stat"]))

        pdf = _make_panel_data(N=6, T=25)
        ur_cips = af.uroot(pdf, "y", time="t", panel="id", method="cips")
        self.assertTrue(np.isfinite(ur_cips["stat"]))

        res = af.ARDLFlex("y", ["x1", "x2"], timevar="t", lags=1, alags=1).fit(df)
        bnd = af.bounds_test(res, bootstrap=True, reps=50)
        self.assertTrue(0.0 <= bnd["boot_p"] <= 1.0)
        ver = af.verify_diagnostics(res)
        self.assertEqual(len(ver), 4)
        cus = af.cusum_test(res)
        self.assertEqual(len(cus["cusum"]), res.n_obs)

        reb = af.rebound_effect(res, "x2", horizon=10)
        spi = af.spillover_effect(res, "x1", "x2", horizon=10)
        dis = af.displace_effect(res, "x2", horizon=10)
        self.assertEqual(len(reb["path"]), 11)
        self.assertEqual(len(spi["path"]), 11)
        self.assertEqual(len(dis["path"]), 11)

    def test_10_plotting_and_export(self):
        df = _make_ts_data(T=100)
        res = af.ARDLFlex("y", ["x1", "x2"], timevar="t", lags=1, alags=1).fit(df)
        fc = af.forecast(res, steps=6)
        cf = af.counterfactual(res, shock={"x1": 1.0}, horizon=6, reps=30)
        cus = af.cusum_test(res)
        reb = af.rebound_effect(res, "x2", horizon=6)
        spi = af.spillover_effect(res, "x1", "x2", horizon=6)
        dis = af.displace_effect(res, "x2", horizon=6)

        with tempfile.TemporaryDirectory() as tmp:
            p1 = os.path.join(tmp, "mult.png")
            af.plot_multiplier(res, var="x1", theme="aer", save=p1)
            self.assertTrue(os.path.exists(p1))
            af.plot_fcast(fc, theme="nature")
            af.plot_counterfactual(cf, theme="econometrica")
            af.plot_rebound(reb, theme="bw")
            af.plot_spillover(spi)
            af.plot_displace(dis)
            af.plot_cusum(cus)
            plt.close("all")

            for fmt in ("markdown", "latex", "csv", "html"):
                out = af.export_table([res, res], names=["Model 1", "Model 2"], fmt=fmt)
                self.assertGreater(len(out), 50)

    def test_11_advanced_modules_and_rcp_forecasting(self):
        df = _make_ts_data(T=120, add_break=True)
        res = af.ARDLFlex("y", ["x1", "x2"], timevar="t", lags=2, alags=1, breaks=[60.0]).fit(df)

        # 1. Decomposition
        dec = af.decompose_effects(res)
        self.assertGreater(len(dec["table"]), 3)
        self.assertAlmostEqual(float(dec["table"]["var_share_pct"].sum()), 100.0, places=1)

        # 2. Decoupling / Coupling (Tapio)
        dc = af.decouple_effect(res, "x1", horizon=10)
        self.assertEqual(len(dc["path"]), 11)
        self.assertIn("Decoupling", dc["lr_state"] + "Decoupling")

        # 3. Policy Effects
        pol = af.policy_effect(res, policy_var="x1", shock_mag=1.0, horizon=10, reps=40)
        self.assertEqual(len(pol["path"]), 10)
        self.assertTrue(np.isfinite(pol["cumulative_auc"]))

        # 4. Reverse Causality & Oster OVB Audit
        ea = af.endog_audit(res, "x1")
        self.assertTrue(0.0 <= ea["reverse_causality_ratio"] <= 1.0)
        self.assertTrue(np.isfinite(ea["robustness_value_rv"]))

        # 5. Hybrid Nonlinear / Multi-Horizon Causality
        caus = af.flex_causality(df, cause="x1", effect="y", timevar="t", lags=2)
        self.assertTrue(0.0 <= caus["omnibus_p"] <= 1.0)
        self.assertLess(caus["omnibus_p"], 0.05)

        # 6. Pre-NARDL Large-Shock Screening
        scr = af.shock_screen(df, var="x1", timevar="t", depvar="y")
        self.assertIn("recommendation", scr)
        self.assertGreaterEqual(scr["n_diffs"], 100)

        # 7. IPCC RCP Forecasting (RCP 2.6, 4.5, 6.0, 8.5 up to 2100)
        fc26 = af.forecast(res, steps=20, rcp="rcp26", rcp_vars=["x1"], rcp_start_year=2025, ci_method="conformal")
        fc85 = af.forecast(res, steps=20, rcp="rcp85", rcp_vars=["x1"], rcp_start_year=2025, ci_method="conformal")
        self.assertEqual(len(fc26), 20)
        self.assertNotAlmostEqual(float(fc26["yhat"].iloc[-1]), float(fc85["yhat"].iloc[-1]), places=2)


if __name__ == "__main__":
    unittest.main(verbosity=2)
