*! test_panel_pmg_dfe.do -- Unit tests for Panel ARDL (DFE, PMG, CS-ARDL, Unbalanced & Gaps)
version 16.0
clear all
set seed 202604

di as txt "=== Running test_panel_pmg_dfe.do ==="

/* Unbalanced panel: N=15 units, T=40 periods, common LR theta=2.0, heterogeneous SR phi_i */
set obs 600
gen id     = ceil(_n / 40)
bysort id: gen period = _n
xtset id period

gen double mu_i  = rnormal(0, 2) if period == 1
bysort id (period): replace mu_i = mu_i[1]
gen double phi_i = -0.25 - 0.35 * (id / 15)

gen double x1 = rnormal(0, 1) + 0.3 * sin(period / 5)
gen double x2 = rnormal(0, 1)
gen double e  = rnormal(0, 0.4)
gen double y  = mu_i + 2.0 * x1 + 1.0 * x2 + e if period == 1

quietly {
    forvalues t = 2/40 {
        replace y = y[_n-1] + phi_i * (y[_n-1] - 2.0 * x1 - 1.0 * x2) + 0.3 * (x1 - x1[_n-1]) + mu_i * (-phi_i) + e if period == `t'
    }
}

/* Introduce unbalancedness and an interior gap */
drop if id == 1 & period > 35
drop if id == 2 & period == 15

/* 1. Dynamic Fixed Effects (DFE) with clustered SEs */
ardlflex y x1 x2, lags(1) alags(1) dfe gapmode(skip) vce(cluster id)
assert "`e(model_type)'" == "dfe"
assert e(N_g) == 15
assert e(n_gaps) >= 1
assert abs(e(theta)[1, 1] - 2.0) < 0.4
assert abs(e(theta)[1, 2] - 1.0) < 0.4

/* 2. Pooled Mean Group (PMG) */
ardlflex y x1 x2, lags(1) alags(1) pmg gapmode(skip)
assert "`e(model_type)'" == "pmg"
assert e(N_g) == 15
confirm matrix e(pmg_theta)
assert abs(e(pmg_theta)[1, 1] - 2.0) < 0.4

/* 3. Cross-Sectional Averages (CS-ARDL) */
ardlflex y x1 x2, lags(1) alags(1) dfe csa
assert "`e(csa)'" == "csa"

/* 4. Panel predict xb & residuals */
predict double y_hat_p, xb
predict double res_p, residuals
quietly count if !missing(y_hat_p) & e(sample)
assert r(N) == e(N)

/* 5. Panel IV-DFE & Control-Function IV-PMG with Endogenous Regressor & Instruments */
clear
set obs 600
gen id     = ceil(_n / 40)
bysort id: gen period = _n
xtset id period

gen double mu_i = rnormal(0, 1.5) if period == 1
bysort id (period): replace mu_i = mu_i[1]

/* External strong instruments z1, z2; endogenous x1 correlated with structural error u */
gen double z1 = rnormal(0, 1)
gen double z2 = rnormal(0, 1)
gen double u  = rnormal(0, 0.5)
gen double x1 = 0.8 * z1 + 0.6 * z2 + 0.9 * u + rnormal(0, 0.3)
gen double x2 = rnormal(0, 1)
gen double y  = mu_i + 2.0 * x1 + 1.0 * x2 + u if period == 1
quietly {
    forvalues t = 2/40 {
        replace y = 0.5 * y[_n-1] + 1.0 * x1 + 0.5 * x2 + mu_i + u if period == `t'
    }
}
/* True long-run theta_1 = 1.0 / (1 - 0.5) = 2.0 */

/* Uninstrumented DFE is biased upward due to Cov(x1, u) > 0 */
ardlflex y x1 x2, lags(1) alags(0) dfe vce(cluster id)
scalar theta1_ols = e(theta)[1, 1]

/* Panel IV-DFE with external instruments z1 z2 */
ardlflex y x1 x2, lags(1) alags(0) dfe endog(x1) iv(z1 z2) vce(cluster id)
assert e(iv_F) > 10
assert e(iv_L) == 2
assert e(iv_M) == 1
assert !missing(e(iv_J))
assert !missing(e(iv_whF))
/* IV estimate should be much closer to true 2.0 than biased OLS */
assert abs(e(theta)[1, 1] - 2.0) < abs(theta1_ols - 2.0)

/* Panel IV-DFE with internal lagged instruments + external IVs + Nickell LDV instrumentation */
ardlflex y x1 x2, lags(1) alags(0) dfe endog(x1) iv(z1 z2) ivlags(2 3) endog_ldv vce(cluster id)
assert e(iv_F) > 10
assert e(iv_M) == 2

/* Control-Function IV-PMG */
ardlflex y x1 x2, lags(1) alags(0) pmg endog(x1) iv(z1 z2)
assert "`e(model_type)'" == "pmg"
assert e(iv_F) > 10
assert abs(e(pmg_theta)[1, 1] - 2.0) < 0.45

/* Verify post-estimation predict, forecast & counterfactual work seamlessly after Panel IV */
predict double y_iv_hat, xb
ardlflex_fcast, steps(4) exog(hold) panel(1)
assert r(steps) == 4
ardlflex_cf, shock(x1 = 1) horizon(4) reps(50) panel(1)
assert r(horizon) == 4

di as result "PASSED: test_panel_pmg_dfe.do"
