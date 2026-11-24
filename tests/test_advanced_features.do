*! test_advanced_features.do -- Unit tests for Post-Lasso IV, QARDL, TVP, MMA, Conformal CIs, estat, plot & export
version 16.0
clear all
set seed 202606

di as txt "=== Running test_advanced_features.do ==="

/* ----------------------------------------------------------------------------
   1. Time-Series: Quantile ARDL, TVP-ARDL, AICc Model Averaging, Conformal CIs, Backtest & Export
   ---------------------------------------------------------------------------- */
set obs 120
gen date = tq(1995q1) + _n - 1
format date %tq
tsset date

gen double x1 = rnormal(0, 1)
gen double x2 = rnormal(0, 1)
gen double e  = rnormal(0, 0.4)
gen double y  = 0
quietly replace y = 1.0 + 0.5*L.y + 0.8*x1 + 0.3*L.x1 + 0.4*x2 + e in 2/120

/* 1a. Quantile ARDL (10th, 50th, 90th percentiles) */
ardlflex y x1 x2, lags(1) alags(1) quantile(0.50)
assert abs(e(quantile) - 0.50) < 1e-8
assert abs(e(theta)[1, 1] - 2.2) < 0.5

ardlflex y x1 x2, lags(1) alags(1) quantile(0.10)
assert abs(e(quantile) - 0.10) < 1e-8

/* 1b. Kernel-Weighted Time-Varying Parameter (TVP) ARDL */
ardlflex y x1 x2, lags(1) alags(1) tvp bw(0.25)
confirm matrix e(tvp_theta)
assert e(tvp_bw) == 0.25
assert !missing(e(tvp_const))

/* 1c. AICc Model-Averaged Lag Selection (MMA) */
ardlflex y x1 x2, lags(3) alags(2) aicavg
confirm matrix e(mma_weights)
assert "`e(aicavg)'" == "aicavg"

/* 1d. Conformal Prediction Intervals & Out-of-Sample Backtest */
ardlflex y x1 x2, lags(1) alags(1) breaks(2015q1)
ardlflex_fcast, steps(6) exog(drift) ci_method(conformal)
assert "`r(ci_method)'" == "conformal"
assert r(steps) == 6

estat backtest, origin(2022q4) steps(6) exog(hold) ci_method(conformal)
assert r(bt_n) > 0
assert r(bt_rmse) >= 0

/* 1e. Publication Table Export (LaTeX, Markdown, CSV, RTF) */
ardlflex_export using "tmp_test_table.tex", replace
ardlflex_export using "tmp_test_table.md",  replace
ardlflex_export using "tmp_test_table.csv", replace
ardlflex_export using "tmp_test_table.rtf", replace
capture erase "tmp_test_table.tex"
capture erase "tmp_test_table.md"
capture erase "tmp_test_table.csv"
capture erase "tmp_test_table.rtf"

/* 1f. Asymmetric Pass-Through + estat asymmetry */
ardlflex y x1 x2, lags(1) alags(1) asymmetric(x1)
estat asymmetry
assert !missing(r(asym_p_x1))

/* ----------------------------------------------------------------------------
   2. Panel: Post-Lasso First-Stage IV (Many Instruments), estat cd, estat hausman
   ---------------------------------------------------------------------------- */
clear
set obs 500
gen id     = ceil(_n / 25)
bysort id: gen period = _n
xtset id period

gen double mu_i = rnormal(0, 1) if period == 1
bysort id (period): replace mu_i = mu_i[1]
/* 2 strong instruments + 6 pure-noise weak instruments */
gen double z1 = rnormal(0, 1)
gen double z2 = rnormal(0, 1)
forvalues w = 3/8 {
    gen double z`w' = rnormal(0, 1)
}
gen double u  = rnormal(0, 0.4)
gen double x1 = 0.9*z1 + 0.7*z2 + 0.8*u + rnormal(0, 0.2)
gen double x2 = rnormal(0, 1)
gen double y  = mu_i + 1.5*x1 + 0.5*x2 + u if period == 1
quietly {
    forvalues t = 2/25 {
        replace y = 0.5*y[_n-1] + 0.8*x1 + 0.4*x2 + mu_i + u if period == `t'
    }
}

/* Post-Lasso IV-DFE selects strong subset from 8 instruments */
ardlflex y x1 x2, lags(1) alags(0) dfe endog(x1) iv(z1 z2 z3 z4 z5 z6 z7 z8) ivmethod(lasso) vce(cluster id)
assert "`e(ivmethod)'" == "lasso"
assert e(iv_L_orig) == 8
assert e(iv_L) >= 1 & e(iv_L) <= 8
assert e(iv_F) > 10

/* Panel estat cd and estat hausman */
ardlflex y x1 x2, lags(1) alags(0) pmg
estat cd
assert !missing(r(cd_stat))
estat hausman
assert !missing(r(hausman_chi2))

di as result "PASSED: test_advanced_features.do"
