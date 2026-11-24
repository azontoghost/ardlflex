*! test_ts_basic.do -- Unit tests for Time-Series ARDL, HAC SEs, and predict options
version 16.0
clear all
set seed 202601

di as txt "=== Running test_ts_basic.do ==="

/* Simulate ARDL(2, 1, 2):
   y_t = 1.0 + 0.5*y_{t-1} + 0.1*y_{t-2} + 0.6*x1_t + 0.2*x1_{t-1} + 0.4*x2_t - 0.1*x2_{t-1} + 0.1*x2_{t-2} + e_t
   True phi = (0.5 + 0.1) - 1 = -0.4
   True theta_1 = (0.6 + 0.2) / 0.4 = 2.0
   True theta_2 = (0.4 - 0.1 + 0.1) / 0.4 = 1.0
*/
set obs 250
gen t = _n
tsset t

gen double x1 = rnormal(0, 1)
gen double x2 = rnormal(0, 1)
gen double e  = rnormal(0, 0.5)
gen double y  = 0
quietly replace y = 1.0 + 0.5*L.y + 0.1*L2.y + 0.6*x1 + 0.2*L.x1 + 0.4*x2 - 0.1*L.x2 + 0.1*L2.x2 + e in 3/250

/* 1. Standard OLS & HAC NW(4) with combined LR & SR effects */
ardlflex y x1 x2, lags(2) alags(1 2) vce(hac nw 4) combined
assert "`e(cmd)'" == "ardlflex"
assert "`e(model_type)'" == "ts"
assert "`e(vce)'" == "hac"
assert e(N) == 248
assert abs(e(phi) - (-0.4)) < 0.15
assert abs(e(theta)[1, 1] - 2.0) < 0.35
assert abs(e(theta)[1, 2] - 1.0) < 0.35
assert abs(e(lr_comb) - (e(theta)[1, 1] + e(theta)[1, 2])) < 1e-8
assert e(lr_comb_se) > 0 & e(sr_comb_se) > 0
assert e(spec_rad) < 1
assert e(bounds_F) > 10
assert e(halflife) > 0 & e(halflife) < 10

/* Verify estat combined (all 3 standards: Joint Wald, Net Sum, 1-SD & custom weights) */
estat combined x1 x2
assert abs(r(lr_comb) - e(lr_comb)) < 1e-8
assert abs(r(sr_comb) - e(sr_comb)) < 1e-8
assert r(wald_lr_chi2) > 20 & r(wald_sr_chi2) > 20
assert !missing(r(scaled_lr)) & !missing(r(scaled_sr))

estat combined x1 x2, weights(2 -1)
assert abs(r(scaled_lr) - (2 * e(theta)[1, 1] - 1 * e(theta)[1, 2])) < 1e-8

/* 2. Post-estimation predict: xb, residuals, lr_eq, cum_mult */
predict double yhat, xb
predict double res, residuals
predict double ect, lr_eq
predict double cm_x1, cum_mult horizon(30) var(x1)

/* Verify y == yhat + res on estimation sample */
gen double chk_diff = abs(y - (yhat + res)) if e(sample)
quietly summarize chk_diff
assert r(max) < 1e-10

/* Verify cumulative multiplier at h=30 converges to e(theta)[1,1] */
assert abs(cm_x1[31] - e(theta)[1, 1]) < 0.05

/* Verify ECT is non-missing on estimation sample */
quietly count if !missing(ect) & e(sample)
assert r(N) == e(N)

/* 3. Replay check */
ardlflex

di as result "PASSED: test_ts_basic.do"
