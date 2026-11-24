*! test_shrinkage.do -- Unit tests for Lag-Elasticity Elastic-Net Shrinkage & EBIC auto-tuning
version 16.0
clear all
set seed 202602

di as txt "=== Running test_shrinkage.do ==="

/* Sparse ARDL(6, 6) DGP: only L1.y, x1, x2 are truly active; higher lags are zero */
set obs 90
gen t = _n
tsset t

gen double x1 = rnormal(0, 1)
gen double x2 = rnormal(0, 1)
gen double e  = rnormal(0, 1.0)
gen double y  = 0
quietly replace y = 0.6*L.y + 1.0*x1 + 0.5*x2 + e in 2/90

/* Unpenalized high-lag model */
ardlflex y x1 x2, lags(6) alags(6) vce(robust)
tempname b_ols
matrix `b_ols' = e(b)
scalar norm_ols = abs(`b_ols'[1,3]) + abs(`b_ols'[1,4]) + abs(`b_ols'[1,5]) + abs(`b_ols'[1,6])

/* Penalized Elastic-Net model (penalize=0.25, alpha=0.5) */
ardlflex y x1 x2, lags(6) alags(6) penalize(0.25) alpha(0.5) vce(robust)
assert e(penalize) == 0.25
tempname b_pen
matrix `b_pen' = e(b)
scalar norm_pen = abs(`b_pen'[1,3]) + abs(`b_pen'[1,4]) + abs(`b_pen'[1,5]) + abs(`b_pen'[1,6])

/* Verify shrinkage strictly reduces noisy high-lag norm */
assert norm_pen < norm_ols

/* Automatic EBIC shrinkage selection */
ardlflex y x1 x2, lags(6) alags(6) autopen alpha(0.5)
assert e(penalize) >= 0

/* Pure ridge (alpha=0) and penall option */
ardlflex y x1 x2, lags(4) alags(4) penalize(0.1) alpha(0) penall
assert e(penalize) == 0.1

di as result "PASSED: test_shrinkage.do"
