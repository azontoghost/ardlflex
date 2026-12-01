*! certify_presubmission.do -- Official SSC / SJ / JSS Pre-Submission Certification
*! Verifies: eclass returns, IC, bounds, predict/estat/lincom/nlcom/test/estimates,
*!           tsset/xtset, unbalanced panels, internal gaps, if/in, set varabbrev off,
*!           collinearity edge case, and exports 15-digit estimates for 1e-8 parity check.

clear all
set more off
set type double
set varabbrev off
adopath ++ "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex"
mata: mata mlib index

di as txt "=== [1] ECLASS RETURNS & POST-ESTIMATION COMPATIBILITY (set varabbrev off) ==="
import delimited "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex/benchmarks/data/lutkepohl2.csv", clear
recast double ln_consump ln_inc ln_inv
drop if missing(ln_consump, ln_inc, ln_inv)
gen t = _n
tsset t

ardlflex ln_consump ln_inc ln_inv, lags(1) alags(1) vce(ols)

* Check required e() macros, scalars, matrices, and e(sample)
assert "`e(cmd)'" == "ardlflex"
assert "`e(properties)'" == "b V"
assert "`e(cmdline)'" != ""
assert "`e(depvar)'" == "ln_consump"
assert "`e(predict)'" == "ardlflex_p"
assert "`e(estat_cmd)'" == "ardlflex_estat"
confirm matrix e(b)
confirm matrix e(V)
confirm matrix e(theta)
confirm matrix e(theta_se)
confirm matrix e(sr)
assert !missing(e(N), e(k), e(df_m), e(df_r), e(ll), e(aic), e(bic), e(r2), e(r2_a), e(rmse))
assert !missing(e(phi), e(phi_se), e(bounds_F), e(halflife))
qui count if e(sample)
assert r(N) == e(N)

* Replay mode
ardlflex

* Post-estimation: predict, estat, lincom, nlcom, test, estimates store/table
predict double yhat, xb
predict double uhat, residuals
predict double lreq, lr_eq
qui count if !missing(yhat)
assert r(N) == e(N)

estat bounds
estat verify
estat combined ln_inc ln_inv
lincom ln_inc + L1.ln_inc
assert !missing(r(estimate), r(se))
nlcom (lr_inc: -(_b[ln_inc] + _b[L1.ln_inc]) / (_b[L1.ln_consump] - 1))
assert abs(r(b)[1,1] - e(theta)[1,1]) < 1e-10
test ln_inc L1.ln_inc
assert !missing(r(chi2), r(p)) | !missing(r(F), r(p))

estimates store M_BASE
estimates table M_BASE, stats(N r2 r2_a ll aic bic)

* Export 15-digit precision numbers for 1e-8 cross-language parity check
tempname fh
file open `fh' using "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex/benchmarks/cert_stata.csv", write replace
file write `fh' "key,value" _n
matrix _bs = e(b)
matrix _Vs = e(V)
matrix _ths = e(theta)
matrix _thses = e(theta_se)
local nb = colsof(_bs)
forvalues j = 1/`nb' {
    file write `fh' "b_`j'," %20.12f (_bs[1,`j']) _n
    file write `fh' "se_`j'," %20.12f (sqrt(_Vs[`j',`j'])) _n
}
file write `fh' "phi," %20.12f (e(phi)) _n
file write `fh' "phi_se," %20.12f (e(phi_se)) _n
file write `fh' "theta_1," %20.12f (_ths[1,1]) _n
file write `fh' "theta_se_1," %20.12f (_thses[1,1]) _n
file write `fh' "theta_2," %20.12f (_ths[1,2]) _n
file write `fh' "theta_se_2," %20.12f (_thses[1,2]) _n
file write `fh' "bounds_F," %20.12f (e(bounds_F)) _n
file write `fh' "r2," %20.12f (e(r2)) _n
file write `fh' "rmse," %20.12f (e(rmse)) _n

* 6-step dynamic forecast (hold, analytic) -- cols: [panel, time, horizon, yhat, se, lo, hi]
ardlflex_fcast, steps(6) exog(hold) ci_method(analytic)
matrix _fc = r(forecast)
forvalues h = 1/6 {
    file write `fh' "fc_yhat_`h'," %20.12f (_fc[`h', 4]) _n
    file write `fh' "fc_se_`h'," %20.12f (_fc[`h', 5]) _n
}
file close `fh'
di as res "PASS [1]: eclass, IC, predict, estat, lincom, nlcom, test, estimates table, replay"

di as txt "=== [2] GUARDRAILS: if/in SUBSETTING, INTERNAL GAPS & COLLINEARITY ==="
* if/in subsetting
ardlflex ln_consump ln_inc ln_inv if t > 10 in 1/80, lags(1) alags(1)
assert e(N) < 70 & e(N) > 50

* Internal missing gap test
preserve
drop in 40/41
ardlflex ln_consump ln_inc ln_inv, lags(1) alags(1) gapmode(skip)
assert e(n_gaps) >= 1
restore

* Perfect collinearity edge case (must not crash; pinv handles cleanly)
preserve
gen double x_collinear = 2 * ln_inc
ardlflex ln_consump ln_inc x_collinear ln_inv, lags(1) alags(0)
assert !missing(e(r2), e(rmse))
restore
di as res "PASS [2]: if/in subsetting, internal gaps, collinearity guardrail"

di as txt "=== [3] PANEL GUARDRAILS: xtset & UNBALANCED PANEL WITH GAPS ==="
use "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex/benchmarks/data/abdata.dta", clear
xtset id year
ardlflex n w k ys if year >= 1977, lags(1) alags(0) dfe vce(cluster id)
assert e(N) > 500 & e(N_g) == 140
assert !missing(e(ll), e(aic), e(bic), e(phi))
predict double n_hat if e(sample), xb
qui count if !missing(n_hat)
assert r(N) == e(N)
di as res "PASS [3]: xtset unbalanced panel, if subsetting, cluster VCE, varabbrev off"

di as res "ALL_STATA_PRESUBMISSION_CHECKS_PASSED"
