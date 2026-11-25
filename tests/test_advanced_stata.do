clear all
adopath ++ "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex"
mata: mata mlib index

use "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex/benchmarks/data/lutkepohl2.dta", clear
gen t = _n
tsset t

ardlflex_shocks ln_inc
ardlflex_causality ln_inc ln_consump, lags(2) dmax(1)
ardlflex ln_consump ln_inc ln_inv, lags(1) alags(1) vce(ols)
ardlflex_decompose
ardlflex_decouple, var(ln_inc) growth(1.0)
ardlflex_policy, var(ln_inc) shock(0.10) horizon(12)
ardlflex_endog, var(ln_inc)
ardlflex_rcp, rcp(rcp85) startyear(2025) steps(75)
di "STATA_ADVANCED_7_OK"
