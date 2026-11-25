clear all
adopath ++ "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex"
mata: mata mlib index

* Benchmark 1: Lutkepohl (2005)
use "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex/benchmarks/data/lutkepohl2.dta", clear
gen t = _n
tsset t
ardlflex ln_consump ln_inc ln_inv, lags(1) alags(1) vce(ols)
di "STATA_B1: N=" e(N) " R2=" %6.4f e(r2) " phi=" %7.4f e(phi) " F=" %6.2f e(bounds_F)
matrix list e(theta)

* Benchmark 2: Grunfeld (1958)
use "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex/benchmarks/data/grunfeld.dta", clear
xtset company year
ardlflex invest mvalue kstock, lags(1) alags(0) dfe vce(cluster company)
di "STATA_B2: N=" e(N) " R2=" %6.4f e(r2) " phi=" %7.4f e(phi)
matrix list e(theta)
