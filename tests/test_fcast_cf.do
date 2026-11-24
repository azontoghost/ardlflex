*! test_fcast_cf.do -- Unit tests for Dynamic Forecasting (ardlflex_fcast) & Counterfactuals (ardlflex_cf)
version 16.0
clear all
set seed 202605

di as txt "=== Running test_fcast_cf.do ==="

/* Quarterly TS with known LR multiplier theta_1 = 2.0 and structural break at 2020q1 */
set obs 100
gen date = tq(2000q1) + _n - 1
format date %tq
tsset date

gen double x1 = 5 + 0.05 * _n + rnormal(0, 0.5)
gen double x2 = 2 + rnormal(0, 0.5)
gen byte brk_true = (date >= tq(2020q1))
gen double e  = rnormal(0, 0.3)
gen double y  = 10
quietly replace y = 1.0 + 0.5*L.y + 0.7*x1 + 0.3*L.x1 + 0.5*x2 - 4.0*brk_true + e in 2/100

ardlflex y x1 x2, lags(1) alags(1 0) breaks(2020q1)

/* 1. Dynamic forecasts: hold, drift, ar (analytic & bootstrap) */
ardlflex_fcast, steps(8) exog(hold) ci_method(analytic)
assert r(steps) == 8
tempname F1
matrix `F1' = r(forecast)
assert rowsof(`F1') == 8
/* Forecast intervals widen with horizon */
assert `F1'[8, 5] >= `F1'[1, 5]

ardlflex_fcast, steps(6) exog(drift) ci_method(bootstrap) reps(200) seed(42)
assert r(steps) == 6
assert "`r(ci_method)'" == "bootstrap"

ardlflex_fcast, steps(6) exog(ar) ci_method(analytic)
assert r(steps) == 6

/* 2. Scenario frame forecasting */
capture frame drop scen_f
frame create scen_f
frame scen_f {
    set obs 4
    gen date = tq(2025q1) + _n - 1
    format date %tq
    gen double x1 = 15
    gen double x2 = 4
}
ardlflex_fcast, steps(4) exog(frame(scen_f)) ci_method(analytic)
assert r(steps) == 4
frame drop scen_f

/* 3. Counterfactual Policy Shock: permanent +2 unit shock to x1 over 20 periods */
ardlflex_cf, shock(x1 = 2) horizon(20) reps(200) seed(101)
tempname CF1
matrix `CF1' = r(cf)
assert rowsof(`CF1') == 20
/* By h=20, effect should approach 2 * theta_1 (~ 4.0) */
assert abs(`CF1'[20, 6] - 2 * e(theta)[1, 1]) < 0.15

/* 4. Transitory percentage shock: +20% to x1 for 3 periods */
ardlflex_cf, shock(x1 = 20) pct duration(3) horizon(10) reps(100) seed(102)
tempname CF2
matrix `CF2' = r(cf)
/* Transitory shock effect should decay after duration=3 */
assert abs(`CF2'[10, 6]) < abs(`CF2'[3, 6])

/* 5. No-Break Historical Counterfactual: "what if 2020q1 break had NOT occurred?" */
ardlflex_cf, nobreak horizon(10) reps(200) seed(103)
tempname CF3
matrix `CF3' = r(cf)
/* Since true break was -4.0, removing it raises counterfactual y_cf above y_base */
assert `CF3'[1, 6] > 2.0
assert `CF3'[10, 6] > `CF3'[1, 6]

di as result "PASSED: test_fcast_cf.do"
