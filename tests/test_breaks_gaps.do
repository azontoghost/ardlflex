*! test_breaks_gaps.do -- Unit tests for Structural Breaks, Auto Sup-Wald, Gap Modes & Asymmetry
version 16.0
clear all
set seed 202603

di as txt "=== Running test_breaks_gaps.do ==="

/* Quarterly time series 2000q1 .. 2024q4 (100 obs) with structural break at 2020q1 */
set obs 100
gen date = tq(2000q1) + _n - 1
format date %tq
tsset date

gen double x1 = rnormal(0, 1)
gen double x2 = rnormal(0, 1)
gen byte brk_true = (date >= tq(2020q1))
gen double e  = rnormal(0, 0.4)
gen double y  = 0
quietly replace y = 1.0 + 0.5*L.y + 0.8*x1 + 0.4*x2 + 5.0*brk_true + e in 2/100

/* 1. Explicit quarterly date literal break */
ardlflex y x1 x2, lags(1) alags(1) breaks(2020q1)
assert "`e(breaks)'" != ""
tempname b_brk
matrix `b_brk' = e(b)
local brk_col = colnumb(`b_brk', "brk_1")
assert abs(`b_brk'[1, `brk_col'] - 5.0) < 1.0

/* 2. Automatic Sup-Wald break detection */
ardlflex y x1 x2, lags(1) alags(1) breaks(auto)
assert e(supwald_F) > 15
local det_brk : word 1 of `e(breaks)'
assert abs(`det_brk' - tq(2020q1)) <= 2

/* 3. Break-by-slope interaction */
ardlflex y x1 x2, lags(1) alags(1) breaks(2020q1) breakslope
assert e(breakslope) == 1

/* 4. Gap-aware estimation: drop 2 interior quarters to create a time gap */
preserve
drop if date == tq(2010q2) | date == tq(2010q3)

ardlflex y x1 x2, lags(2) alags(1) gapmode(skip)
assert e(n_gaps) >= 1
local N_skip = e(N)

ardlflex y x1 x2, lags(2) alags(1) gapmode(regime)
assert e(n_gaps) >= 1
assert "`e(gapmode)'" == "regime"
restore

/* 5. Gapmode interpolate on a single missing observation */
preserve
replace x1 = . if date == tq(2012q2)
ardlflex y x1 x2, lags(1) alags(1) gapmode(interpolate)
assert "`e(gapmode)'" == "interpolate"
assert e(N) == 99
restore

/* 6. Asymmetric partial-sum pass-through */
ardlflex y x1 x2, lags(1) alags(1) asymmetric(x1)
assert "`e(asymmetric)'" == "x1"
confirm variable _ardl_x1_pos
confirm variable _ardl_x1_neg

di as result "PASSED: test_breaks_gaps.do"
