*! test_nonlinear_qdecomp.do -- Unit tests for Multi-Threshold Quantile-Decomposed Nonlinear ARDL:
*! (1) qdecomp() quartiles/quintiles/custom qcuts(), (2) lagselect(aic|bic) individual lags,
*! (3) estat bounds (PSS/KS + bootstrap), (4) Joint & Pairwise LR/SR estat asymmetry + ratios,
*! (5) ardlflex_plot, type(regimes) publication figure, (6) Panel qdecomp()
version 16.0
clear all
set seed 202608

di as txt "=== Running test_nonlinear_qdecomp.do ==="

/* ----------------------------------------------------------------------------
   1. Time-Series: Quartile Decomposition, AIC/BIC Individual Lag Selection,
      PSS/KS + Bootstrap Bounds, Joint & Pairwise LR/SR Symmetry + Ratios, Plot
   ---------------------------------------------------------------------------- */
set obs 150
gen date = tq(1988q1) + _n - 1
format date %tq
tsset date

gen double x1 = rnormal(0, 1.2)
gen double x2 = rnormal(0, 1.0)
gen double dx1 = x1 - L.x1
/* Asymmetric DGP: large positive dx1 has stronger impact than negative dx1 */
gen double pos_big = sum(cond(dx1 > 0.5 & !missing(dx1), dx1, 0))
gen double neg_big = sum(cond(dx1 <= 0.5 & !missing(dx1), dx1, 0))
gen double y = 0
quietly replace y = 1.0 + 0.45*L.y + 1.20*pos_big + 0.35*neg_big + 0.40*x2 + rnormal(0, 0.35) in 2/150

/* 1a. Quartile decomposition (nq=4) + Automatic BIC individual lag selection per regime */
ardlflex y x1 x2, qdecomp(x1) nq(4) lagselect(bic) maxlags(3)
assert "`e(qdecomp)'" == "x1"
assert e(qdecomp_R) == 4
assert "`e(lagselect)'" == "bic"
confirm variable _ardl_x1_q1 _ardl_x1_q2 _ardl_x1_q3 _ardl_x1_q4

/* 1b. PSS/KS Response-Surface & Residual Bootstrap Cointegration Bounds Test */
estat bounds, reps(100) seed(77)
confirm matrix r(cv)
assert r(F_stat) > 0
assert !missing(r(t_stat))
assert !missing(r(boot_F_p)) & !missing(r(boot_t_p))

/* 1c. Joint & Pairwise Long-Run & Short-Run Wald Symmetry + Elasticity Ratios */
estat asymmetry
confirm matrix r(pairs_x1)
assert rowsof(r(pairs_x1)) == 6
assert !missing(r(lr_chi2_x1)) & !missing(r(sr_chi2_x1))

/* 1d. Publication Multi-Regime Cumulative Multiplier & LR Profile Figure */
ardlflex_plot, type(regimes) var(x1) horizon(12) export("tmp_fig_regimes.png, replace width(1400)")
capture erase "tmp_fig_regimes.png"

/* 1e. Custom cutpoints (qcuts) + AIC individual lag selection */
ardlflex y x1 x2, qdecomp(x1) qcuts(-0.5 0.5) lagselect(aic) maxlags(2)
assert e(qdecomp_R) == 3
confirm variable _ardl_x1_q1 _ardl_x1_q2 _ardl_x1_q3
estat asymmetry
assert rowsof(r(pairs_x1)) == 3

/* ----------------------------------------------------------------------------
   2. Panel: Quintile Decomposition (nq=5) with DFE + Symmetry & Bounds
   ---------------------------------------------------------------------------- */
clear
set obs 400
gen id = ceil(_n / 40)
bysort id: gen period = _n
xtset id period

gen double x1 = rnormal(0, 1)
gen double x2 = rnormal(0, 1)
gen double y  = 0
quietly {
    forvalues t = 2/40 {
        replace y = 0.5*y[_n-1] + 0.7*x1 + 0.3*x2 + rnormal(0, 0.3) if period == `t'
    }
}

ardlflex y x1 x2, qdecomp(x1) nq(5) lags(1) alags(0) dfe vce(cluster id)
assert e(qdecomp_R) == 5
estat asymmetry
assert rowsof(r(pairs_x1)) == 10
estat bounds
assert !missing(r(F_stat))

di as result "PASSED: test_nonlinear_qdecomp.do"
