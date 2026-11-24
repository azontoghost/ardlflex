*! test_novel_modules.do -- Unit tests for all 7 novel modules:
*! Unit Roots (ADF/ZA/ENET/CIPS), CUSUM/CUSUMSQ, 4-Test CD Battery, Verify & DM,
*! Rebound, Spillover, Displacement & their 4 Publication Plots
version 16.0
clear all
set seed 202607

di as txt "=== Running test_novel_modules.do ==="

/* ----------------------------------------------------------------------------
   1. Time-Series: Unit Roots, Verify, CUSUM, DM, Rebound & Displacement
   ---------------------------------------------------------------------------- */
set obs 120
gen date = tq(1995q1) + _n - 1
format date %tq
tsset date

/* Stationary x_eff (efficiency), x_old (fossil), x_new (clean) */
gen double x_eff = rnormal(0, 1)
gen double x_old = rnormal(0, 1)
gen double x_new = rnormal(0, 1)
gen double y     = 0
/* True LR:
   phi = -0.5
   theta_eff = -0.35 / 0.5 = -0.70  => Rebound = 1 + (-0.70)/1.0 = 0.30 (30% Partial Rebound!)
   theta_old = +0.50 / 0.5 = +1.00
   theta_new = -0.45 / 0.5 = -0.90  => MDR = -(-0.90)/(+1.00) = 0.90 (~Full Replacement!)
*/
quietly replace y = 1.0 + 0.5*L.y - 0.35*x_eff + 0.50*x_old - 0.45*x_new + rnormal(0, 0.25) in 2/120

/* 1a. Novel Time-Series Unit Root Suite (Gap-Safe ADF + ZA Break + Shrinkage ENET-ADF) */
ardlflex_uroot y x_eff x_old x_new, lags(2)
assert r(i2_detected) == 0
confirm matrix r(results)

ardlflex_uroot y x_eff, lags(3) enet trend
assert r(i2_detected) == 0

/* 1b. Estimate & Run Verification Battery + CUSUM + Diebold-Mariano */
ardlflex y x_eff x_old x_new, lags(1) alags(0)

estat verify
assert !missing(r(ar1_p)) & !missing(r(arch_p)) & !missing(r(jb_p)) & !missing(r(reset_p))

estat cusum
confirm matrix r(cusum_mat)
assert r(cusum_stable) == 1

estat dm, origin(2022q4) steps(6) exog(hold)
assert !missing(r(dm_stat))

/* 1c. Novel Rebound Effect Estimator (expected ~ 0.30 partial rebound) */
ardlflex_rebound, var(x_eff) bench(1.0) horizon(10) reps(100) seed(11)
confirm matrix r(rebound)
assert abs(r(lr_rebound) - 0.30) < 0.25

/* 1d. Novel Replacement / Displacement Estimator (expected MDR ~ 0.90) */
ardlflex_displace, new(x_new) old(x_old) horizon(10) reps(100) seed(12)
confirm matrix r(displace)
assert abs(r(lr_mdr) - 0.90) < 0.30

/* 1e. Publication Plots for CUSUM, Rebound & Displace */
ardlflex_plot, type(cusum) export("tmp_fig_cusum.png, replace width(1200)")
ardlflex_plot, type(rebound) var(x_eff) bench(1.0) horizon(10) reps(50) export("tmp_fig_rebound.png, replace width(1200)")
ardlflex_plot, type(displace) new(x_new) old(x_old) horizon(10) reps(50) export("tmp_fig_displace.png, replace width(1200)")
capture erase "tmp_fig_cusum.png"
capture erase "tmp_fig_rebound.png"
capture erase "tmp_fig_displace.png"

/* ----------------------------------------------------------------------------
   2. Panel: Pesaran CIPS Unit Root, 4-Test CD Battery, Panel CUSUM & Spillover
   ---------------------------------------------------------------------------- */
clear
set obs 450
gen id     = ceil(_n / 30)
bysort id: gen period = _n
xtset id period

gen double f_t  = rnormal(0, 0.6) if id == 1
bysort period (id): replace f_t = f_t[1]
gen double x1   = rnormal(0, 1) + 0.5 * f_t
gen double x2   = rnormal(0, 1)
gen double y    = 0
quietly {
    forvalues t = 2/30 {
        replace y = 0.45*y[_n-1] + 0.6*x1 + 0.4*f_t + 0.3*x2 + rnormal(0, 0.3) if period == `t'
    }
}

/* 2a. Second-Generation Panel CIPS Unit Root */
ardlflex_uroot y x1 x2, lags(1)
assert r(i2_detected) == 0

/* 2b. Panel CS-ARDL + 4-Test CD Battery + Panel CUSUM + Direct/Indirect Spillover */
ardlflex y x1 x2, lags(1) alags(0) dfe csa

estat cd
assert !missing(r(cd_stat)) & !missing(r(cd_lm)) & !missing(r(cd_wp)) & !missing(r(cd_alpha))
assert r(cd_alpha) >= 0 & r(cd_alpha) <= 1

estat cusum
confirm matrix r(cusum_mat)

ardlflex_spillover, var(x1) horizon(10) reps(100) seed(13)
confirm matrix r(spillover)
assert !missing(r(lr_direct)) & !missing(r(lr_indirect)) & !missing(r(lr_total))

ardlflex_plot, type(spillover) var(x1) horizon(10) reps(50) export("tmp_fig_spillover.png, replace width(1200)")
capture erase "tmp_fig_spillover.png"

di as result "PASSED: test_novel_modules.do"
