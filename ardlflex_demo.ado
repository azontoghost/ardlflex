*! ardlflex_demo.ado -- 5-Second Interactive End-to-End Showcase for ardlflex
*! Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana) <asumadusarkodiesamuel@yahoo.com>
*! Version 1.0.0

program define ardlflex_demo
    version 16.0
    syntax [, NOPlot]

    di as txt "{hline 78}"
    di as result "  ardlflex Interactive Showcase (Time-Series Nonlinear + Forecast + Counterfactual)"
    di as txt "  Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)"
    di as txt "{hline 78}"

    preserve
    clear
    set seed 2026
    set obs 100
    gen date = tq(2000q1) + _n - 1
    format date %tq
    tsset date

    gen double efficiency = rnormal(0, 1)
    gen double clean_en   = rnormal(0, 1)
    gen double fossil_en  = rnormal(0, 1)
    gen byte   covid_brk  = (date >= tq(2020q1))
    gen double energy_use = 10
    quietly replace energy_use = 2.0 + 0.45*L.energy_use - 0.35*efficiency - 0.45*clean_en + 0.50*fossil_en - 3.0*covid_brk + rnormal(0, 0.3) in 2/100

    di as txt _n ">>> Step 1: Gap-Safe & Break-Aware Unit Root Pre-Test"
    ardlflex_uroot energy_use efficiency clean_en fossil_en, lags(2)

    di as txt _n ">>> Step 2: Estimate Break-Aware ARDL with Combined LR/SR Effects"
    ardlflex energy_use efficiency clean_en fossil_en, lags(1) alags(1) breaks(2020q1) vce(hac nw 4) combined

    di as txt _n ">>> Step 3: PSS/KS Cointegration Bounds & Verification Diagnostics"
    estat bounds
    estat verify
    estat combined clean_en fossil_en

    di as txt _n ">>> Step 4: Rebound Effect, Displacement Ratio & No-Break Counterfactual"
    ardlflex_rebound, var(efficiency) bench(1.0) horizon(8) reps(100)
    ardlflex_displace, new(clean_en) old(fossil_en) horizon(8) reps(100)
    ardlflex_cf, nobreak horizon(8) reps(100)

    di as txt _n ">>> Step 5: Distribution-Free Conformal Multi-Step Forecast"
    ardlflex_fcast, steps(6) exog(drift) ci_method(conformal)

    if "`noplot'" == "" {
        ardlflex_plot, type(fcast) steps(6) exog(drift) ci_method(conformal)
    }

    restore
    di as result _n "ardlflex_demo completed successfully! Try {cmd:db ardlflex} or {cmd:help ardlflex}."
end
