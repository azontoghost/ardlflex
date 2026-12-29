*! generate_gallery.do -- Renders 6 publication-quality Stata 17 MP PNG figures for ardlflex.el99link.com
version 16.0
clear all
set more off
adopath ++ ".."
mata: mata mlib index

capture mkdir "../assets"
capture mkdir "../assets/gallery"

/* ----------------------------------------------------------------------------
   Figures 1-4: Macro / Energy Time-Series with Structural Break (2020q1)
   ---------------------------------------------------------------------------- */
set seed 202610
set obs 110
gen date = tq(1998q1) + _n - 1
format date %tq
tsset date

gen double efficiency = rnormal(0, 1)
gen double clean_en   = rnormal(0, 1)
gen double fossil_en  = rnormal(0, 1)
gen byte   covid_brk  = (date >= tq(2020q1))
gen double energy_use = 12
quietly replace energy_use = 2.5 + 0.48*L.energy_use - 0.35*efficiency - 0.45*clean_en + 0.50*fossil_en - 3.2*covid_brk + rnormal(0, 0.28) in 2/110

ardlflex energy_use efficiency clean_en fossil_en, lags(1) alags(1) breaks(2020q1) vce(hac nw 4)

/* Fig 1: Conformal Fan-Chart Forecast */
ardlflex_plot, type(fcast) steps(8) exog(drift) ci_method(conformal) style(aer) ///
    title("Dynamic Conformal Fan-Chart Forecast (50% / 80% / 95%)") ///
    export("../assets/gallery/fig_fanchart.png, replace width(1800)")

/* Fig 2: Historical No-Break Counterfactual */
ardlflex_plot, type(cf) nobreak horizon(10) reps(300) style(aer) ///
    title("Historical No-Break Counterfactual: Removing the 2020q1 Shock") ///
    export("../assets/gallery/fig_counterfactual.png, replace width(1800)")

/* Fig 3: Energy Efficiency Rebound Effect */
ardlflex_plot, type(rebound) var(efficiency) bench(1.0) horizon(12) reps(300) style(nature) ///
    title("Dynamic Energy Efficiency Rebound Effect & Jevons Threshold") ///
    export("../assets/gallery/fig_rebound.png, replace width(1800)")

/* Fig 4: Clean vs. Fossil Marginal Displacement Ratio */
ardlflex_plot, type(displace) new(clean_en) old(fossil_en) horizon(12) reps(300) style(nature) ///
    title("Clean-to-Fossil Marginal Displacement Ratio (MDR)") ///
    export("../assets/gallery/fig_displace.png, replace width(1800)")

/* Fig 5: Multi-Threshold Quantile-Decomposed Nonlinear Regimes */
ardlflex energy_use clean_en fossil_en, qdecomp(clean_en) nq(4) lagselect(bic) maxlags(2)
ardlflex_plot, type(regimes) var(clean_en) horizon(12) style(aer) ///
    title("Quartile-Decomposed Nonlinear Pass-Through & Long-Run Profile") ///
    export("../assets/gallery/fig_regimes.png, replace width(1800)")

/* ----------------------------------------------------------------------------
   Figure 6: Dynamic Spatial Durbin Panel ARDL Spillover Decomposition
   ---------------------------------------------------------------------------- */
clear
set seed 202611
set obs 420
gen id = ceil(_n / 35)
bysort id: gen period = _n
xtset id period

mata:
    W = J(12, 12, 0)
    for (i = 1; i <= 12; i++) {
        W[i, (i == 1 ? 12 : i - 1)] = 0.5
        W[i, (i == 12 ? 1 : i + 1)] = 0.5
    }
    st_matrix("W_ring", W)
end

gen double mu_i = rnormal(0, 1) if period == 1
bysort id (period): replace mu_i = mu_i[1]
gen double x1 = rnormal(0, 1)
gen double x2 = rnormal(0, 1)
gen double u  = rnormal(0, 0.3)
gen double y  = 0
mata:
    W      = st_matrix("W_ring")
    I_m_rW = invsym(I(12) - 0.45 * W)
    Y_sim  = J(35, 12, 0)
    X1_m   = rowshape(st_data(., "x1"), 12)'
    X2_m   = rowshape(st_data(., "x2"), 12)'
    U_m    = rowshape(st_data(., "u"),  12)'
    MU_m   = rowshape(st_data(., "mu_i"), 12)'
    for (t = 1; t <= 35; t++) {
        y_prev = (t == 1 ? J(12, 1, 0) : Y_sim[t - 1, .]')
        rhs = 0.35 * y_prev + 0.8 * X1_m[t, .]' + 0.6 * (W * X1_m[t, .]') + 0.5 * X2_m[t, .]' + MU_m[t, .]' + U_m[t, .]'
        Y_sim[t, .] = (I_m_rW * rhs)'
    }
    st_store(., "y", colshape(Y_sim', 1))
end

ardlflex y x1 x2, lags(1) alags(0) dfe wmat(W_ring) spatial(sdm) vce(cluster id)
ardlflex_plot, type(spillover) var(x1) horizon(10) reps(200) style(aer) ///
    title("Spatial Durbin Panel ARDL: Direct vs. Indirect Spillovers") ///
    export("../assets/gallery/fig_spatial_spillover.png, replace width(1800)")

di as result "ALL 6 GALLERY FIGURES GENERATED SUCCESSFULLY!"
