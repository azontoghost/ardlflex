*! ardlflex_plot.ado -- Publication-Quality Graphics Suite for ardlflex
*! Plot types: multiplier | asymmetry | fcast | cf | tvp | fit | cusum | rebound | spillover | displace
*! Exports high-resolution PDF, PNG, EPS, or SVG directly for academic & policy publication
*! Version 1.1.0

program define ardlflex_plot
    version 16.0

    if "`e(cmd)'" != "ardlflex" {
        di as err "last estimates not found or not from {cmd:ardlflex}"
        exit 301
    }

    syntax , Type(string) [ ///
        Var(varname numeric) ///
        SPill(varname numeric) ///
        New(varname numeric) ///
        Old(varname numeric) ///
        Bench(real 1.0) ///
        Horizon(integer 16) ///
        Steps(integer 8) ///
        Origin(string) ///
        EXOG(string) ///
        CI_method(string) ///
        SHock(string) ///
        PCT ///
        DURation(integer 0) ///
        NOBReak ///
        Start(string) ///
        Reps(integer 300) ///
        Level(cilevel) ///
        Panel(string) ///
        Hist(integer 24) ///
        STyle(string) ///
        Title(string) ///
        SAVing(string) ///
        EXPort(string) ///
        Name(string) ///
        NODRaw ]

    local ptype = lower(strtrim("`type'"))
    if !inlist("`ptype'", "multiplier", "asymmetry", "fcast", "cf", "tvp", "fit") & ///
       !inlist("`ptype'", "cusum", "rebound", "spillover", "displace", "regimes") {
        di as err "option {cmd:type()} must be {cmd:multiplier}, {cmd:asymmetry}, {cmd:regimes}, {cmd:fcast}, {cmd:cf}, {cmd:tvp}, {cmd:fit}, {cmd:cusum}, {cmd:rebound}, {cmd:spillover}, or {cmd:displace}"
        exit 198
    }

    local depvar    "`e(depvar)'"
    local all_xvars "`e(all_xvars)'"
    local tvar      "`e(timevar)'"
    local panelvar  "`e(panelvar)'"
    local tsfmt     "`e(tsfmt)'"
    if "`tsfmt'" == "" local tsfmt "%9.0g"

    local gname_opt ""
    if "`name'" != "" local gname_opt "name(`name', replace)"
    local gnodraw_opt ""
    if "`nodraw'" != "" local gnodraw_opt "nodraw"
    local gsave_opt ""
    if `"`saving'"' != "" local gsave_opt `"saving(`saving')"'

    /* Publication theme presets (default | aer | nature | econometrica | bw) */
    if "`style'" == "" local style "default"
    local style = lower(strtrim("`style'"))
    if "`style'" == "bw" {
        local c_navy   `"20 20 20"'
        local c_crim   `"95 95 95"'
        local c_teal   `"60 60 60"'
        local c_amber  `"140 140 140"'
    }
    else if "`style'" == "nature" {
        local c_navy   `"0 114 178"'
        local c_crim   `"213 94 0"'
        local c_teal   `"0 158 115"'
        local c_amber  `"230 159 0"'
    }
    else if "`style'" == "aer" {
        local c_navy   `"17 42 70"'
        local c_crim   `"158 27 50"'
        local c_teal   `"44 107 116"'
        local c_amber  `"181 137 0"'
    }
    else if "`style'" == "econometrica" {
        local c_navy   `"31 41 55"'
        local c_crim   `"153 27 27"'
        local c_teal   `"30 64 175"'
        local c_amber  `"146 64 14"'
    }
    else {
        local c_navy   `"27 54 93"'
        local c_crim   `"180 35 24"'
        local c_teal   `"15 118 110"'
        local c_amber  `"217 119 6"'
    }
    local g_common `"graphregion(color(white) margin(medium)) plotregion(color(white) lcolor(gs12)) ylabel(, angle(horizontal) nogrid glcolor(gs14) labsize(small)) xlabel(, labsize(small))"'

    /* ========================================================================
       1. type(multiplier): Impulse & Cumulative Dynamic Multiplier Path
       ======================================================================== */
    if "`ptype'" == "multiplier" {
        if "`var'" == "" local var : word 1 of `all_xvars'
        local k_idx : list posof "`var'" in all_xvars
        if `k_idx' == 0 {
            di as err "variable `var' not found in model regressors"
            exit 111
        }
        local lr_val = e(theta)[1, `k_idx']
        if `"`title'"' == "" local title `"Dynamic Multiplier Path: `depvar' Response to `var'"'

        preserve
        clear
        local n_h = `horizon' + 1
        quietly set obs `n_h'
        quietly gen int h = _n - 1
        quietly gen double impulse = .
        quietly gen double cumulative = .
        mata: st_store(., ("impulse", "cumulative"), ardlflex_cum_mult(st_matrix("e(b)")', st_numscalar("e(lags)"), st_matrix("e(q_lags)"), `k_idx', `horizon'))

        twoway ///
            (bar impulse h, barwidth(0.55) fcolor("`c_teal'%35") lcolor("`c_teal'")) ///
            (connected cumulative h, lcolor("`c_navy'") mcolor("`c_navy'") msymbol(O) msize(small) lwidth(medthick)), ///
            yline(`lr_val', lcolor("`c_crim'") lpattern(dash) lwidth(medium)) ///
            yline(0, lcolor(gs10) lwidth(thin)) ///
            xtitle("Horizon (periods)", size(small)) ///
            ytitle("Response of `depvar'", size(small)) ///
            title(`"`title'"', size(medsmall) color(black)) ///
            subtitle("Dashed line: Long-run equilibrium multiplier = `: di %6.3f `lr_val''", size(vsmall) color(gs5)) ///
            legend(order(1 "Period Impulse" 2 "Cumulative Multiplier") rows(1) region(lcolor(none) fcolor(none)) size(small)) ///
            `g_common' `gname_opt' `gnodraw_opt' `gsave_opt'
        restore
    }

    /* ========================================================================
       2. type(asymmetry): Positive vs. Negative Pass-Through Curves
       ======================================================================== */
    else if "`ptype'" == "asymmetry" {
        if "`e(asymmetric)'" == "" {
            di as err "{cmd:type(asymmetry)} requires a model estimated with {cmd:asymmetric(varlist)}"
            exit 198
        }
        if "`var'" == "" local var : word 1 of `e(asymmetric)'
        local vp "_ardl_`var'_pos"
        local vn "_ardl_`var'_neg"
        local kp : list posof "`vp'" in all_xvars
        local kn : list posof "`vn'" in all_xvars
        if `kp' == 0 | `kn' == 0 {
            di as err "asymmetric partial sums for `var' not found in model"
            exit 111
        }
        if `"`title'"' == "" local title `"Asymmetric Dynamic Pass-Through: `depvar' to `var' (+ vs. -)"'

        preserve
        clear
        local n_h = `horizon' + 1
        quietly set obs `n_h'
        quietly gen int h = _n - 1
        quietly gen double imp_p = .
        quietly gen double cum_p = .
        quietly gen double imp_n = .
        quietly gen double cum_n = .
        mata: st_store(., ("imp_p", "cum_p"), ardlflex_cum_mult(st_matrix("e(b)")', st_numscalar("e(lags)"), st_matrix("e(q_lags)"), `kp', `horizon'))
        mata: st_store(., ("imp_n", "cum_n"), ardlflex_cum_mult(st_matrix("e(b)")', st_numscalar("e(lags)"), st_matrix("e(q_lags)"), `kn', `horizon'))

        twoway ///
            (rarea cum_p cum_n h, fcolor("`c_amber'%20") lwidth(none)) ///
            (connected cum_p h, lcolor("`c_navy'") mcolor("`c_navy'") msymbol(O) msize(small) lwidth(medthick)) ///
            (connected cum_n h, lcolor("`c_crim'") mcolor("`c_crim'") msymbol(T) msize(small) lwidth(medthick) lpattern(dash)), ///
            yline(0, lcolor(gs10) lwidth(thin)) ///
            xtitle("Horizon (periods)", size(small)) ///
            ytitle("Cumulative Multiplier", size(small)) ///
            title(`"`title'"', size(medsmall) color(black)) ///
            subtitle("Shaded band highlights asymmetric pass-through gap (positive vs. negative shock)", size(vsmall) color(gs5)) ///
            legend(order(2 "Positive Shock (+)" 3 "Negative Shock (-)" 1 "Asymmetry Gap") rows(1) region(lcolor(none) fcolor(none)) size(small)) ///
            `g_common' `gname_opt' `gnodraw_opt' `gsave_opt'
        restore
    }

    /* ========================================================================
       3. type(fcast): Publication Fan-Chart Forecast (50% / 80% / 95% Ribbons)
       ======================================================================== */
    else if "`ptype'" == "fcast" {
        if "`exog'" == ""      local exog "hold"
        if "`ci_method'" == "" local ci_method "analytic"
        local p_opt ""
        local pid_use = 1
        if "`panelvar'" != "" {
            if "`panel'" != "" {
                local pid_use = `panel'
            }
            else {
                quietly summarize `panelvar' if e(sample)
                local pid_use = r(min)
            }
            local p_opt "panel(`pid_use')"
        }
        local orig_opt ""
        if "`origin'" != "" local orig_opt "origin(`origin')"

        /* Run 95%, 80%, and 50% intervals */
        quietly ardlflex_fcast, steps(`steps') `orig_opt' exog(`exog') ci_method(`ci_method') reps(`reps') level(95) `p_opt'
        tempname F95 F80 F50
        matrix `F95' = r(forecast)
        quietly ardlflex_fcast, steps(`steps') `orig_opt' exog(`exog') ci_method(`ci_method') reps(`reps') level(80) `p_opt'
        matrix `F80' = r(forecast)
        quietly ardlflex_fcast, steps(`steps') `orig_opt' exog(`exog') ci_method(`ci_method') reps(`reps') level(50) `p_opt'
        matrix `F50' = r(forecast)

        if `"`title'"' == "" local title `"Dynamic Fan-Chart Forecast: `depvar' (`ci_method' intervals)"'

        preserve
        if "`panelvar'" != "" {
            quietly keep if `panelvar' == `pid_use'
        }
        sort `tvar'
        local n_orig = _N
        local keep_from = max(1, `n_orig' - `hist' + 1)
        quietly keep in `keep_from'/`n_orig'
        quietly keep `tvar' `depvar'
        quietly gen double yhat = .
        quietly gen double lo95 = .
        quietly gen double hi95 = .
        quietly gen double lo80 = .
        quietly gen double hi80 = .
        quietly gen double lo50 = .
        quietly gen double hi50 = .

        /* Anchor forecast fan at last historical observation */
        local n_h_obs = _N
        local last_y  = `depvar'[`n_h_obs']
        local last_t  = `tvar'[`n_h_obs']
        quietly replace yhat = `last_y' in `n_h_obs'
        quietly replace lo95 = `last_y' in `n_h_obs'
        quietly replace hi95 = `last_y' in `n_h_obs'
        quietly replace lo80 = `last_y' in `n_h_obs'
        quietly replace hi80 = `last_y' in `n_h_obs'
        quietly replace lo50 = `last_y' in `n_h_obs'
        quietly replace hi50 = `last_y' in `n_h_obs'

        local nf = rowsof(`F95')
        quietly set obs `=`n_h_obs' + `nf''
        forvalues r = 1/`nf' {
            local row = `n_h_obs' + `r'
            quietly replace `tvar' = `F95'[`r', 2] in `row'
            quietly replace yhat   = `F95'[`r', 4] in `row'
            quietly replace lo95   = `F95'[`r', 6] in `row'
            quietly replace hi95   = `F95'[`r', 7] in `row'
            quietly replace lo80   = `F80'[`r', 6] in `row'
            quietly replace hi80   = `F80'[`r', 7] in `row'
            quietly replace lo50   = `F50'[`r', 6] in `row'
            quietly replace hi50   = `F50'[`r', 7] in `row'
        }
        format `tvar' `tsfmt'

        twoway ///
            (rarea lo95 hi95 `tvar', fcolor("`c_navy'%15") lwidth(none)) ///
            (rarea lo80 hi80 `tvar', fcolor("`c_navy'%28") lwidth(none)) ///
            (rarea lo50 hi50 `tvar', fcolor("`c_navy'%45") lwidth(none)) ///
            (line `depvar' `tvar', lcolor(black) lwidth(medthick)) ///
            (line yhat `tvar', lcolor("`c_crim'") lwidth(medthick) lpattern(solid)), ///
            xline(`last_t', lcolor(gs9) lpattern(shortdash)) ///
            xtitle("`tvar'", size(small)) ///
            ytitle("`depvar'", size(small)) ///
            title(`"`title'"', size(medsmall) color(black)) ///
            subtitle("Exogenous rule: `exog' | Shaded bands: 50%, 80%, and 95% intervals", size(vsmall) color(gs5)) ///
            legend(order(4 "Actual" 5 "Forecast" 3 "50% CI" 2 "80% CI" 1 "95% CI") rows(1) region(lcolor(none) fcolor(none)) size(vsmall)) ///
            `g_common' `gname_opt' `gnodraw_opt' `gsave_opt'
        restore
    }

    /* ========================================================================
       4. type(cf): Two-Panel Publication Counterfactual Figure
       ======================================================================== */
    else if "`ptype'" == "cf" {
        local cf_opts "horizon(`horizon') reps(`reps') level(`level')"
        if "`shock'" != ""  local cf_opts `"`cf_opts' shock(`shock')"'
        if "`pct'" != ""    local cf_opts `"`cf_opts' pct"'
        if `duration' > 0   local cf_opts `"`cf_opts' duration(`duration')"'
        if "`nobreak'" != "" local cf_opts `"`cf_opts' nobreak"'
        if "`start'" != ""  local cf_opts `"`cf_opts' start(`start')"'
        if "`exog'" != ""   local cf_opts `"`cf_opts' exog(`exog')"'
        if "`panelvar'" != "" {
            if "`panel'" != "" {
                local cf_opts `"`cf_opts' panel(`panel')"'
            }
            else {
                quietly summarize `panelvar' if e(sample)
                local cf_opts `"`cf_opts' panel(`r(min)')"'
            }
        }

        quietly ardlflex_cf, `cf_opts'
        tempname CF
        matrix `CF' = r(cf)

        if `"`title'"' == "" local title `"Counterfactual Policy Simulation: `depvar'"'

        preserve
        clear
        local nr = rowsof(`CF')
        quietly set obs `nr'
        quietly gen double `tvar' = .
        quietly gen double y_base = .
        quietly gen double y_cf   = .
        quietly gen double effect = .
        quietly gen double eff_lo = .
        quietly gen double eff_hi = .
        forvalues r = 1/`nr' {
            quietly replace `tvar' = `CF'[`r', 2] in `r'
            quietly replace y_base = `CF'[`r', 4] in `r'
            quietly replace y_cf   = `CF'[`r', 5] in `r'
            quietly replace effect = `CF'[`r', 6] in `r'
            quietly replace eff_lo = `CF'[`r', 9] in `r'
            quietly replace eff_hi = `CF'[`r', 10] in `r'
        }
        format `tvar' `tsfmt'

        tempname g_top g_bot
        twoway ///
            (connected y_base `tvar', lcolor("`c_navy'") mcolor("`c_navy'") msymbol(O) msize(small) lwidth(medthick)) ///
            (connected y_cf `tvar', lcolor("`c_crim'") mcolor("`c_crim'") msymbol(D) msize(small) lwidth(medthick) lpattern(dash)), ///
            xtitle("") ytitle("Level of `depvar'", size(small)) ///
            title("A. Baseline vs. Counterfactual Trajectory", size(small) color(black) pos(11)) ///
            legend(order(1 "Baseline" 2 "Counterfactual") rows(1) region(lcolor(none) fcolor(none)) size(vsmall)) ///
            `g_common' name(`g_top', replace) nodraw

        twoway ///
            (rarea eff_lo eff_hi `tvar', fcolor("`c_teal'%25") lwidth(none)) ///
            (connected effect `tvar', lcolor("`c_teal'") mcolor("`c_teal'") msymbol(S) msize(small) lwidth(medthick)), ///
            yline(0, lcolor(gs8) lpattern(shortdash)) ///
            xtitle("`tvar'", size(small)) ytitle("Effect (CF - Base)", size(small)) ///
            title("B. Dynamic Counterfactual Treatment Effect (`level'% MC CI)", size(small) color(black) pos(11)) ///
            legend(off) ///
            `g_common' name(`g_bot', replace) nodraw

        graph combine `g_top' `g_bot', cols(1) ///
            title(`"`title'"', size(medsmall) color(black)) ///
            graphregion(color(white)) `gname_opt' `gnodraw_opt' `gsave_opt'
        graph drop `g_top' `g_bot'
        restore
    }

    /* ========================================================================
       5. type(tvp): Time-Varying Parameter Long-Run Elasticity Trajectory
       ======================================================================== */
    else if "`ptype'" == "tvp" {
        capture confirm matrix e(tvp_theta)
        if _rc != 0 {
            di as err "{cmd:type(tvp)} requires a model estimated with option {cmd:tvp}"
            exit 198
        }
        if "`var'" == "" local var : word 1 of `all_xvars'
        local k_idx : list posof "`var'" in all_xvars
        if `k_idx' == 0 {
            di as err "variable `var' not found in model regressors"
            exit 111
        }
        tempname TVP
        matrix `TVP' = e(tvp_theta)
        local lr_const = e(theta)[1, `k_idx']
        if `"`title'"' == "" local title `"Time-Varying Long-Run Elasticity: `depvar' w.r.t. `var'"'

        preserve
        clear
        local nr = rowsof(`TVP')
        quietly set obs `nr'
        quietly gen double `tvar' = .
        quietly gen double theta_t = .
        forvalues r = 1/`nr' {
            quietly replace `tvar'   = `TVP'[`r', 1] in `r'
            quietly replace theta_t  = `TVP'[`r', 2 + `k_idx'] in `r'
        }
        format `tvar' `tsfmt'

        twoway ///
            (line theta_t `tvar', lcolor("`c_navy'") lwidth(medthick)), ///
            yline(`lr_const', lcolor("`c_crim'") lpattern(dash) lwidth(medium)) ///
            xtitle("`tvar'", size(small)) ///
            ytitle("Long-Run Elasticity theta(t)", size(small)) ///
            title(`"`title'"', size(medsmall) color(black)) ///
            subtitle("Gaussian kernel (bw = `: di %5.3f e(tvp_bw)') | Dashed line: Constant-parameter LR = `: di %6.3f `lr_const''", size(vsmall) color(gs5)) ///
            `g_common' `gname_opt' `gnodraw_opt' `gsave_opt'
        restore
    }

    /* ========================================================================
       6. type(fit): Actual vs. Fitted & Long-Run Disequilibrium Diagnostic
       ======================================================================== */
    else if "`ptype'" == "fit" {
        tempvar yhat ect
        quietly predict double `yhat' if e(sample), xb
        quietly predict double `ect'  if e(sample), lr_eq

        local xline_brk ""
        if "`e(breaks)'" != "" {
            local xline_brk `"xline(`e(breaks)', lcolor("`c_amber'") lpattern(shortdash) lwidth(medium))"'
        }
        if `"`title'"' == "" local title `"Model Fit & Long-Run Disequilibrium Diagnostics: `depvar'"'

        preserve
        if "`panelvar'" != "" {
            if "`panel'" != "" {
                quietly keep if `panelvar' == `panel'
            }
            else {
                quietly summarize `panelvar' if e(sample)
                quietly keep if `panelvar' == r(min)
            }
        }
        quietly keep if e(sample)
        sort `tvar'

        tempname g_fit g_ect
        twoway ///
            (line `depvar' `tvar', lcolor(black) lwidth(medthick)) ///
            (line `yhat' `tvar', lcolor("`c_crim'") lwidth(medium) lpattern(dash)), ///
            `xline_brk' xtitle("") ytitle("`depvar'", size(small)) ///
            title("A. Actual vs. Fitted Values (R2 = `: di %5.3f e(r2)')", size(small) color(black) pos(11)) ///
            legend(order(1 "Actual" 2 "Fitted") rows(1) region(lcolor(none) fcolor(none)) size(vsmall)) ///
            `g_common' name(`g_fit', replace) nodraw

        twoway ///
            (line `ect' `tvar', lcolor("`c_teal'") lwidth(medium)), ///
            yline(0, lcolor(gs8) lpattern(shortdash)) `xline_brk' ///
            xtitle("`tvar'", size(small)) ytitle("ECT (y - theta*x)", size(small)) ///
            title("B. Long-Run Equilibrium Disequilibrium Term (ECT)", size(small) color(black) pos(11)) ///
            legend(off) ///
            `g_common' name(`g_ect', replace) nodraw

        graph combine `g_fit' `g_ect', cols(1) ///
            title(`"`title'"', size(medsmall) color(black)) ///
            graphregion(color(white)) `gname_opt' `gnodraw_opt' `gsave_opt'
        graph drop `g_fit' `g_ect'
        restore
    }

    /* ========================================================================
       7. type(cusum): Dual-Panel CUSUM & CUSUMSQ Stability Publication Figure
       ======================================================================== */
    else if "`ptype'" == "cusum" {
        quietly estat cusum
        tempname C
        matrix `C' = r(cusum_mat)
        if `"`title'"' == "" local title `"Parameter & Variance Stability Diagnostics (CUSUM / CUSUMSQ)"'

        preserve
        clear
        local nr = rowsof(`C')
        quietly set obs `nr'
        quietly gen double `tvar' = .
        quietly gen double cusum  = .
        quietly gen double lo5    = .
        quietly gen double hi5    = .
        quietly gen double csq    = .
        quietly gen double sq_lo  = .
        quietly gen double sq_hi  = .
        forvalues r = 1/`nr' {
            quietly replace `tvar' = `C'[`r', 1] in `r'
            quietly replace cusum  = `C'[`r', 2] in `r'
            quietly replace lo5    = `C'[`r', 3] in `r'
            quietly replace hi5    = `C'[`r', 4] in `r'
            quietly replace csq    = `C'[`r', 5] in `r'
            quietly replace sq_lo  = `C'[`r', 6] in `r'
            quietly replace sq_hi  = `C'[`r', 7] in `r'
        }
        format `tvar' `tsfmt'

        tempname g_c1 g_c2
        twoway ///
            (rarea lo5 hi5 `tvar', fcolor("`c_navy'%12") lwidth(none)) ///
            (line lo5 `tvar', lcolor("`c_crim'") lpattern(dash) lwidth(medium)) ///
            (line hi5 `tvar', lcolor("`c_crim'") lpattern(dash) lwidth(medium)) ///
            (line cusum `tvar', lcolor("`c_navy'") lwidth(medthick)), ///
            yline(0, lcolor(gs10) lwidth(thin)) ///
            xtitle("") ytitle("CUSUM", size(small)) ///
            title("A. Standardized CUSUM (5% Stability Band)", size(small) color(black) pos(11)) ///
            legend(off) `g_common' name(`g_c1', replace) nodraw

        twoway ///
            (rarea sq_lo sq_hi `tvar', fcolor("`c_teal'%12") lwidth(none)) ///
            (line sq_lo `tvar', lcolor("`c_crim'") lpattern(dash) lwidth(medium)) ///
            (line sq_hi `tvar', lcolor("`c_crim'") lpattern(dash) lwidth(medium)) ///
            (line csq `tvar', lcolor("`c_teal'") lwidth(medthick)), ///
            xtitle("`tvar'", size(small)) ytitle("CUSUMSQ", size(small)) ///
            title("B. CUSUM of Squares (Variance Stability)", size(small) color(black) pos(11)) ///
            legend(off) `g_common' name(`g_c2', replace) nodraw

        graph combine `g_c1' `g_c2', cols(1) ///
            title(`"`title'"', size(medsmall) color(black)) ///
            graphregion(color(white)) `gname_opt' `gnodraw_opt' `gsave_opt'
        graph drop `g_c1' `g_c2'
        restore
    }

    /* ========================================================================
       8. type(rebound): Dynamic Rebound Effect Trajectory with Regime Lines
       ======================================================================== */
    else if "`ptype'" == "rebound" {
        if "`var'" == "" local var : word 1 of `all_xvars'
        quietly ardlflex_rebound, var(`var') bench(`bench') horizon(`horizon') reps(`reps') level(`level')
        tempname RB
        matrix `RB' = r(rebound)
        if `"`title'"' == "" local title `"Dynamic Rebound Effect: `depvar' w.r.t. `var'"'

        preserve
        clear
        local nr = rowsof(`RB')
        quietly set obs `nr'
        quietly gen int    h      = .
        quietly gen double reb    = .
        quietly gen double reb_lo = .
        quietly gen double reb_hi = .
        forvalues r = 1/`nr' {
            quietly replace h      = `RB'[`r', 1] in `r'
            quietly replace reb    = `RB'[`r', 3] * 100 in `r'
            quietly replace reb_lo = `RB'[`r', 4] * 100 in `r'
            quietly replace reb_hi = `RB'[`r', 5] * 100 in `r'
        }

        twoway ///
            (rarea reb_lo reb_hi h, fcolor("`c_navy'%20") lwidth(none)) ///
            (connected reb h, lcolor("`c_navy'") mcolor("`c_navy'") msymbol(O) msize(small) lwidth(medthick)), ///
            yline(0, lcolor("`c_teal'") lpattern(shortdash) lwidth(medium)) ///
            yline(100, lcolor("`c_crim'") lpattern(dash) lwidth(medium)) ///
            xtitle("Horizon (periods)", size(small)) ///
            ytitle("Rebound Effect (%)", size(small)) ///
            title(`"`title'"', size(medsmall) color(black)) ///
            subtitle("0% = Super-Conservation threshold | 100% = Backfire / Jevons Paradox threshold", size(vsmall) color(gs5)) ///
            legend(order(2 "Rebound (%)" 1 "`level'% MC CI") rows(1) region(lcolor(none) fcolor(none)) size(small)) ///
            `g_common' `gname_opt' `gnodraw_opt' `gsave_opt'
        restore
    }

    /* ========================================================================
       9. type(spillover): Direct vs. Indirect Cross-Unit Spillover Chart
       ======================================================================== */
    else if "`ptype'" == "spillover" {
        if "`var'" == "" local var : word 1 of `all_xvars'
        local sp_opt ""
        if "`spill'" != "" local sp_opt "spill(`spill')"
        quietly ardlflex_spillover, var(`var') `sp_opt' horizon(`horizon') reps(`reps') level(`level')
        tempname SP
        matrix `SP' = r(spillover)
        if `"`title'"' == "" local title `"Direct vs. Indirect Spillover Decomposition: `var'"'

        preserve
        clear
        local nr = rowsof(`SP')
        quietly set obs `nr'
        quietly gen int    h   = .
        quietly gen double dir = .
        quietly gen double ind = .
        quietly gen double tot = .
        forvalues r = 1/`nr' {
            quietly replace h   = `SP'[`r', 1] in `r'
            quietly replace dir = `SP'[`r', 2] in `r'
            quietly replace ind = `SP'[`r', 3] in `r'
            quietly replace tot = `SP'[`r', 4] in `r'
        }

        twoway ///
            (bar dir h, barwidth(0.45) fcolor("`c_navy'%45") lcolor("`c_navy'")) ///
            (bar ind h, barwidth(0.45) fcolor("`c_amber'%50") lcolor("`c_amber'")) ///
            (connected tot h, lcolor("`c_crim'") mcolor("`c_crim'") msymbol(D) msize(small) lwidth(medthick)), ///
            yline(0, lcolor(gs10) lwidth(thin)) ///
            xtitle("Horizon (periods)", size(small)) ///
            ytitle("Cumulative Effect on `depvar'", size(small)) ///
            title(`"`title'"', size(medsmall) color(black)) ///
            legend(order(1 "Direct (Own-Unit)" 2 "Indirect (Spillover)" 3 "Total Effect") rows(1) region(lcolor(none) fcolor(none)) size(small)) ///
            `g_common' `gname_opt' `gnodraw_opt' `gsave_opt'
        restore
    }

    /* ========================================================================
       10. type(displace): Marginal Displacement Ratio (MDR) Trajectory
       ======================================================================== */
    else if "`ptype'" == "displace" {
        if "`new'" == "" | "`old'" == "" {
            di as err "{cmd:type(displace)} requires options {cmd:new(varname)} and {cmd:old(varname)}"
            exit 198
        }
        quietly ardlflex_displace, new(`new') old(`old') horizon(`horizon') reps(`reps') level(`level')
        tempname DP
        matrix `DP' = r(displace)
        if `"`title'"' == "" local title `"Replacement & Displacement Path: `new' -> `old'"'

        preserve
        clear
        local nr = rowsof(`DP')
        quietly set obs `nr'
        quietly gen int    h      = .
        quietly gen double mdr    = .
        quietly gen double mdr_lo = .
        quietly gen double mdr_hi = .
        forvalues r = 1/`nr' {
            quietly replace h      = `DP'[`r', 1] in `r'
            quietly replace mdr    = `DP'[`r', 4] in `r'
            quietly replace mdr_lo = `DP'[`r', 6] in `r'
            quietly replace mdr_hi = `DP'[`r', 7] in `r'
        }

        twoway ///
            (rarea mdr_lo mdr_hi h, fcolor("`c_teal'%20") lwidth(none)) ///
            (connected mdr h, lcolor("`c_teal'") mcolor("`c_teal'") msymbol(O) msize(small) lwidth(medthick)), ///
            yline(0, lcolor("`c_amber'") lpattern(shortdash) lwidth(medium)) ///
            yline(1, lcolor("`c_crim'") lpattern(dash) lwidth(medium)) ///
            xtitle("Horizon (periods)", size(small)) ///
            ytitle("Marginal Displacement Ratio (MDR)", size(small)) ///
            title(`"`title'"', size(medsmall) color(black)) ///
            subtitle("MDR < 0: Crowding-In | 0 < MDR < 1: Partial Displacement | MDR = 1: Full Replacement | MDR > 1: Crowding-Out", size(vsmall) color(gs5)) ///
            legend(order(2 "MDR (-M_new / M_old)" 1 "`level'% MC CI") rows(1) region(lcolor(none) fcolor(none)) size(small)) ///
            `g_common' `gname_opt' `gnodraw_opt' `gsave_opt'
        restore
    }

    /* ========================================================================
       11. type(regimes): Two-Panel Multi-Threshold Quantile Regime Figure
           Panel A: Overlaid Cumulative Dynamic Multipliers across Regimes Q1..QR
           Panel B: Long-Run Elasticity Profile with 95% Delta-Method CI Bars
       ======================================================================== */
    else if "`ptype'" == "regimes" {
        if "`e(qdecomp)'" == "" {
            di as err "{cmd:type(regimes)} requires a model estimated with {cmd:qdecomp(varlist)}"
            exit 198
        }
        if "`var'" == "" local var : word 1 of `e(qdecomp)'
        local R = e(qdecomp_R)
        local zc = invnormal(1 - (1 - `level'/100)/2)
        if `"`title'"' == "" local title `"Quantile-Regime Nonlinear Pass-Through: `depvar' to `var' (`R' Regimes)"'

        /* Verify regime indices */
        local k_list ""
        forvalues r = 1/`R' {
            local vr "_ardl_`var'_q`r'"
            local ki : list posof "`vr'" in all_xvars
            if `ki' == 0 {
                di as err "quantile regime variable `vr' not found in model"
                exit 111
            }
            local k_list "`k_list' `ki'"
        }

        /* Palette cycling up to 10 regimes */
        local pal1 `""27 54 93""'
        local pal2 `""15 118 110""'
        local pal3 `""217 119 6""'
        local pal4 `""180 35 24""'
        local pal5 `""109 40 217""'
        local pal6 `""3 105 161""'
        local pal7 `""190 24 93""'
        local pal8 `""77 124 15""'
        local pal9 `""120 53 15""'
        local pal10 `""55 65 81""'

        preserve
        clear
        local n_h = `horizon' + 1
        quietly set obs `=max(`n_h', `R')'
        quietly gen int h = _n - 1 if _n <= `n_h'

        local plot_lines ""
        local leg_order  ""
        forvalues r = 1/`R' {
            local ki : word `r' of `k_list'
            quietly gen double imp_`r' = .
            quietly gen double cum_`r' = .
            mata: st_store((1::`n_h'), ("imp_`r'", "cum_`r'"), ardlflex_cum_mult(st_matrix("e(b)")', st_numscalar("e(lags)"), st_matrix("e(q_lags)"), `ki', `horizon'))
            local pidx = mod(`r' - 1, 10) + 1
            local col_r `pal`pidx''
            local plot_lines `"`plot_lines' (connected cum_`r' h if _n <= `n_h', lcolor(`col_r') mcolor(`col_r') msize(vsmall) lwidth(medthick))"'
            local leg_order  `"`leg_order' `r' "Q`r'""'
        }

        /* Panel B data: LR elasticity + 95% CI per regime */
        quietly gen int    reg_id = _n if _n <= `R'
        quietly gen double lr_est = .
        quietly gen double lr_lo  = .
        quietly gen double lr_hi  = .
        forvalues r = 1/`R' {
            local ki : word `r' of `k_list'
            local c  = e(theta)[1, `ki']
            local s  = e(theta_se)[1, `ki']
            quietly replace lr_est = `c' in `r'
            quietly replace lr_lo  = `c' - `zc' * `s' in `r'
            quietly replace lr_hi  = `c' + `zc' * `s' in `r'
        }

        tempname g_reg1 g_reg2
        twoway `plot_lines', ///
            yline(0, lcolor(gs10) lwidth(thin)) ///
            xtitle("Horizon (periods)", size(small)) ytitle("Cumulative Multiplier", size(small)) ///
            title("A. Dynamic Cumulative Multipliers by Quantile Regime", size(small) color(black) pos(11)) ///
            legend(order(`leg_order') rows(1) region(lcolor(none) fcolor(none)) size(vsmall)) ///
            `g_common' name(`g_reg1', replace) nodraw

        twoway ///
            (bar lr_est reg_id if _n <= `R', barwidth(0.55) fcolor("`c_navy'%45") lcolor("`c_navy'")) ///
            (rcap lr_lo lr_hi reg_id if _n <= `R', lcolor("`c_crim'") lwidth(medium)), ///
            yline(0, lcolor(gs8) lpattern(shortdash)) ///
            xlabel(1(1)`R', labsize(small)) ///
            xtitle("Quantile Regime (Q1 = Lowest ... Q`R' = Highest)", size(small)) ///
            ytitle("Long-Run Elasticity (theta)", size(small)) ///
            title("B. Long-Run Equilibrium Elasticity Profile (`level'% Delta-Method CI)", size(small) color(black) pos(11)) ///
            legend(off) `g_common' name(`g_reg2', replace) nodraw

        graph combine `g_reg1' `g_reg2', cols(1) ///
            title(`"`title'"', size(medsmall) color(black)) ///
            graphregion(color(white)) `gname_opt' `gnodraw_opt' `gsave_opt'
        graph drop `g_reg1' `g_reg2'
        restore
    }

    /* Optional high-resolution export to PDF / PNG / EPS / SVG */
    if `"`export'"' != "" {
        graph export `export'
        di as txt "(publication figure exported via {cmd:graph export `export'})"
    }
end
