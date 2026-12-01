*! ardlflex.ado -- Novel Unified Time-Series & Panel ARDL Estimator
*! Features: Lag-Elasticity Shrinkage, Break/Gap-Aware Engine, PMG/DFE/CS-ARDL, Asymmetric Pass-Through
*! Version 1.0.0

program define ardlflex, eclass sortpreserve
    version 16.0

    /* Replay mode if called without arguments */
    if replay() {
        if "`e(cmd)'" != "ardlflex" {
            error 301
        }
        _ardlflex_display `0'
        exit
    }

    local cmdline `"ardlflex `0'"'

    syntax varlist(numeric min=1) [if] [in] [, ///
        Lags(numlist integer >=1 max=1) ///
        ALags(numlist integer >=0) ///
        PENalize(real 0) ///
        ALPHa(real 0.5) ///
        AUTOPen ///
        penall ///
        BReaks(string) ///
        breakslope ///
        GAPmode(string) ///
        PMG ///
        DFE ///
        CSA ///
        WMat(name) ///
        SPatial(string) ///
        ENDOG(varlist numeric) ///
        IV(varlist numeric) ///
        IVLags(numlist integer >=1) ///
        endog_ldv ///
        IVMethod(string) ///
        Quantile(real -1) ///
        TVP ///
        BW(real 0) ///
        AICAvg ///
        ASYMmetric(varlist numeric) ///
        QDecomp(varlist numeric) ///
        NQ(integer 4) ///
        QCuts(numlist ascending) ///
        LAGSelect(string) ///
        MAXLags(integer 4) ///
        COMbined ///
        VCE(string) ///
        Level(cilevel) ///
        noHEADER ]

    /* ------------------------------------------------------------------------
       1. Ensure Mata engine is loaded
       ------------------------------------------------------------------------ */
    capture mata: mata which ardlflex_fit()
    if _rc != 0 {
        capture findfile ardlflex_mata.mata
        if _rc == 0 {
            quietly do "`r(fn)'"
        }
        else {
            di as err "ardlflex_mata.mata not found on adopath. Please ensure the ardlflex package is installed."
            exit 198
        }
    }

    /* ------------------------------------------------------------------------
       2. Detect tsset / xtset structure
       ------------------------------------------------------------------------ */
    quietly capture tsset
    if _rc != 0 {
        di as err "time variable not set; use {cmd:tsset} or {cmd:xtset} before {cmd:ardlflex}"
        exit 111
    }
    local timevar  "`r(timevar)'"
    local panelvar "`r(panelvar)'"
    local tdelta   = cond("`r(tdelta)'" != "", `r(tdelta)', 1)
    local tsfmt    "`r(tsfmt)'"
    local is_panel = ("`panelvar'" != "")

    /* Determine model_type */
    if "`pmg'" != "" & "`dfe'" != "" {
        di as err "options {cmd:pmg} and {cmd:dfe} may not be combined"
        exit 198
    }
    if !`is_panel' {
        if "`pmg'" != "" | "`dfe'" != "" | "`csa'" != "" | "`wmat'" != "" | "`spatial'" != "" | "`iv'" != "" | "`endog'" != "" | "`ivlags'" != "" | "`endog_ldv'" != "" {
            di as err "options {cmd:pmg}, {cmd:dfe}, {cmd:csa}, {cmd:wmat()}, {cmd:spatial()}, {cmd:iv()}, {cmd:endog()}, and {cmd:ivlags()} require panel data ({cmd:xtset})"
            exit 198
        }
        local model_type "ts"
    }
    else {
        if "`pmg'" != "" {
            local model_type "pmg"
        }
        else {
            local model_type "dfe"
        }
    }

    /* Validate Spatial Panel options */
    if "`spatial'" != "" & "`wmat'" == "" {
        di as err "option {cmd:spatial()} requires a spatial weight matrix via {cmd:wmat(matname)}"
        exit 198
    }
    if "`wmat'" != "" {
        confirm matrix `wmat'
        if "`spatial'" == "" local spatial "sdm"
        local spatial = lower(strtrim("`spatial'"))
        if !inlist("`spatial'", "slx", "sar", "sdm") {
            di as err "option {cmd:spatial()} must be {cmd:slx}, {cmd:sar}, or {cmd:sdm}"
            exit 198
        }
    }

    /* Validate ivmethod(), quantile(), tvp/bw(), aicavg */
    if "`ivmethod'" == "" local ivmethod "2sls"
    local ivmethod = lower(strtrim("`ivmethod'"))
    if !inlist("`ivmethod'", "2sls", "lasso") {
        di as err "option {cmd:ivmethod()} must be {cmd:2sls} or {cmd:lasso}"
        exit 198
    }
    if `quantile' != -1 & (`quantile' <= 0 | `quantile' >= 1) {
        di as err "option {cmd:quantile()} must be strictly between 0 and 1 (e.g., 0.1, 0.5, 0.9)"
        exit 198
    }
    local tvp_flag = ("`tvp'" != "")
    local mma_flag = ("`aicavg'" != "")
    if `quantile' > 0 & `mma_flag' == 1 {
        di as err "options {cmd:quantile()} and {cmd:aicavg} may not be combined"
        exit 198
    }
    if "`lagselect'" != "" {
        local lagselect = lower(strtrim("`lagselect'"))
        if !inlist("`lagselect'", "aic", "bic") {
            di as err "option {cmd:lagselect()} must be {cmd:aic} or {cmd:bic}"
            exit 198
        }
        if `maxlags' < 1 {
            di as err "option {cmd:maxlags()} must be >= 1"
            exit 198
        }
    }
    if `nq' < 2 {
        di as err "option {cmd:nq()} must be an integer >= 2 (e.g., 4 for quartiles, 5 for quintiles, 10 for deciles)"
        exit 198
    }

    /* Parse depvar / indepvars early so IV validation can check indepvars */
    gettoken depvar indepvars : varlist
    local k_orig : word count `indepvars'

    /* Validate Panel IV options */
    local endog_ldv_flag = ("`endog_ldv'" != "")
    if "`endog'" != "" & "`iv'" == "" & "`ivlags'" == "" {
        di as err "option {cmd:endog()} requires external instruments {cmd:iv()} and/or internal lagged instruments {cmd:ivlags()}"
        exit 198
    }
    if "`endog'" != "" {
        foreach ev of local endog {
            local in_x : list ev in indepvars
            if !`in_x' {
                di as err "endogenous variable {cmd:`ev'} in {cmd:endog()} must appear in {it:indepvars}"
                exit 198
            }
        }
    }
    /* Build ivlags matrix if specified */
    local n_ivl : word count `ivlags'
    tempname ivlmat
    if `n_ivl' > 0 {
        matrix `ivlmat' = J(1, `n_ivl', .)
        local il_i = 1
        foreach ilv of local ivlags {
            matrix `ivlmat'[1, `il_i'] = `ilv'
            local ++il_i
        }
    }

    /* ------------------------------------------------------------------------
       3. Validate remaining options
       ------------------------------------------------------------------------ */
    if "`lags'" == "" local lags = 1
    if `penalize' < 0 {
        di as err "option {cmd:penalize()} must be nonnegative"
        exit 198
    }
    if `alpha' < 0 | `alpha' > 1 {
        di as err "option {cmd:alpha()} must be in [0, 1]"
        exit 198
    }

    if "`gapmode'" == "" local gapmode "skip"
    local gapmode = lower(strtrim("`gapmode'"))
    if !inlist("`gapmode'", "skip", "regime", "interpolate") {
        di as err "option {cmd:gapmode()} must be {cmd:skip}, {cmd:regime}, or {cmd:interpolate}"
        exit 198
    }

    local autopen_flag    = ("`autopen'" != "")
    local penall_flag     = ("`penall'" != "")
    local breakslope_flag = ("`breakslope'" != "")

    /* Parse VCE option */
    local vce_type ""
    local hac_lags = 0
    if "`vce'" == "" {
        if "`model_type'" == "ts" local vce_type "ols"
        else local vce_type "cluster"
    }
    else {
        local vce_clean = lower(strtrim("`vce'"))
        local vce_w1 : word 1 of `vce_clean'
        if inlist("`vce_w1'", "ols", "conventional") {
            local vce_type "ols"
        }
        else if inlist("`vce_w1'", "robust", "r") {
            local vce_type "robust"
        }
        else if "`vce_w1'" == "hac" {
            local vce_type "hac"
            local vce_w3 : word 3 of `vce_clean'
            local vce_w2 : word 2 of `vce_clean'
            if "`vce_w3'" != "" {
                confirm integer number `vce_w3'
                local hac_lags = `vce_w3'
            }
            else if "`vce_w2'" != "" & "`vce_w2'" != "nw" & "`vce_w2'" != "bartlett" {
                confirm integer number `vce_w2'
                local hac_lags = `vce_w2'
            }
        }
        else if inlist("`vce_w1'", "cluster", "cl") {
            local vce_type "cluster"
        }
        else {
            di as err "invalid {cmd:vce(`vce')} specification"
            exit 198
        }
    }

    /* ------------------------------------------------------------------------
       4. Mark sample & sort strictly by (panelvar) timevar
       ------------------------------------------------------------------------ */
    marksample touse, novarlist
    if `is_panel' {
        markout `touse' `panelvar' `timevar'
        sort `panelvar' `timevar'
    }
    else {
        markout `touse' `timevar'
        sort `timevar'
    }

    /* ------------------------------------------------------------------------
       5. Asymmetric (2-regime) & Multi-Threshold Quantile Partial-Sum Decomposition
       ------------------------------------------------------------------------ */
    local indep_eff ""
    local asym_list ""
    local qdec_list ""
    local qdec_R    = 0
    local created_vars ""
    if "`asymmetric'" != "" | "`qdecomp'" != "" {
        foreach v of local indepvars {
            local is_asym : list v in asymmetric
            local is_qdec : list v in qdecomp
            if `is_qdec' {
                /* Multi-threshold quantile / custom cutpoint partial-sum decomposition */
                tempvar dv
                if `is_panel' {
                    quietly bysort `panelvar' (`timevar'): gen double `dv' = `v' - `v'[_n-1] if `touse'
                }
                else {
                    quietly gen double `dv' = `v' - `v'[_n-1] if `touse'
                }
                local cut_list ""
                if "`qcuts'" != "" {
                    local cut_list "`qcuts'"
                    local n_cuts : word count `cut_list'
                    local R_reg  = `n_cuts' + 1
                }
                else {
                    local R_reg  = `nq'
                    local n_cuts = `R_reg' - 1
                    quietly _pctile `dv' if `touse' & !missing(`dv'), nquantiles(`R_reg')
                    forvalues ci = 1/`n_cuts' {
                        local cval = r(r`ci')
                        local cut_list "`cut_list' `cval'"
                    }
                }
                local cut_list = strtrim("`cut_list'")
                local qcuts_saved_`v' "`cut_list'"
                local qdec_R = `R_reg'

                forvalues r = 1/`R_reg' {
                    local vr "_ardl_`v'_q`r'"
                    capture drop `vr'
                    tempvar dreg
                    if `r' == 1 {
                        local c_hi : word 1 of `cut_list'
                        quietly gen double `dreg' = cond(!missing(`dv') & `dv' <= `c_hi', `dv', 0) if `touse'
                    }
                    else if `r' == `R_reg' {
                        local c_lo : word `n_cuts' of `cut_list'
                        quietly gen double `dreg' = cond(!missing(`dv') & `dv' > `c_lo', `dv', 0) if `touse'
                    }
                    else {
                        local r_prev = `r' - 1
                        local c_lo : word `r_prev' of `cut_list'
                        local c_hi : word `r' of `cut_list'
                        quietly gen double `dreg' = cond(!missing(`dv') & `dv' > `c_lo' & `dv' <= `c_hi', `dv', 0) if `touse'
                    }
                    if `is_panel' {
                        quietly bysort `panelvar' (`timevar'): gen double `vr' = sum(`dreg') if `touse'
                    }
                    else {
                        quietly gen double `vr' = sum(`dreg') if `touse'
                    }
                    label var `vr' "Quantile regime `r'/`R_reg' partial sum of `v'"
                    local indep_eff "`indep_eff' `vr'"
                    local created_vars "`created_vars' `vr'"
                }
                local qdec_list "`qdec_list' `v'"
            }
            else if `is_asym' {
                local vp "_ardl_`v'_pos"
                local vn "_ardl_`v'_neg"
                capture drop `vp' `vn'
                tempvar dv dpos dneg
                if `is_panel' {
                    quietly bysort `panelvar' (`timevar'): gen double `dv' = `v' - `v'[_n-1] if `touse'
                    quietly gen double `dpos' = cond(`dv' > 0 & !missing(`dv'), `dv', 0) if `touse'
                    quietly gen double `dneg' = cond(`dv' < 0 & !missing(`dv'), `dv', 0) if `touse'
                    quietly bysort `panelvar' (`timevar'): gen double `vp' = sum(`dpos') if `touse'
                    quietly bysort `panelvar' (`timevar'): gen double `vn' = sum(`dneg') if `touse'
                }
                else {
                    quietly gen double `dv' = `v' - `v'[_n-1] if `touse'
                    quietly gen double `dpos' = cond(`dv' > 0 & !missing(`dv'), `dv', 0) if `touse'
                    quietly gen double `dneg' = cond(`dv' < 0 & !missing(`dv'), `dv', 0) if `touse'
                    quietly gen double `vp' = sum(`dpos') if `touse'
                    quietly gen double `vn' = sum(`dneg') if `touse'
                }
                label var `vp' "Positive partial sum of `v'"
                label var `vn' "Negative partial sum of `v'"
                local indep_eff "`indep_eff' `vp' `vn'"
                local asym_list "`asym_list' `v'"
                local created_vars "`created_vars' `vp' `vn'"
            }
            else {
                local indep_eff "`indep_eff' `v'"
            }
        }
    }
    else {
        local indep_eff "`indepvars'"
    }
    local qdec_list = strtrim("`qdec_list'")

    /* ------------------------------------------------------------------------
       6. Cross-Sectional Averages (CS-ARDL augmentation for panel data)
       ------------------------------------------------------------------------ */
    local csa_vars ""
    if "`csa'" != "" & `is_panel' {
        local csa_y "_ardl_csa_`depvar'"
        capture drop `csa_y'
        quietly bysort `timevar': egen double `csa_y' = mean(`depvar') if `touse'
        label var `csa_y' "Cross-sectional average of `depvar'"
        local csa_vars "`csa_vars' `csa_y'"
        foreach v of local indep_eff {
            local csa_x "_ardl_csa_`v'"
            capture drop `csa_x'
            quietly bysort `timevar': egen double `csa_x' = mean(`v') if `touse'
            label var `csa_x' "Cross-sectional average of `v'"
            local csa_vars "`csa_vars' `csa_x'"
        }
        /* Re-sort after bysort timevar */
        sort `panelvar' `timevar'
    }

    /* ------------------------------------------------------------------------
       6B. Spatial Panel Component (SLX, SAR, SDM with Kelejian-Prucha IVs)
       ------------------------------------------------------------------------ */
    local spatial_vars ""
    local spatial_iv_vars ""
    local spatial_endog ""
    if "`wmat'" != "" & `is_panel' {
        /* Spatial lag of dependent variable W*y (SAR & SDM) -> automatically endogenous */
        if inlist("`spatial'", "sar", "sdm") {
            local wy_var "_ardl_wy_`depvar'"
            capture drop `wy_var'
            quietly gen double `wy_var' = .
            mata: ardlflex_spatial_lag_var("`depvar'", "`panelvar'", "`timevar'", "`touse'", "`wmat'", "`wy_var'", 1)
            label var `wy_var' "Spatial lag W*`depvar'"
            local spatial_vars  "`spatial_vars' `wy_var'"
            local spatial_endog "`wy_var'"
        }

        /* Spatial lags of regressors W*X (SLX & SDM) + Kelejian-Prucha spatial IVs */
        foreach v of local indep_eff {
            local wx_var "_ardl_wx_`v'"
            capture drop `wx_var'
            quietly gen double `wx_var' = .
            mata: ardlflex_spatial_lag_var("`v'", "`panelvar'", "`timevar'", "`touse'", "`wmat'", "`wx_var'", 1)
            label var `wx_var' "Spatial lag W*`v'"

            if inlist("`spatial'", "slx", "sdm") {
                local spatial_vars "`spatial_vars' `wx_var'"
            }
            if "`spatial'" == "sar" {
                local spatial_iv_vars "`spatial_iv_vars' `wx_var'"
            }

            /* Higher-order spatial lags W^2*X (and W^3*X for SDM) as Kelejian-Prucha IVs */
            if inlist("`spatial'", "sar", "sdm") {
                local w2x_var "_ardl_w2x_`v'"
                capture drop `w2x_var'
                quietly gen double `w2x_var' = .
                mata: ardlflex_spatial_lag_var("`v'", "`panelvar'", "`timevar'", "`touse'", "`wmat'", "`w2x_var'", 2)
                label var `w2x_var' "Spatial IV W^2*`v'"
                local spatial_iv_vars "`spatial_iv_vars' `w2x_var'"
            }
            if "`spatial'" == "sdm" {
                local w3x_var "_ardl_w3x_`v'"
                capture drop `w3x_var'
                quietly gen double `w3x_var' = .
                mata: ardlflex_spatial_lag_var("`v'", "`panelvar'", "`timevar'", "`touse'", "`wmat'", "`w3x_var'", 3)
                label var `w3x_var' "Spatial IV W^3*`v'"
                local spatial_iv_vars "`spatial_iv_vars' `w3x_var'"
            }
        }

        /* Merge spatial endogenous W*y and Kelejian-Prucha IVs with any user IVs */
        if "`spatial_endog'" != "" {
            local endog = strtrim("`endog' `spatial_endog'")
            local iv    = strtrim("`iv' `spatial_iv_vars'")
        }
    }

    local indep_eff    = strtrim("`indep_eff'")
    local asym_list    = strtrim("`asym_list'")
    local spatial_vars = strtrim("`spatial_vars'")
    local all_xvars    = strtrim("`indep_eff' `spatial_vars' `csa_vars'")
    local k_eff : word count `all_xvars'
    local k_indep_eff : word count `indep_eff'
    local k_spat_eff  : word count `spatial_vars'

    /* Build q_lags matrix (1 x k_eff); contemporaneous lag 0 for spatial_vars */
    if `k_eff' > 0 {
        tempname qmat
        if "`alags'" == "" {
            matrix `qmat' = J(1, `k_eff', 1)
        }
        else {
            local n_al : word count `alags'
            if `n_al' == 1 {
                matrix `qmat' = J(1, `k_eff', `alags')
            }
            else if `n_al' == `k_eff' {
                matrix `qmat' = J(1, `k_eff', 0)
                local idx = 1
                foreach ql of local alags {
                    matrix `qmat'[1, `idx'] = `ql'
                    local ++idx
                }
            }
            else if `n_al' == `k_orig' & `k_eff' > `k_orig' {
                /* Expand alags for asymmetric/qdecomp/spatial/CSA columns */
                matrix `qmat' = J(1, `k_eff', 0)
                local idx = 1
                local oidx = 1
                foreach v of local indepvars {
                    local ql : word `oidx' of `alags'
                    local is_qdec : list v in qdecomp
                    local is_asym : list v in asymmetric
                    if `is_qdec' {
                        forvalues rq = 1/`qdec_R' {
                            matrix `qmat'[1, `idx'] = `ql'
                            local ++idx
                        }
                    }
                    else if `is_asym' {
                        matrix `qmat'[1, `idx'] = `ql'
                        local ++idx
                        matrix `qmat'[1, `idx'] = `ql'
                        local ++idx
                    }
                    else {
                        matrix `qmat'[1, `idx'] = `ql'
                        local ++idx
                    }
                    local ++oidx
                }
            }
            else {
                di as err "option {cmd:alags()} must specify either 1 lag order or one per independent variable (`k_eff')"
                exit 198
            }
        }
        /* Keep spatial terms (Wy, WX) contemporaneous (lag 0) by default */
        if `k_spat_eff' > 0 {
            forvalues si = 1/`k_spat_eff' {
                local s_col = `k_indep_eff' + `si'
                matrix `qmat'[1, `s_col'] = 0
            }
        }
    }

    /* ------------------------------------------------------------------------
       7. Parse structural breaks: explicit numeric, date literals, or auto
       ------------------------------------------------------------------------ */
    local auto_break = 0
    local breaks_num ""
    if "`breaks'" != "" {
        local brk_clean = lower(strtrim("`breaks'"))
        if "`brk_clean'" == "auto" {
            local auto_break = 1
        }
        else {
            foreach tok of local breaks {
                capture confirm number `tok'
                if _rc == 0 {
                    local breaks_num "`breaks_num' `tok'"
                }
                else {
                    /* Try Stata quarterly / monthly / weekly / daily date literal */
                    local parsed_val ""
                    if regexm("`tok'", "^[0-9]+[qQ][1-4]$") {
                        local parsed_val = tq(`tok')
                    }
                    else if regexm("`tok'", "^[0-9]+[mM][0-9]+$") {
                        local parsed_val = tm(`tok')
                    }
                    else if regexm("`tok'", "^[0-9]+[wW][0-9]+$") {
                        local parsed_val = tw(`tok')
                    }
                    else if regexm("`tok'", "^[0-9]+[hH][1-2]$") {
                        local parsed_val = th(`tok')
                    }
                    else {
                        capture local parsed_val = td(`tok')
                    }
                    if "`parsed_val'" == "" | "`parsed_val'" == "." {
                        di as err "cannot parse break date `tok' in option {cmd:breaks()}"
                        exit 198
                    }
                    local breaks_num "`breaks_num' `parsed_val'"
                }
            }
        }
    }

    local n_brk : word count `breaks_num'
    tempname brkmat
    if `n_brk' > 0 {
        matrix `brkmat' = J(1, `n_brk', .)
        local bi = 1
        foreach bv of local breaks_num {
            matrix `brkmat'[1, `bi'] = `bv'
            local ++bi
        }
    }

    /* ------------------------------------------------------------------------
       7B. Optional Automatic Individual-Regime Lag Selection (AIC / BIC)
       ------------------------------------------------------------------------ */
    if "`lagselect'" != "" {
        capture scalar drop _ardlflex_opt_p _ardlflex_opt_ic
        capture matrix drop _ardlflex_opt_q
        mata: ardlflex_lagselect( ///
            "`depvar'", ///
            tokens("`all_xvars'"), ///
            "`panelvar'", ///
            "`timevar'", ///
            "`touse'", ///
            `tdelta', ///
            `maxlags', ///
            `maxlags', ///
            (`n_brk' > 0 ? st_matrix("`brkmat'") : J(1, 0, .)), ///
            `breakslope_flag', ///
            "`gapmode'", ///
            "`model_type'", ///
            "`lagselect'" ///
        )
        local lags = scalar(_ardlflex_opt_p)
        if `k_eff' > 0 {
            matrix `qmat' = _ardlflex_opt_q
        }
        capture scalar drop _ardlflex_opt_p _ardlflex_opt_ic
        capture matrix drop _ardlflex_opt_q
    }

    /* ------------------------------------------------------------------------
       8. Call Mata Estimation Engine
       ------------------------------------------------------------------------ */
    /* Clean up any stale temporary matrices */
    foreach m in _ardlflex_b _ardlflex_V _ardlflex_theta _ardlflex_theta_se ///
                 _ardlflex_sr _ardlflex_sr_se ///
                 _ardlflex_fe _ardlflex_resid _ardlflex_touse_idx _ardlflex_breaks ///
                 _ardlflex_pmg_theta _ardlflex_pmg_Vth _ardlflex_tvp_mat _ardlflex_mma_w {
        capture matrix drop `m'
    }
    foreach s in _ardlflex_N _ardlflex_N_g _ardlflex_r2 _ardlflex_rmse ///
                 _ardlflex_lam_used _ardlflex_n_gaps _ardlflex_phi _ardlflex_phi_se ///
                 _ardlflex_halflife _ardlflex_specrad _ardlflex_boundsF ///
                 _ardlflex_supwald_F _ardlflex_auto_brk _ardlflex_pmg_iter ///
                 _ardlflex_iv_f _ardlflex_iv_j _ardlflex_iv_jp _ardlflex_iv_jdf ///
                 _ardlflex_iv_whf _ardlflex_iv_whp _ardlflex_iv_L _ardlflex_iv_L_orig _ardlflex_iv_M ///
                 _ardlflex_tvp_bw _ardlflex_tvp_const {
        capture scalar drop `s'
    }

    mata: ardlflex_fit( ///
        "`depvar'", ///
        tokens("`all_xvars'"), ///
        "`panelvar'", ///
        "`timevar'", ///
        "`touse'", ///
        `tdelta', ///
        `lags', ///
        (`k_eff' > 0 ? st_matrix("`qmat'") : J(1, 0, .)), ///
        (`n_brk' > 0 ? st_matrix("`brkmat'") : J(1, 0, .)), ///
        `auto_break', ///
        `breakslope_flag', ///
        "`gapmode'", ///
        "`model_type'", ///
        `penalize', ///
        `alpha', ///
        `autopen_flag', ///
        `penall_flag', ///
        "`vce_type'", ///
        `hac_lags', ///
        tokens("`endog'"), ///
        tokens("`iv'"), ///
        (`n_ivl' > 0 ? st_matrix("`ivlmat'") : J(1, 0, .)), ///
        `endog_ldv_flag', ///
        "`ivmethod'", ///
        `quantile', ///
        `tvp_flag', ///
        `bw', ///
        `mma_flag' ///
    )

    /* ------------------------------------------------------------------------
       9. Post estimation results to e()
       ------------------------------------------------------------------------ */
    tempname b V
    matrix `b' = _ardlflex_b
    matrix `V' = _ardlflex_V
    local cnames `"${_ardlflex_colnames}"'
    matrix colnames `b' = `cnames'
    matrix colnames `V' = `cnames'
    matrix rownames `V' = `cnames'

    /* Build exact estimation sample indicator from Mata row indices */
    tempvar esamp
    quietly gen byte `esamp' = 0
    mata: st_store(st_matrix("_ardlflex_touse_idx"), "`esamp'", J(rows(st_matrix("_ardlflex_touse_idx")), 1, 1))

    local N_obs = scalar(_ardlflex_N)
    ereturn post `b' `V', esample(`esamp') depname(`depvar') obs(`N_obs')

    /* Core metadata macros */
    ereturn local cmd           "ardlflex"
    ereturn local cmdline       `"`cmdline'"'
    ereturn local properties    "b V"
    ereturn local predict       "ardlflex_p"
    ereturn local estat_cmd     "ardlflex_estat"
    ereturn local model_type    "`model_type'"
    ereturn local depvar        "`depvar'"
    ereturn local indepvars     "`indep_eff'"
    ereturn local indepvars_raw "`indepvars'"
    ereturn local all_xvars     "`all_xvars'"
    ereturn local timevar       "`timevar'"
    ereturn local panelvar      "`panelvar'"
    ereturn local tsfmt         "`tsfmt'"
    ereturn local gapmode       "`gapmode'"
    ereturn local vce           "`vce_type'"
    ereturn local csa           "`csa'"
    ereturn local spatial       "`spatial'"
    ereturn local wmat          "`wmat'"
    if "`wmat'" != "" {
        tempname wcopy
        matrix `wcopy' = `wmat'
        ereturn matrix wmat_mat = `wcopy'
    }
    ereturn local asymmetric    "`asym_list'"
    ereturn local qdecomp       "`qdec_list'"
    ereturn local lagselect     "`lagselect'"
    ereturn local combined      "`combined'"
    if `qdec_R' > 0 {
        ereturn scalar qdecomp_R = `qdec_R'
        foreach qv of local qdec_list {
            ereturn local qcuts_`qv' "`qcuts_saved_`qv''"
        }
    }
    ereturn local endog         "`endog'"
    ereturn local iv            "`iv'"
    ereturn local ivlags        "`ivlags'"
    ereturn local ivmethod      "`ivmethod'"
    ereturn local aicavg        "`aicavg'"
    if `quantile' > 0 {
        ereturn scalar quantile = `quantile'
    }

    /* Scalars */
    local k_params = colsof(e(b))
    local N_sc     = scalar(_ardlflex_N)
    local rmse_sc  = scalar(_ardlflex_rmse)
    local rss_sc   = max(`rmse_sc'^2 * `N_sc', 1e-12)
    local ll_sc    = -0.5 * `N_sc' * (ln(2 * _pi) + 1 + ln(`rss_sc' / `N_sc'))
    local aic_sc   = -2 * `ll_sc' + 2 * `k_params'
    local bic_sc   = -2 * `ll_sc' + `k_params' * ln(`N_sc')
    local r2_sc    = scalar(_ardlflex_r2)
    local df_r_sc  = max(`N_sc' - `k_params', 1)
    local r2a_sc   = 1 - (1 - `r2_sc') * (`N_sc' - 1) / `df_r_sc'

    ereturn scalar N            = `N_sc'
    ereturn scalar N_g          = scalar(_ardlflex_N_g)
    ereturn scalar k            = `k_params'
    ereturn scalar df_m         = max(`k_params' - 1, 1)
    ereturn scalar df_r         = `df_r_sc'
    ereturn scalar ll           = `ll_sc'
    ereturn scalar aic          = `aic_sc'
    ereturn scalar bic          = `bic_sc'
    ereturn scalar r2_a         = `r2a_sc'
    ereturn scalar lags         = `lags'
    ereturn scalar tdelta       = `tdelta'
    ereturn scalar r2           = `r2_sc'
    ereturn scalar rmse         = `rmse_sc'
    ereturn scalar penalize     = scalar(_ardlflex_lam_used)
    ereturn scalar alpha        = `alpha'
    ereturn scalar n_gaps       = scalar(_ardlflex_n_gaps)
    ereturn scalar breakslope   = `breakslope_flag'
    ereturn scalar hac_lags     = `hac_lags'

    if `k_eff' > 0 {
        ereturn scalar phi      = scalar(_ardlflex_phi)
        ereturn scalar phi_se   = scalar(_ardlflex_phi_se)
        ereturn scalar halflife = scalar(_ardlflex_halflife)
        ereturn scalar spec_rad = scalar(_ardlflex_specrad)
        ereturn scalar bounds_F = scalar(_ardlflex_boundsF)
        ereturn matrix theta    = _ardlflex_theta
        ereturn matrix theta_se = _ardlflex_theta_se
        ereturn matrix q_lags   = `qmat'
        capture confirm matrix _ardlflex_sr
        if _rc == 0 {
            ereturn matrix sr    = _ardlflex_sr
            ereturn matrix sr_se = _ardlflex_sr_se
        }
        if "`combined'" != "" {
            tempname comb_m
            mata: st_matrix("`comb_m'", ardlflex_combined_effects(st_matrix("e(b)")', st_matrix("e(V)"), st_numscalar("e(lags)"), st_matrix("e(q_lags)"), (1::`k_eff')'))
            ereturn scalar lr_comb    = `comb_m'[1, 1]
            ereturn scalar lr_comb_se = `comb_m'[1, 2]
            ereturn scalar sr_comb    = `comb_m'[2, 1]
            ereturn scalar sr_comb_se = `comb_m'[2, 2]
            ereturn scalar imp_comb   = `comb_m'[3, 1]
            ereturn scalar imp_comb_se = `comb_m'[3, 2]
        }
    }

    /* Breaks metadata */
    capture confirm matrix _ardlflex_breaks
    if _rc == 0 {
        local bstr ""
        local nb = colsof(_ardlflex_breaks)
        forvalues bi = 1/`nb' {
            local bval = _ardlflex_breaks[1, `bi']
            local bstr "`bstr' `bval'"
        }
        local bstr = strtrim("`bstr'")
        ereturn local breaks "`bstr'"
        ereturn matrix breaks_mat = _ardlflex_breaks
    }
    capture confirm scalar _ardlflex_supwald_F
    if _rc == 0 {
        ereturn scalar supwald_F = scalar(_ardlflex_supwald_F)
    }

    /* Panel IV diagnostics */
    capture confirm scalar _ardlflex_iv_f
    if _rc == 0 {
        ereturn scalar iv_F      = scalar(_ardlflex_iv_f)
        ereturn scalar iv_L      = scalar(_ardlflex_iv_L)
        ereturn scalar iv_L_orig = scalar(_ardlflex_iv_L_orig)
        ereturn scalar iv_M      = scalar(_ardlflex_iv_M)
    }
    capture confirm scalar _ardlflex_iv_j
    if _rc == 0 {
        ereturn scalar iv_J    = scalar(_ardlflex_iv_j)
        ereturn scalar iv_Jp   = scalar(_ardlflex_iv_jp)
        ereturn scalar iv_Jdf  = scalar(_ardlflex_iv_jdf)
    }
    capture confirm scalar _ardlflex_iv_whf
    if _rc == 0 {
        ereturn scalar iv_whF  = scalar(_ardlflex_iv_whf)
        ereturn scalar iv_whp  = scalar(_ardlflex_iv_whp)
    }

    /* TVP & Model Averaging matrices */
    capture confirm matrix _ardlflex_tvp_mat
    if _rc == 0 {
        ereturn matrix tvp_theta = _ardlflex_tvp_mat
        ereturn scalar tvp_bw    = scalar(_ardlflex_tvp_bw)
        ereturn scalar tvp_const = scalar(_ardlflex_tvp_const)
    }
    capture confirm matrix _ardlflex_mma_w
    if _rc == 0 {
        ereturn matrix mma_weights = _ardlflex_mma_w
    }

    /* Panel fixed effects & PMG extras */
    capture confirm matrix _ardlflex_fe
    if _rc == 0 {
        ereturn matrix fe = _ardlflex_fe
    }
    capture confirm matrix _ardlflex_pmg_theta
    if _rc == 0 {
        ereturn matrix pmg_theta = _ardlflex_pmg_theta
        ereturn matrix pmg_Vth   = _ardlflex_pmg_Vth
        ereturn scalar pmg_iter  = scalar(_ardlflex_pmg_iter)
    }

    /* Store residual pool for downstream bootstrap forecasting (capped at 5000 rows) */
    capture confirm matrix _ardlflex_resid
    if _rc == 0 {
        ereturn matrix resid_pool = _ardlflex_resid
    }

    /* Store alags macro */
    local al_str ""
    if `k_eff' > 0 {
        forvalues ki = 1/`k_eff' {
            local qv = e(q_lags)[1, `ki']
            local al_str "`al_str' `qv'"
        }
    }
    local al_str = strtrim("`al_str'")
    ereturn local alags "`al_str'"

    /* Clean up temporary global/matrices */
    capture macro drop _ardlflex_colnames
    foreach m in _ardlflex_b _ardlflex_V _ardlflex_touse_idx {
        capture matrix drop `m'
    }

    /* ------------------------------------------------------------------------
       10. Display formatted results
       ------------------------------------------------------------------------ */
    _ardlflex_display, level(`level') `header'
end

/* ============================================================================
   DISPLAY HELPER PROGRAM
   ============================================================================ */

program define _ardlflex_display
    syntax [, Level(cilevel) noHEADER]

    if "`header'" == "" {
        di as txt ""
        di as txt "{hline 78}"
        if "`e(model_type)'" == "ts" {
            di as txt "ardlflex: Flexible Time-Series ARDL Model" _col(54) "Number of obs = " as res %9.0fc e(N)
        }
        else if "`e(model_type)'" == "pmg" {
            di as txt "ardlflex: Panel ARDL -- Pooled Mean Group (PMG)" _col(54) "Number of obs = " as res %9.0fc e(N)
            di as txt "Panel var: " as res "`e(panelvar)'" _col(54) as txt "Num of groups = " as res %9.0fc e(N_g)
        }
        else {
            di as txt "ardlflex: Panel ARDL -- Dynamic Fixed Effects (DFE)" _col(54) "Number of obs = " as res %9.0fc e(N)
            di as txt "Panel var: " as res "`e(panelvar)'" _col(54) as txt "Num of groups = " as res %9.0fc e(N_g)
        }
        di as txt "Time var : " as res "`e(timevar)'" ///
           _col(28) as txt "Gap mode: " as res "`e(gapmode)'" ///
           _col(54) as txt "R-squared     = " as res %9.4f e(r2)
        di as txt "VCE type : " as res "`e(vce)'" ///
           _col(28) as txt "Gaps det: " as res e(n_gaps) ///
           _col(54) as txt "RMSE          = " as res %9.4f e(rmse)
        if e(penalize) > 0 {
            di as txt "Shrinkage: " as res "lambda=" %6.4f e(penalize) " (alpha=" %4.2f e(alpha) ")" ///
               _col(54) as txt "AR spec. rad. = " as res %9.4f e(spec_rad)
        }
        else {
            di as txt "Shrinkage: " as res "None (unpenalized)" ///
               _col(54) as txt "AR spec. rad. = " as res %9.4f e(spec_rad)
        }
        if "`e(breaks)'" != "" {
            di as txt "Breaks   : " as res "`e(breaks)'" _continue
            if !missing(e(supwald_F)) {
                di as txt "  (Auto Sup-Wald F = " as res %6.2f e(supwald_F) as txt ")"
            }
            else {
                di ""
            }
        }
        if !missing(e(quantile)) {
            di as txt "Mode     : " as res "Quantile ARDL (tau = " %4.2f e(quantile) ")"
        }
        if "`e(aicavg)'" != "" {
            di as txt "Mode     : " as res "AICc Model-Averaged Lag Selection (MMA)"
        }
        if !missing(e(tvp_bw)) {
            di as txt "TVP-ARDL : " as res "Gaussian kernel (bw = " %5.3f e(tvp_bw) ", constancy index = " %6.4f e(tvp_const) ")"
        }
        if "`e(qdecomp)'" != "" {
            di as txt "Quantile : " as res "Multi-threshold partial sums (`e(qdecomp)', R = " e(qdecomp_R) " regimes)"
        }
        if "`e(lagselect)'" != "" {
            di as txt "Lag Sel. : " as res upper("`e(lagselect)'") " optimal ARDL(" e(lags) "; `e(alags)')"
        }
        if "`e(spatial)'" != "" {
            di as txt "Spatial  : " as res upper("`e(spatial)'") " Dynamic Panel ARDL (W = `e(wmat)')"
        }
        di as txt "{hline 78}"
    }

    ereturn display, level(`level')

    /* Display Long-Run Equilibrium Multipliers & Error-Correction Summary */
    capture confirm matrix e(theta)
    if _rc == 0 {
        tempname th th_se
        matrix `th'    = e(theta)
        matrix `th_se' = e(theta_se)
        local K = colsof(`th')
        local xnames : colnames `th'
        local zc = invnormal(1 - (1 - `level'/100)/2)

        di as txt ""
        di as txt "Long-Run Equilibrium Multipliers & Error-Correction Diagnostics"
        di as txt "{hline 78}"
        di as txt %16s "Parameter" " {c |}" %11s "Coef." %11s "Delta SE" %9s "z" %9s "P>|z|" %19s "[`level'% Conf. Int.]"
        di as txt "{hline 17}{c +}{hline 60}"

        /* Speed of adjustment phi */
        local phi    = e(phi)
        local phi_se = e(phi_se)
        local phi_z  = cond(`phi_se' > 0, `phi' / `phi_se', .)
        local phi_p  = cond(!missing(`phi_z'), 2 * normal(-abs(`phi_z')), .)
        local phi_lo = `phi' - `zc' * `phi_se'
        local phi_hi = `phi' + `zc' * `phi_se'
        di as txt %16s "EC Speed (phi)" " {c |}" ///
           as res %11.4f `phi' %11.4f `phi_se' %9.2f `phi_z' %9.3f `phi_p' ///
           %10.4f `phi_lo' %9.4f `phi_hi'

        di as txt "{hline 17}{c +}{hline 60}"

        forvalues k = 1/`K' {
            local xn : word `k' of `xnames'
            local c  = `th'[1, `k']
            local s  = `th_se'[1, `k']
            local zv = cond(`s' > 0, `c' / `s', .)
            local pv = cond(!missing(`zv'), 2 * normal(-abs(`zv')), .)
            local lo = `c' - `zc' * `s'
            local hi = `c' + `zc' * `s'
            di as txt %16s abbrev("LR: `xn'", 16) " {c |}" ///
               as res %11.4f `c' %11.4f `s' %9.2f `zv' %9.3f `pv' ///
               %10.4f `lo' %9.4f `hi'
        }

        /* Short-Run Error-Correction Dynamics (ECM) Table */
        capture confirm matrix e(sr)
        if _rc == 0 {
            tempname sr sr_se
            matrix `sr'    = e(sr)
            matrix `sr_se' = e(sr_se)
            local Ksr = colsof(`sr')
            local srnames : colnames `sr'
            di as txt "{hline 17}{c +}{hline 60}"
            di as txt "Short-Run (ECM)  {c |}"
            forvalues j = 1/`Ksr' {
                local sn : word `j' of `srnames'
                local c  = `sr'[1, `j']
                local s  = `sr_se'[1, `j']
                local zv = cond(`s' > 0, `c' / `s', .)
                local pv = cond(!missing(`zv'), 2 * normal(-abs(`zv')), .)
                local lo = `c' - `zc' * `s'
                local hi = `c' + `zc' * `s'
                di as txt %16s abbrev("`sn'", 16) " {c |}" ///
                   as res %11.4f `c' %11.4f `s' %9.2f `zv' %9.3f `pv' ///
                   %10.4f `lo' %9.4f `hi'
            }
        }

        /* Optional Combined LR & SR Effects block */
        if "`e(combined)'" != "" & !missing(e(lr_comb)) {
            di as txt "{hline 17}{c +}{hline 60}"
            di as txt "Combined Effects {c |}"
            foreach tag in lr sr imp {
                local c  = e(`tag'_comb)
                local s  = e(`tag'_comb_se)
                local zv = cond(`s' > 0, `c' / `s', .)
                local pv = cond(!missing(`zv'), 2 * normal(-abs(`zv')), .)
                local lo = `c' - `zc' * `s'
                local hi = `c' + `zc' * `s'
                local lbl = cond("`tag'" == "lr", "Combined LR", cond("`tag'" == "sr", "Combined Net SR", "Combined Impact"))
                di as txt %16s "`lbl'" " {c |}" ///
                   as res %11.4f `c' %11.4f `s' %9.2f `zv' %9.3f `pv' ///
                   %10.4f `lo' %9.4f `hi'
            }
        }
        di as txt "{hline 78}"
        di as txt "Bounds-style Wald F-stat: " as res %8.3f e(bounds_F) ///
           as txt "   |   Half-life: " as res %6.2f e(halflife) as txt " periods"
        if e(spec_rad) >= 1 {
            di as err "Warning: AR spectral radius >= 1 (" %5.3f e(spec_rad) "); dynamic process may be non-stationary/explosive."
        }
        /* Panel IV Diagnostics Summary */
        if !missing(e(iv_F)) {
            di as txt "{hline 78}"
            di as txt "Panel IV Diagnostics (" as res "`e(ivmethod)'" as txt " | Endog: " as res e(iv_M) as txt " | Active IVs: " as res e(iv_L) as txt "/" as res e(iv_L_orig) as txt ")"
            di as txt "  First-stage min partial F : " as res %9.3f e(iv_F) _continue
            if e(iv_F) < 10 {
                di as err "  (Warning: F < 10, potentially weak instruments)"
            }
            else {
                di as txt "  (Strong instruments)"
            }
            if !missing(e(iv_whF)) {
                di as txt "  Wu-Hausman endogeneity F  : " as res %9.3f e(iv_whF) as txt "  (p = " as res %6.4f e(iv_whp) as txt ")"
            }
            if !missing(e(iv_J)) {
                di as txt "  Overidentification J-stat : " as res %9.3f e(iv_J) as txt "  (df = " as res e(iv_Jdf) as txt ", p = " as res %6.4f e(iv_Jp) as txt ")"
            }
        }
        di as txt "{hline 78}"
    }
end
