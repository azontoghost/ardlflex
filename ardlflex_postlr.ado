*! ardlflex_postlr.ado -- Repost Long-Run Equilibrium Multipliers & EC Speed into e(b)/e(V)
*! Enables direct export of LR/EC tables via outreg2, asdoc, esttab, and estout
*! Version 1.0.0

program define ardlflex_postlr, eclass
    version 16.0

    syntax [, SR ALL EQuations Level(cilevel)]

    if "`e(cmd)'" != "ardlflex" {
        di as err "last estimates not found or not from {cmd:ardlflex}"
        exit 301
    }

    capture confirm matrix e(theta)
    if _rc != 0 {
        di as err "e(theta) not found; long-run equilibrium multipliers are not available for the last estimation"
        exit 301
    }

    /* Capture sample marker before ereturn post clears e() */
    tempvar esamp
    quietly gen byte `esamp' = e(sample)

    /* Capture locals before ereturn post clears e() */
    local depvar     "`e(depvar)'"
    local model_type "`e(model_type)'"
    local vce        "`e(vce)'"
    local gapmode    "`e(gapmode)'"
    local indepvars  "`e(indepvars)'"
    local timevar    "`e(timevar)'"
    local panelvar   "`e(panelvar)'"

    /* Capture scalars before ereturn post clears e() */
    local s_N        = e(N)
    local s_N_g      = e(N_g)
    local s_df_r     = e(df_r)
    local s_df_m     = e(df_m)
    local s_k        = e(k)
    local s_r2       = e(r2)
    local s_r2_a     = e(r2_a)
    local s_rmse     = e(rmse)
    local s_aic      = e(aic)
    local s_bic      = e(bic)
    local s_ll       = e(ll)
    local s_phi      = e(phi)
    local s_phi_se   = e(phi_se)
    local s_bounds_F = e(bounds_F)
    local s_halflife = e(halflife)
    local s_spec_rad = e(spec_rad)
    local s_lags     = e(lags)
    local s_iv_F     = e(iv_F)
    local s_iv_J     = e(iv_J)
    local s_iv_Jp    = e(iv_Jp)

    /* Capture matrices before ereturn post clears e() */
    tempname th th_se sr_mat sr_se_mat b_orig V_orig
    matrix `th'    = e(theta)
    matrix `th_se' = e(theta_se)
    local tnames : colnames `th'
    local kt = colsof(`th')

    local has_all = 0
    local ka = 0
    if "`all'" != "" {
        local has_all = 1
        matrix `b_orig' = e(b)
        matrix `V_orig' = e(V)
        local bnames_orig : colnames `b_orig'
        local ka = colsof(`b_orig')
    }

    local has_sr = 0
    local ks = 0
    if `has_all' == 0 & "`sr'" != "" {
        capture confirm matrix e(sr)
        if _rc == 0 {
            local has_sr = 1
            matrix `sr_mat'    = e(sr)
            matrix `sr_se_mat' = e(sr_se)
            local snames : colnames `sr_mat'
            local ks = colsof(`sr_mat')
        }
    }

    local ktot = 1 + `kt' + `ks' + `ka'
    tempname b_post V_post
    matrix `b_post' = J(1, `ktot', 0)
    matrix `V_post' = J(`ktot', `ktot', 0)

    /* Entry 1: Error-Correction Speed phi */
    matrix `b_post'[1, 1] = `s_phi'
    if !missing(`s_phi_se') & `s_phi_se' > 0 {
        matrix `V_post'[1, 1] = (`s_phi_se')^2
    }

    if "`equations'" != "" {
        local cnames "EC:phi"
    }
    else {
        local cnames "EC_phi"
    }

    /* Entries 2..(1+kt): Long-Run Equilibrium Multipliers */
    forvalues k = 1/`kt' {
        local col_idx = 1 + `k'
        local vn : word `k' of `tnames'
        local vn_clean = subinstr("`vn'", ".", "_", .)
        local vn_clean = subinstr("`vn_clean'", ":", "_", .)

        local c = `th'[1, `k']
        local s = `th_se'[1, `k']
        matrix `b_post'[1, `col_idx'] = `c'
        if !missing(`s') & `s' > 0 {
            matrix `V_post'[`col_idx', `col_idx'] = (`s')^2
        }

        if "`equations'" != "" {
            local cnames "`cnames' LR:`vn_clean'"
        }
        else {
            local cnames "`cnames' LR_`vn_clean'"
        }
    }

    /* Optional Entries: Full Short-Run ARDL Dynamics (when all is specified) */
    if `has_all' == 1 {
        forvalues j = 1/`ka' {
            local col_idx = 1 + `kt' + `j'
            local vn : word `j' of `bnames_orig'
            if "`vn'" == "_cons" local vn_clean "Intercept"
            else {
                local vn_clean = subinstr("`vn'", ".", "_", .)
                local vn_clean = subinstr("`vn_clean'", ":", "_", .)
            }

            local c = `b_orig'[1, `j']
            local v = `V_orig'[`j', `j']
            matrix `b_post'[1, `col_idx'] = `c'
            if !missing(`v') & `v' > 0 {
                matrix `V_post'[`col_idx', `col_idx'] = `v'
            }

            if "`equations'" != "" {
                local cnames "`cnames' SR:`vn_clean'"
            }
            else {
                local cnames "`cnames' SR_`vn_clean'"
            }
        }
    }

    /* Optional Entries: Short-Run ECM Coefficients */
    if `has_sr' == 1 {
        forvalues j = 1/`ks' {
            local col_idx = 1 + `kt' + `j'
            local vn : word `j' of `snames'
            local vn_clean = subinstr("`vn'", ".", "_", .)
            local vn_clean = subinstr("`vn_clean'", ":", "_", .)

            local c = `sr_mat'[1, `j']
            local s = `sr_se_mat'[1, `j']
            matrix `b_post'[1, `col_idx'] = `c'
            if !missing(`s') & `s' > 0 {
                matrix `V_post'[`col_idx', `col_idx'] = (`s')^2
            }

            if "`equations'" != "" {
                local cnames "`cnames' SR:`vn_clean'"
            }
            else {
                local cnames "`cnames' SR_`vn_clean'"
            }
        }
    }

    matrix colnames `b_post' = `cnames'
    matrix colnames `V_post' = `cnames'
    matrix rownames `V_post' = `cnames'

    /* Post to e(b) and e(V) */
    local N_obs = int(`s_N')
    if "`depvar'" != "" {
        ereturn post `b_post' `V_post', esample(`esamp') depname(`depvar') obs(`N_obs')
    }
    else {
        ereturn post `b_post' `V_post', esample(`esamp') obs(`N_obs')
    }

    /* Restore metadata, scalars, and matrices */
    ereturn local cmd        "ardlflex_postlr"
    ereturn local properties "b V"
    ereturn local depvar     "`depvar'"
    ereturn local model_type "`model_type'"
    ereturn local vce        "`vce'"
    ereturn local gapmode    "`gapmode'"
    ereturn local indepvars  "`indepvars'"
    ereturn local timevar    "`timevar'"
    ereturn local panelvar   "`panelvar'"

    ereturn scalar N        = `s_N'
    if !missing(`s_N_g') & `s_N_g' > 1 ereturn scalar N_g = `s_N_g'
    if !missing(`s_df_r')     ereturn scalar df_r     = `s_df_r'
    if !missing(`s_df_m')     ereturn scalar df_m     = `s_df_m'
    ereturn scalar k        = `ktot'
    if !missing(`s_r2')       ereturn scalar r2       = `s_r2'
    if !missing(`s_r2_a')     ereturn scalar r2_a     = `s_r2_a'
    if !missing(`s_rmse')     ereturn scalar rmse     = `s_rmse'
    if !missing(`s_aic')      ereturn scalar aic      = `s_aic'
    if !missing(`s_bic')      ereturn scalar bic      = `s_bic'
    if !missing(`s_ll')       ereturn scalar ll       = `s_ll'
    if !missing(`s_phi')      ereturn scalar phi      = `s_phi'
    if !missing(`s_phi_se')   ereturn scalar phi_se   = `s_phi_se'
    if !missing(`s_bounds_F') ereturn scalar bounds_F = `s_bounds_F'
    if !missing(`s_halflife') ereturn scalar halflife = `s_halflife'
    if !missing(`s_spec_rad') ereturn scalar spec_rad = `s_spec_rad'
    if !missing(`s_lags')     ereturn scalar lags     = `s_lags'
    if !missing(`s_iv_F')     ereturn scalar iv_F     = `s_iv_F'
    if !missing(`s_iv_J')     ereturn scalar iv_J     = `s_iv_J'
    if !missing(`s_iv_Jp')    ereturn scalar iv_Jp    = `s_iv_Jp'

    ereturn matrix theta    = `th'
    ereturn matrix theta_se = `th_se'
    if `has_sr' == 1 {
        ereturn matrix sr    = `sr_mat'
        ereturn matrix sr_se = `sr_se_mat'
    }

    di _n as txt "Long-Run Equilibrium Multipliers & EC Speed Posted to e(b)/e(V)"
    ereturn display, level(`level')
    di as txt "EC Diagnostics: Bounds F = " as res %8.3f `s_bounds_F' ///
       as txt " | Half-Life = " as res %6.2f `s_halflife' ///
       as txt " | Spectral Radius = " as res %6.4f `s_spec_rad'
    di as txt "(ready for {cmd:outreg2}, {cmd:asdoc}, or {cmd:esttab})"
end
