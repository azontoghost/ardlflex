*! ardlflex_uroot.ado -- Novel Unit Root & Order-of-Integration Pre-Testing Suite for ardlflex
*! Tests: (1) Gap-Safe ADF, (2) Zivot-Andrews Endogenous Break, (3) Panel Pesaran CIPS, (4) Shrinkage-ADF
*! Automatically verifies ARDL validity: I(0) / I(1) vs. I(2) violation warning
*! Version 1.0.0

program define ardlflex_uroot, rclass sortpreserve
    version 16.0

    syntax varlist(numeric min=1) [if] [in] [, ///
        Lags(integer 2) ///
        TRend ///
        ENET ///
        NOBReak ]

    quietly capture tsset
    if _rc != 0 {
        di as err "time variable not set; use {cmd:tsset} or {cmd:xtset} before {cmd:ardlflex_uroot}"
        exit 111
    }
    local tvar     "`r(timevar)'"
    local panelvar "`r(panelvar)'"
    local tdelta   = cond("`r(tdelta)'" != "", `r(tdelta)', 1)
    local tsfmt    "`r(tsfmt)'"
    if "`tsfmt'" == "" local tsfmt "%9.0g"
    local is_panel = ("`panelvar'" != "")

    capture mata: mata which ardlflex_adf_gap()
    if _rc != 0 {
        capture findfile ardlflex_mata.mata
        if _rc == 0 quietly do "`r(fn)'"
    }

    marksample touse, novarlist
    if `is_panel' {
        sort `panelvar' `tvar'
    }
    else {
        sort `tvar'
    }

    local trend_flag = ("`trend'" != "")
    local enet_flag  = ("`enet'" != "")
    local do_za      = ("`nobreak'" == "" & !`is_panel')

    /* Asymptotic 5% critical values */
    local cv_adf  = cond(`trend_flag' == 1, -3.41, -2.86)
    local cv_za   = cond(`trend_flag' == 1, -5.08, -4.80)
    local cv_cips = cond(`trend_flag' == 1, -2.70, -2.21)

    local nv : word count `varlist'
    tempname R
    matrix `R' = J(`nv', 6, .)

    di as txt ""
    di as txt "{hline 84}"
    if `is_panel' {
        di as txt "ardlflex_uroot: Second-Generation Panel Unit Root Suite (Pesaran CIPS)"
        di as txt "Augmentation lags: " as res `lags' ///
           as txt "   |   Deterministic: " as res cond(`trend_flag' == 1, "Const + Trend", "Const") ///
           as txt "   |   5% CV: " as res %5.2f `cv_cips'
        di as txt "{hline 84}"
        di as txt %14s "Variable" " {c |}" %12s "CIPS Level" %12s "CIPS Diff" %10s "Groups" %10s "Avg T" %18s "Integration Order"
        di as txt "{hline 15}{c +}{hline 68}"
    }
    else {
        local m_lbl = cond(`enet_flag' == 1, "Shrinkage-ADF (Elastic Net)", "Gap-Safe ADF")
        di as txt "ardlflex_uroot: Novel Time-Series Unit Root Suite (`m_lbl' + ZA Break)"
        di as txt "Augmentation lags: " as res `lags' ///
           as txt "   |   5% CV (ADF): " as res %5.2f `cv_adf' ///
           as txt "   |   5% CV (ZA): " as res %5.2f `cv_za'
        di as txt "{hline 84}"
        di as txt %14s "Variable" " {c |}" %11s "ADF Level" %11s "ADF Diff" %11s "ZA min-t" %11s "ZA Break" %17s "Order / ARDL OK"
        di as txt "{hline 15}{c +}{hline 68}"
    }

    local i2_warn = 0
    local r = 0
    foreach v of local varlist {
        local ++r
        if `is_panel' {
            mata: _ardlflex_uroot_panel("`v'", "`panelvar'", "`tvar'", "`touse'", `tdelta', `lags', `trend_flag')
            local s_lvl = scalar(_ur_lvl)
            local s_dif = scalar(_ur_dif)
            local ng    = scalar(_ur_ng)
            local avgt  = scalar(_ur_avgt)

            matrix `R'[`r', 1] = `s_lvl'
            matrix `R'[`r', 2] = `s_dif'
            matrix `R'[`r', 3] = `ng'
            matrix `R'[`r', 4] = `avgt'

            local verdict "I(2) - INVALID"
            if !missing(`s_lvl') & `s_lvl' < `cv_cips'      local verdict "I(0) - Valid"
            else if !missing(`s_dif') & `s_dif' < `cv_cips' local verdict "I(1) - Valid"
            else local i2_warn = 1

            di as txt %14s abbrev("`v'", 14) " {c |}" ///
               as res %12.3f `s_lvl' %12.3f `s_dif' %10.0f `ng' %10.1f `avgt' ///
               as txt "   " as res "`verdict'"
        }
        else {
            mata: _ardlflex_uroot_ts("`v'", "`tvar'", "`touse'", `tdelta', `lags', `trend_flag', `enet_flag', `do_za')
            local s_lvl = scalar(_ur_lvl)
            local s_dif = scalar(_ur_dif)
            local za_t  = scalar(_ur_zat)
            local za_b  = scalar(_ur_zab)

            matrix `R'[`r', 1] = `s_lvl'
            matrix `R'[`r', 2] = `s_dif'
            matrix `R'[`r', 3] = `za_t'
            matrix `R'[`r', 4] = `za_b'

            local verdict "I(2) - INVALID"
            if (!missing(`s_lvl') & `s_lvl' < `cv_adf') | (!missing(`za_t') & `za_t' < `cv_za') {
                local verdict "I(0) - Valid"
            }
            else if !missing(`s_dif') & `s_dif' < `cv_adf' {
                local verdict "I(1) - Valid"
            }
            else {
                local i2_warn = 1
            }

            local b_str = cond(!missing(`za_b'), string(`za_b', "`tsfmt'"), ".")
            di as txt %14s abbrev("`v'", 14) " {c |}" ///
               as res %11.3f `s_lvl' %11.3f `s_dif' %11.3f `za_t' %11s "`b_str'" ///
               as txt "   " as res "`verdict'"
        }
    }

    di as txt "{hline 84}"
    if `i2_warn' == 1 {
        di as err "Warning: One or more series appear I(2) at 5% level; ARDL bounds validity requires I(0) or I(1)."
    }
    else {
        di as txt "All tested variables satisfy the ARDL I(0)/I(1) integration requirement at 5%."
    }
    di as txt "{hline 84}"

    matrix rownames `R' = `varlist'
    if `is_panel' {
        matrix colnames `R' = cips_lvl cips_diff n_groups avg_T col5 col6
    }
    else {
        matrix colnames `R' = adf_lvl adf_diff za_mint za_break col5 col6
    }

    return matrix results = `R'
    return scalar i2_detected = `i2_warn'
    return scalar lags        = `lags'
    capture scalar drop _ur_lvl _ur_dif _ur_zat _ur_zab _ur_ng _ur_avgt
end

mata:
mata set matastrict on

void _ardlflex_uroot_ts(
    string scalar vname, string scalar tvar, string scalar tousevar,
    real scalar delta_t, real scalar p_aug, real scalar trend_flag,
    real scalar enet_flag, real scalar do_za)
{
    real colvector y, t, tu, idx
    real rowvector r_lvl, r_dif, r_za

    tu  = st_data(., tousevar)
    idx = selectindex(tu :== 1)
    y   = st_data(idx, vname)
    t   = st_data(idx, tvar)

    r_lvl = ardlflex_adf_gap(y, t, delta_t, p_aug, trend_flag, 0, enet_flag)
    r_dif = ardlflex_adf_gap(y, t, delta_t, p_aug, trend_flag, 1, enet_flag)
    if (do_za == 1) {
        r_za = ardlflex_za_break(y, t, delta_t, p_aug, trend_flag)
    }
    else {
        r_za = (., ., .)
    }

    st_numscalar("_ur_lvl", r_lvl[1])
    st_numscalar("_ur_dif", r_dif[1])
    st_numscalar("_ur_zat", r_za[1])
    st_numscalar("_ur_zab", r_za[2])
}

void _ardlflex_uroot_panel(
    string scalar vname, string scalar idvar, string scalar tvar, string scalar tousevar,
    real scalar delta_t, real scalar p_aug, real scalar trend_flag)
{
    real colvector y, id, t, tu, idx
    real rowvector r_lvl, r_dif

    tu  = st_data(., tousevar)
    idx = selectindex(tu :== 1)
    y   = st_data(idx, vname)
    id  = st_data(idx, idvar)
    t   = st_data(idx, tvar)

    r_lvl = ardlflex_cips_panel(y, id, t, delta_t, p_aug, trend_flag, 0)
    r_dif = ardlflex_cips_panel(y, id, t, delta_t, p_aug, trend_flag, 1)

    st_numscalar("_ur_lvl",  r_lvl[1])
    st_numscalar("_ur_dif",  r_dif[1])
    st_numscalar("_ur_ng",   r_lvl[2])
    st_numscalar("_ur_avgt", r_lvl[3])
}

end
