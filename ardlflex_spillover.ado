*! ardlflex_spillover.ado -- Direct vs. Indirect Cross-Unit Spillover Decomposition for ardlflex
*! Decomposes Total Effect = Direct Own-Unit Effect + Indirect Spillover Effect (CSA or spatial/network var)
*! Version 1.0.0

program define ardlflex_spillover, rclass
    version 16.0

    if "`e(cmd)'" != "ardlflex" {
        di as err "last estimates not found or not from {cmd:ardlflex}"
        exit 301
    }

    syntax , Var(varname numeric) [ ///
        SPill(varname numeric) ///
        Horizon(integer 12) ///
        Reps(integer 300) ///
        Level(cilevel) ///
        Seed(integer 0) ]

    if `seed' != 0 set seed `seed'
    local all_xvars "`e(all_xvars)'"

    local k_dir : list posof "`var'" in all_xvars
    if `k_dir' == 0 {
        di as err "direct variable `var' not found in model regressors"
        exit 111
    }

    /* Auto-detect Spatial lag (_ardl_wx_var) first, then CS-ARDL (_ardl_csa_var) */
    if "`spill'" == "" {
        local wx_cand "_ardl_wx_`var'"
        local k_wx : list posof "`wx_cand'" in all_xvars
        if `k_wx' > 0 {
            local spill "`wx_cand'"
        }
        else {
            local spill "_ardl_csa_`var'"
        }
    }
    local k_sp : list posof "`spill'" in all_xvars
    if `k_sp' == 0 {
        di as err "spillover variable `spill' not found; estimate with {cmd:wmat()} ({cmd:slx}/{cmd:sdm}), {cmd:csa}, or specify {cmd:spill(varname)}"
        exit 111
    }

    capture mata: mata which ardlflex_spillover_engine()
    if _rc != 0 {
        capture findfile ardlflex_mata.mata
        if _rc == 0 quietly do "`r(fn)'"
    }

    local z_crit = invnormal(1 - (1 - `level'/100)/2)
    capture matrix drop _ardlflex_sp_out
    mata: st_matrix("_ardlflex_sp_out", ardlflex_spillover_engine( ///
        st_matrix("e(b)")', st_matrix("e(V)"), st_numscalar("e(lags)"), ///
        st_matrix("e(q_lags)"), `k_dir', `k_sp', `horizon', `reps', `z_crit'))

    tempname SP
    matrix `SP' = _ardlflex_sp_out
    local nr = rowsof(`SP')

    local lr_dir = e(theta)[1, `k_dir']
    local lr_sp  = e(theta)[1, `k_sp']
    local lr_tot = `lr_dir' + `lr_sp'
    local lr_sh  = cond(abs(`lr_tot') > 1e-8, `lr_sp' / `lr_tot', .)

    di as txt ""
    di as txt "{hline 86}"
    di as txt "ardlflex_spillover: Direct vs. Indirect Spillover Decomposition (" as res "`e(depvar)'" as txt ")"
    di as txt "Direct var: " as res "`var'" ///
       _col(30) as txt "Spillover var: " as res "`spill'" ///
       _col(64) as txt "MC Reps: " as res `reps'
    di as txt "Long-Run  : Direct = " as res %7.4f `lr_dir' ///
       as txt " | Indirect = " as res %7.4f `lr_sp' ///
       as txt " | Total = " as res %7.4f `lr_tot' ///
       as txt " | Share = " as res %5.1f (`lr_sh'*100) "%"
    di as txt "{hline 86}"
    di as txt %5s "h" " {c |}" %11s "Direct" %11s "Indirect" %11s "Total" %10s "Spill %" %26s "[`level'% Indirect CI]"
    di as txt "{hline 6}{c +}{hline 79}"

    forvalues r = 1/`nr' {
        local h   = `SP'[`r', 1]
        local d   = `SP'[`r', 2]
        local ind = `SP'[`r', 3]
        local tot = `SP'[`r', 4]
        local sh  = `SP'[`r', 5]
        local lo  = `SP'[`r', 6]
        local hi  = `SP'[`r', 7]
        di as res %5.0f `h' as txt " {c |}" ///
           as res %11.4f `d' %11.4f `ind' %11.4f `tot' %9.1f (`sh'*100) "%" %13.4f `lo' %13.4f `hi'
    }
    di as txt "{hline 86}"

    matrix colnames `SP' = horizon direct indirect total share spill_lo spill_hi
    return matrix spillover   = `SP'
    return scalar lr_direct   = `lr_dir'
    return scalar lr_indirect = `lr_sp'
    return scalar lr_total    = `lr_tot'
    return scalar lr_share    = `lr_sh'
    capture matrix drop _ardlflex_sp_out
end
