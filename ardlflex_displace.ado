*! ardlflex_displace.ado -- Replacement, Displacement & Crowding-Out/In Engine for ardlflex
*! Computes Marginal Displacement Ratio MDR_h = -M_{new, h} / M_{old, h} & Net Substitution with MC CIs
*! Classifies: Crowding-In (MDR < 0), Partial Displacement (0..1), Full Replacement (~1), Over-Displacement (>1)
*! Version 1.0.0

program define ardlflex_displace, rclass
    version 16.0

    if "`e(cmd)'" != "ardlflex" {
        di as err "last estimates not found or not from {cmd:ardlflex}"
        exit 301
    }

    syntax , New(varname numeric) Old(varname numeric) [ ///
        Horizon(integer 12) ///
        Reps(integer 300) ///
        Level(cilevel) ///
        Seed(integer 0) ]

    if `seed' != 0 set seed `seed'
    local all_xvars "`e(all_xvars)'"

    local k_new : list posof "`new'" in all_xvars
    local k_old : list posof "`old'" in all_xvars
    if `k_new' == 0 {
        di as err "variable `new' not found in model regressors"
        exit 111
    }
    if `k_old' == 0 {
        di as err "variable `old' not found in model regressors"
        exit 111
    }

    capture mata: mata which ardlflex_displace_engine()
    if _rc != 0 {
        capture findfile ardlflex_mata.mata
        if _rc == 0 quietly do "`r(fn)'"
    }

    local z_crit = invnormal(1 - (1 - `level'/100)/2)
    capture matrix drop _ardlflex_disp_out
    mata: st_matrix("_ardlflex_disp_out", ardlflex_displace_engine( ///
        st_matrix("e(b)")', st_matrix("e(V)"), st_numscalar("e(lags)"), ///
        st_matrix("e(q_lags)"), `k_new', `k_old', `horizon', `reps', `z_crit'))

    tempname DP
    matrix `DP' = _ardlflex_disp_out
    local nr = rowsof(`DP')

    local th_new = e(theta)[1, `k_new']
    local th_old = e(theta)[1, `k_old']
    local lr_mdr = cond(abs(`th_old') > 1e-8, -`th_new' / `th_old', .)

    local cls "Partial Displacement / Additionality (0 < MDR < 1)"
    if missing(`lr_mdr')                       local cls "Undefined (LR old ~ 0)"
    else if `lr_mdr' < 0                       local cls "Crowding-In / Complementarity (MDR < 0)"
    else if abs(`lr_mdr' - 1) <= 0.15          local cls "Full Replacement (MDR ~ 1)"
    else if `lr_mdr' > 1.15                    local cls "Over-Displacement / Crowding-Out (MDR > 1)"

    di as txt ""
    di as txt "{hline 86}"
    di as txt "ardlflex_displace: Replacement & Displacement Analysis (" as res "`new'" as txt " -> " as res "`old'" as txt ")"
    di as txt "Long-Run : LR(`new') = " as res %7.4f `th_new' ///
       as txt " | LR(`old') = " as res %7.4f `th_old' ///
       as txt " | LR MDR = " as res %7.4f `lr_mdr'
    di as txt "Regime   : " as res "`cls'"
    di as txt "{hline 86}"
    di as txt %5s "h" " {c |}" %11s "M(`new')" %11s "M(`old')" %10s "MDR_h" %11s "Net Sub." %26s "[`level'% MDR Conf. Int.]"
    di as txt "{hline 6}{c +}{hline 79}"

    forvalues r = 1/`nr' {
        local h   = `DP'[`r', 1]
        local mn  = `DP'[`r', 2]
        local mo  = `DP'[`r', 3]
        local mdr = `DP'[`r', 4]
        local net = `DP'[`r', 5]
        local lo  = `DP'[`r', 6]
        local hi  = `DP'[`r', 7]
        di as res %5.0f `h' as txt " {c |}" ///
           as res %11.4f `mn' %11.4f `mo' %10.4f `mdr' %11.4f `net' %13.4f `lo' %13.4f `hi'
    }
    di as txt "{hline 86}"

    matrix colnames `DP' = horizon M_new M_old mdr net_sub mdr_lo mdr_hi
    return matrix displace = `DP'
    return scalar lr_mdr   = `lr_mdr'
    return scalar lr_new   = `th_new'
    return scalar lr_old   = `th_old'
    return local  regime   "`cls'"
    capture matrix drop _ardlflex_disp_out
end
