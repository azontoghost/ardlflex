*! ardlflex_rebound.ado -- Dynamic & Asymmetric Rebound Effect Estimator for ardlflex
*! Computes R_h = 1 + M_{k,h} / benchmark over horizons 0..H with Monte Carlo CIs
*! Classifies: Super-Conservation (R < 0), Partial Rebound (0 <= R < 1), Backfire/Jevons (R >= 1)
*! Version 1.0.0

program define ardlflex_rebound, rclass
    version 16.0

    if "`e(cmd)'" != "ardlflex" {
        di as err "last estimates not found or not from {cmd:ardlflex}"
        exit 301
    }

    syntax , Var(varname numeric) [ ///
        Bench(real 1.0) ///
        Horizon(integer 12) ///
        Reps(integer 300) ///
        Level(cilevel) ///
        Seed(integer 0) ]

    if `bench' == 0 {
        di as err "option {cmd:bench()} must be nonzero (default 1.0 for unit-elasticity benchmark)"
        exit 198
    }
    if `seed' != 0 set seed `seed'

    local all_xvars "`e(all_xvars)'"
    local k_idx : list posof "`var'" in all_xvars
    if `k_idx' == 0 {
        di as err "variable `var' not found in model regressors ({cmd:`all_xvars'})"
        exit 111
    }

    capture mata: mata which ardlflex_rebound_engine()
    if _rc != 0 {
        capture findfile ardlflex_mata.mata
        if _rc == 0 quietly do "`r(fn)'"
    }

    local z_crit = invnormal(1 - (1 - `level'/100)/2)
    capture matrix drop _ardlflex_reb_out
    mata: st_matrix("_ardlflex_reb_out", ardlflex_rebound_engine( ///
        st_matrix("e(b)")', st_matrix("e(V)"), st_numscalar("e(lags)"), ///
        st_matrix("e(q_lags)"), `k_idx', `bench', `horizon', `reps', `z_crit'))

    tempname RB
    matrix `RB' = _ardlflex_reb_out
    local nr = rowsof(`RB')
    local lr_reb = 1 + e(theta)[1, `k_idx'] / `bench'

    local regime "Partial Rebound (0 <= R < 1)"
    if `lr_reb' < 0       local regime "Super-Conservation (R < 0)"
    else if `lr_reb' >= 1 local regime "Backfire / Jevons Paradox (R >= 1)"

    di as txt ""
    di as txt "{hline 80}"
    di as txt "ardlflex_rebound: Dynamic Rebound Effect Analysis (" as res "`e(depvar)'" as txt " w.r.t. " as res "`var'" as txt ")"
    di as txt "Benchmark: " as res %6.2f `bench' ///
       _col(26) as txt "LR Rebound: " as res %7.3f `lr_reb' as txt " (" as res %5.1f (`lr_reb'*100) "%" as txt ")" ///
       _col(58) as txt "MC Reps: " as res `reps'
    di as txt "Regime   : " as res "`regime'"
    di as txt "{hline 80}"
    di as txt %6s "h" " {c |}" %12s "Cum. Mult." %12s "Rebound R_h" %11s "Rebound %" %26s "[`level'% MC Conf. Int.]"
    di as txt "{hline 7}{c +}{hline 72}"

    forvalues r = 1/`nr' {
        local h  = `RB'[`r', 1]
        local cm = `RB'[`r', 2]
        local rb = `RB'[`r', 3]
        local lo = `RB'[`r', 4]
        local hi = `RB'[`r', 5]
        di as res %6.0f `h' as txt " {c |}" ///
           as res %12.4f `cm' %12.4f `rb' %10.1f (`rb'*100) "%" %13.4f `lo' %13.4f `hi'
    }
    di as txt "{hline 80}"

    local sr_reb = `RB'[1, 3]
    matrix colnames `RB' = horizon cum_mult rebound reb_lo reb_hi
    return matrix rebound    = `RB'
    return scalar lr_rebound = `lr_reb'
    return scalar sr_rebound = `sr_reb'
    return local  regime     "`regime'"
    capture matrix drop _ardlflex_reb_out
end
