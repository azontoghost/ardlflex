*! ardlflex_endog.ado -- Reverse Causality Ratio (RCR) & Oster (2019) OVB Audit
*! Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (https://orcid.org/0000-0001-5035-5983)
program define ardlflex_endog, rclass
    version 16.0
    syntax , VAR(varname) [Rmaxmult(real 1.3)]
    if "`e(cmd)'" != "ardlflex" {
        di as err "ardlflex_endog requires a prior ardlflex estimation."
        exit 301
    }
    local dep `e(depvar)'
    local xvars `e(all_xvars)'
    local p = e(lags)
    local R_ctrl = e(r2)
    matrix _th = e(theta)
    local k = 0
    local found = 0
    local others ""
    foreach xv of local xvars {
        local ++k
        if "`xv'" == "`var'" local found = `k'
        else local others `others' `xv'
    }
    local b_ctrl = _th[1, `found']

    * Forward vs Reverse dynamic F
    qui reg `dep' L(1/`p').`dep' L(0/`p').`var' `others' if e(sample), vce(robust)
    qui testparm L(0/`p').`var'
    local F_fwd = r(F)
    local p_fwd = r(p)

    qui reg `var' L(1/`p').`var' L(0/`p').`dep' `others' if e(sample), vce(robust)
    qui testparm L(0/`p').`dep'
    local F_rev = r(F)
    local p_rev = r(p)
    local rcr = `F_rev' / max(`F_fwd' + `F_rev', 1e-12)

    * Oster (2019) short vs controlled ARDL
    qui ardlflex `dep' `var' if e(sample), lags(`p') alags(1)
    matrix _ths = e(theta)
    local b_sh = _ths[1, 1]
    local R_sh = e(r2)
    local R_max = min(`rmaxmult' * `R_ctrl', 1.0)
    local denom = (`b_sh' - `b_ctrl') * max(`R_max' - `R_ctrl', 1e-8)
    local delta = cond(abs(`denom') > 1e-10 & abs(`R_ctrl' - `R_sh') > 1e-8, ///
        (`b_ctrl' * (`R_ctrl' - `R_sh')) / `denom', .)
    local b_adj = cond(abs(`R_ctrl' - `R_sh') > 1e-8, ///
        `b_ctrl' - (`b_sh' - `b_ctrl') * ((`R_max' - `R_ctrl') / (`R_ctrl' - `R_sh')), `b_ctrl')

    di as txt _n "{hline 72}"
    di as txt "ardlflex Reverse Causality & Oster (2019) OVB Sensitivity Audit: `var'"
    di as txt "{hline 72}"
    di as txt "Forward F (`var' -> `dep') : " as res %8.3f `F_fwd' as txt " (p=" as res %6.4f `p_fwd' as txt ")"
    di as txt "Reverse F (`dep' -> `var') : " as res %8.3f `F_rev' as txt " (p=" as res %6.4f `p_rev' as txt ") | RCR = " as res %5.3f `rcr'
    di as txt "Oster delta* (R_max=" as res %4.2f `R_max' as txt ") : " as res %8.3f `delta' as txt " | Bias-Adj LR = " as res %8.4f `b_adj'
    di as txt "{hline 72}"

    return scalar F_forward = `F_fwd'
    return scalar F_reverse = `F_rev'
    return scalar rcr = `rcr'
    return scalar oster_delta = `delta'
    return scalar oster_beta_adj = `b_adj'
end
