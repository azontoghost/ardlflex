*! ardlflex_decompose.ado -- Dynamic Variance & Level Contribution Decomposition
*! Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (https://orcid.org/0000-0001-5035-5983)
program define ardlflex_decompose, rclass
    version 16.0
    if "`e(cmd)'" != "ardlflex" {
        di as err "ardlflex_decompose requires a prior ardlflex estimation."
        exit 301
    }
    tempvar yhat uhat
    qui predict double `yhat' if e(sample), xb
    qui predict double `uhat' if e(sample), residuals
    local dep `e(depvar)'
    qui sum `dep' if e(sample)
    local yvar = r(Var)
    if `yvar' <= 0 local yvar = 1e-12

    di as txt _n "{hline 72}"
    di as txt "ardlflex Dynamic Variance & Level Decomposition | Depvar: `dep'"
    di as txt "{hline 72}"
    di as txt %24s "Component" "  " %14s "Var. Share (%)" "  " %14s "Mean Level"
    di as txt "{hline 72}"

    tempvar ar_c x_sum
    qui gen double `ar_c' = 0 if e(sample)
    local p = e(lags)
    matrix _b_dec = e(b)
    forvalues j = 1/`p' {
        local bj = _b_dec[1, `j']
        qui replace `ar_c' = `ar_c' + `bj' * L`j'.`dep' if e(sample)
    }
    qui corr `ar_c' `dep' if e(sample), cov
    local ar_sh = 100 * r(cov_12) / `yvar'
    qui sum `ar_c' if e(sample)
    di as res %24s "AR_Persistence" "  " %14.2f `ar_sh' "  " %14.4f r(mean)
    return scalar share_ar = `ar_sh'

    qui gen double `x_sum' = `ar_c' if e(sample)
    local xvars `e(all_xvars)'
    matrix _ql = e(q_lags)
    local pos = `p'
    local k = 0
    foreach xv of local xvars {
        local ++k
        local qk = _ql[1, `k']
        tempvar ck
        qui gen double `ck' = 0 if e(sample)
        forvalues l = 0/`qk' {
            local ++pos
            local bl = _b_dec[1, `pos']
            if `l' == 0 qui replace `ck' = `ck' + `bl' * `xv' if e(sample)
            else qui replace `ck' = `ck' + `bl' * L`l'.`xv' if e(sample)
        }
        qui replace `x_sum' = `x_sum' + `ck' if e(sample)
        qui corr `ck' `dep' if e(sample), cov
        local sh_k = 100 * r(cov_12) / `yvar'
        qui sum `ck' if e(sample)
        di as res %24s "`xv'" "  " %14.2f `sh_k' "  " %14.4f r(mean)
        return scalar share_`k' = `sh_k'
    }
    tempvar det_c
    qui gen double `det_c' = `yhat' - `x_sum' if e(sample)
    qui corr `det_c' `dep' if e(sample), cov
    local sh_det = 100 * r(cov_12) / `yvar'
    qui sum `det_c' if e(sample)
    di as res %24s "Breaks_FE_Const" "  " %14.2f `sh_det' "  " %14.4f r(mean)

    qui corr `uhat' `dep' if e(sample), cov
    local sh_res = 100 * r(cov_12) / `yvar'
    qui sum `uhat' if e(sample)
    di as res %24s "Unexplained_Residual" "  " %14.2f `sh_res' "  " %14.4f r(mean)
    di as txt "{hline 72}"
    return scalar share_det = `sh_det'
    return scalar share_resid = `sh_res'
end
