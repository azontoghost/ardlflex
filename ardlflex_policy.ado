*! ardlflex_policy.ado -- Dynamic Policy Intervention & Cumulative AUC Evaluator
*! Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (https://orcid.org/0000-0001-5035-5983)
program define ardlflex_policy, rclass
    version 16.0
    syntax , VAR(varname) [Shock(real 1.0) Horizon(integer 12)]
    if "`e(cmd)'" != "ardlflex" {
        di as err "ardlflex_policy requires a prior ardlflex estimation."
        exit 301
    }
    local xvars `e(all_xvars)'
    local k = 0
    local found = 0
    foreach xv of local xvars {
        local ++k
        if "`xv'" == "`var'" local found = `k'
    }
    if `found' == 0 {
        di as err "Variable `var' not found in e(all_xvars)."
        exit 111
    }
    matrix _thp = e(theta)
    matrix _thsep = e(theta_se)
    local lr_e = _thp[1, `found'] * `shock'
    local lr_se = _thsep[1, `found'] * abs(`shock')
    local phi = e(phi)
    local hl = e(halflife)
    * Immediate impact from delta_{k,0}
    local p = e(lags)
    matrix _bp = e(b)
    matrix _qlp = e(q_lags)
    local pos = `p'
    forvalues j = 1/`=`found'-1' {
        local pos = `pos' + _qlp[1, `j'] + 1
    }
    local imm = _bp[1, `pos' + 1] * `shock'
    * Approximate cumulative AUC over 1..H via geometric adjustment path
    local auc = 0
    local cur = `imm'
    forvalues h = 1/`horizon' {
        local cur = `lr_e' + (1 + `phi') * (`cur' - `lr_e')
        local auc = `auc' + `cur'
    }
    di as txt _n "{hline 72}"
    di as txt "ardlflex Dynamic Policy Intervention Evaluator: `var' (Shock = `shock')"
    di as txt "{hline 72}"
    di as txt "Immediate Impact (h=0)    : " as res %10.4f `imm'
    di as txt "Long-Run Policy Effect    : " as res %10.4f `lr_e' as txt " (SE = " as res %7.4f `lr_se' as txt ")"
    di as txt "Cumulative AUC (h=1..`horizon') : " as res %10.4f `auc' as txt " | Half-Life = " as res %5.2f `hl'
    di as txt "{hline 72}"
    return scalar immediate_impact = `imm'
    return scalar long_run_effect = `lr_e'
    return scalar cumulative_auc = `auc'
end
