*! ardlflex_decouple.ado -- Dynamic Tapio (2005) Decoupling / Coupling Index
*! Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (https://orcid.org/0000-0001-5035-5983)
program define ardlflex_decouple, rclass
    version 16.0
    syntax , VAR(varname) [Horizon(integer 12) GROWTH(real 1.0)]
    if "`e(cmd)'" != "ardlflex" {
        di as err "ardlflex_decouple requires a prior ardlflex estimation."
        exit 301
    }
    local xvars `e(all_xvars)'
    local k = 0
    local found = 0
    foreach xv of local xvars {
        local ++k
        if "`xv'" == "`var'" {
            local found = `k'
        }
    }
    if `found' == 0 {
        di as err "Variable `var' not found in e(all_xvars)."
        exit 111
    }
    matrix _th = e(theta)
    matrix _thse = e(theta_se)
    local lr_e = _th[1, `found']
    local lr_se = _thse[1, `found']
    local p_vs1 = 2 * normal(-abs((`lr_e' - 1) / max(`lr_se', 1e-12)))

    local state ""
    if `growth' >= 0 {
        if `lr_e' < 0 local state "Strong Decoupling (e < 0, growth > 0)"
        else if `lr_e' < 0.8 local state "Weak Decoupling (0 <= e < 0.8)"
        else if `lr_e' <= 1.2 local state "Expansive Coupling (0.8 <= e <= 1.2)"
        else local state "Expansive Negative Decoupling (e > 1.2)"
    }
    else {
        if `lr_e' < 0 local state "Strong Negative Decoupling (e < 0, growth < 0)"
        else if `lr_e' < 0.8 local state "Weak Negative Decoupling (0 <= e < 0.8)"
        else if `lr_e' <= 1.2 local state "Recessive Coupling (0.8 <= e <= 1.2)"
        else local state "Recessive Decoupling (e > 1.2)"
    }

    di as txt _n "{hline 72}"
    di as txt "ardlflex Dynamic Tapio (2005) Decoupling / Coupling Analysis: `var'"
    di as txt "{hline 72}"
    di as txt "Long-Run Elasticity : " as res %9.4f `lr_e' as txt " (SE = " as res %7.4f `lr_se' as txt ")"
    di as txt "Test H0: e = 1 (Coupling) p-value : " as res %7.4f `p_vs1'
    di as txt "Tapio Regime State  : " as res "`state'"
    di as txt "{hline 72}"

    return scalar lr_elasticity = `lr_e'
    return scalar lr_se = `lr_se'
    return scalar p_coupling = `p_vs1'
    return local lr_state "`state'"
end
