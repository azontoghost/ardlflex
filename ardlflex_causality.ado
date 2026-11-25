*! ardlflex_causality.ado -- ARDL-Flex Hybrid Nonlinear, Multi-Horizon & ECM Omnibus Causality
*! Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (https://orcid.org/0000-0001-5035-5983)
program define ardlflex_causality, rclass
    version 16.0
    syntax varlist(min=2 max=2) [if] [in] [, Lags(integer 2) Dmax(integer 1) Controls(varlist)]
    tokenize `varlist'
    local cause `1'
    local effect `2'
    local pd = `lags' + `dmax'

    * 1. Toda-Yamamoto (p + dmax) Linear Wald
    qui reg `effect' L(1/`pd').`effect' L(1/`pd').`cause' `controls' `if' `in', vce(robust)
    qui testparm L(1/`lags').`cause'
    local p_ty = r(p)
    local F_ty = r(F)

    * 2. Nonlinear Asymmetric Causality (positive & negative partial sums)
    tempvar dx pos neg
    qui gen double `dx' = D.`cause'
    qui gen double `pos' = sum(cond(`dx' > 0 & !missing(`dx'), `dx', 0))
    qui gen double `neg' = sum(cond(`dx' < 0 & !missing(`dx'), `dx', 0))
    qui reg `effect' L(1/`lags').`effect' L(0/`lags').`pos' L(0/`lags').`neg' `controls' `if' `in', vce(robust)
    qui testparm L(0/`lags').`pos' L(0/`lags').`neg'
    local p_nl = r(p)
    local F_nl = r(F)

    * 3. Long-Run ECM Cointegrating Causality via ardlflex
    qui ardlflex `effect' `cause' `controls' `if' `in', lags(`lags') alags(`lags') vce(robust)
    local phi = e(phi)
    local phi_se = e(phi_se)
    matrix _thc = e(theta)
    matrix _thsec = e(theta_se)
    local th1 = _thc[1, 1]
    local th1_se = _thsec[1, 1]
    local prod = `phi' * `th1'
    local se_p = sqrt((`th1' * `phi_se')^2 + (`phi' * `th1_se')^2)
    local z_lr = abs(`prod' / max(`se_p', 1e-12))
    local p_lr = 2 * normal(-`z_lr')

    * 4. Cauchy Combination Omnibus Test
    local p1 = min(max(`p_ty', 1e-15), 1 - 1e-15)
    local p2 = min(max(`p_nl', 1e-15), 1 - 1e-15)
    local p3 = min(max(`p_lr', 1e-15), 1 - 1e-15)
    local Tc = (tan((0.5 - `p1') * _pi) + tan((0.5 - `p2') * _pi) + tan((0.5 - `p3') * _pi)) / 3
    local p_om = min(max(0.5 - atan(`Tc') / _pi, 0), 1)

    di as txt _n "{hline 72}"
    di as txt "ardlflex Hybrid Nonlinear, Multi-Horizon & ECM Causality: `cause' -> `effect'"
    di as txt "{hline 72}"
    di as txt "1. Toda-Yamamoto Linear Wald (p+dmax) : F = " as res %8.3f `F_ty' as txt "  p = " as res %7.4f `p_ty'
    di as txt "2. Nonlinear Asymmetric Causality     : F = " as res %8.3f `F_nl' as txt "  p = " as res %7.4f `p_nl'
    di as txt "3. Long-Run ECM Cointegrating Channel : z = " as res %8.3f `z_lr' as txt "  p = " as res %7.4f `p_lr'
    di as txt "{hline 72}"
    di as txt "Omnibus Cauchy Combination Test       : T = " as res %8.3f `Tc' as txt "  p = " as res %7.4f `p_om'
    di as txt "{hline 72}"

    return scalar ty_p = `p_ty'
    return scalar nl_p = `p_nl'
    return scalar lr_p = `p_lr'
    return scalar omnibus_p = `p_om'
    return scalar omnibus_stat = `Tc'
end
