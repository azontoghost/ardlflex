*! ardlflex_groupplot.ado -- Panel Group-Comparison Forest Plot across Panel Units
*! Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (https://orcid.org/0000-0001-5035-5983)
program define ardlflex_groupplot
    version 16.0
    syntax , VAR(varname) [Ref(real 0) Export(string)]
    if "`e(cmd)'" != "ardlflex" {
        di as err "ardlflex_groupplot requires a prior panel ardlflex estimation."
        exit 301
    }
    di as txt "ardlflex_groupplot: Estimating unit-specific LR elasticities for `var' across panel groups..."
    local dep `e(depvar)'
    local xvars `e(all_xvars)'
    local pvar `e(panelvar)'
    local p = e(lags)
    local k = 0
    local found = 0
    foreach xv of local xvars {
        local ++k
        if "`xv'" == "`var'" local found = `k'
    }
    matrix _thp = e(theta)
    local pooled = _thp[1, `found']

    tempname memhold
    tempfile gres
    postfile `memhold' str24 unit double est se using `gres', replace
    qui levelsof `pvar' if e(sample), local(units)
    local vlab : value label `pvar'
    foreach u of local units {
        local ulbl "`u'"
        if "`vlab'" != "" local ulbl : label `vlab' `u'
        capture quietly ardlflex `dep' `xvars' if `pvar' == `u', lags(`p') alags(1)
        if _rc == 0 {
            matrix _tu = e(theta)
            matrix _tsu = e(theta_se)
            post `memhold' ("`ulbl'") (_tu[1, `found']) (_tsu[1, `found'])
        }
    }
    postclose `memhold'
    preserve
    use `gres', clear
    gsort -est
    qui gen int ord = _n
    qui gen double lo95 = est - 1.96 * se
    qui gen double hi95 = est + 1.96 * se
    qui gen double pval = 2 * normal(-abs(est / max(se, 1e-12)))
    qui gen str4 stars = cond(pval < 0.01, "***", cond(pval < 0.05, "**", cond(pval < 0.10, "*", "")))
    qui gen str24 lbl = string(est, "%6.3f") + stars
    local N = _N
    local ylabs ""
    forvalues i = 1/`N' {
        local u = unit[`i']
        local ylabs `ylabs' `i' "`u'"
    }
    twoway (rspike lo95 hi95 ord, horizontal lcolor("27 54 93") lwidth(medthin)) ///
           (scatter ord est, mcolor("27 54 93") msymbol(O) msize(medium) mlabel(lbl) mlabposition(12) mlabsize(vsmall)), ///
           xline(`pooled', lcolor("139 38 53") lwidth(medthick)) ///
           xline(`ref', lpattern(dash) lcolor(gs7)) ///
           ylabel(`ylabs', angle(0) labsize(small) nogrid) yscale(reverse) ///
           ytitle("`=upper(substr("`pvar'",1,1))+substr("`pvar'",2,.)'") xtitle("Unit-Specific LR Elasticity of `var' (95% CI)") ///
           title("Panel Group-Comparison Forest Plot: `var'", size(medsmall)) ///
           note("Red line = Pooled LR mean (`=string(`pooled', "%6.3f")'). * p<0.10, ** p<0.05, *** p<0.01.", size(vsmall)) ///
           legend(off) graphregion(color(white)) plotregion(color(white))
    if "`export'" != "" graph export `export'
    restore
end
