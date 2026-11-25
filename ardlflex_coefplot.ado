*! ardlflex_coefplot.ado -- Modern Coefficient / Forest Plot (Dot-Whisker) with Significance Asterisks
*! Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (https://orcid.org/0000-0001-5035-5983)
program define ardlflex_coefplot
    version 16.0
    syntax [, Which(string) EXP Ref(real 0) Style(string) Export(string)]
    if "`e(cmd)'" != "ardlflex" {
        di as err "ardlflex_coefplot requires a prior ardlflex estimation."
        exit 301
    }
    if "`which'" == "" local which "lr"
    if "`exp'" != "" & `ref' == 0 local ref = 1

    preserve
    clear
    if "`which'" == "lr" {
        local xvars `e(all_xvars)'
        local k : word count `xvars'
        qui set obs `=`k'+1'
        qui gen int ord = _n
        qui gen str32 term = ""
        qui gen double est = .
        qui gen double se = .
        qui replace term = "EC Speed ({&phi})" in 1
        qui replace est = e(phi) in 1
        qui replace se  = e(phi_se) in 1
        matrix _th = e(theta)
        matrix _thse = e(theta_se)
        forvalues j = 1/`k' {
            local xv : word `j' of `xvars'
            qui replace term = "`xv'" in `=`j'+1'
            qui replace est = _th[1, `j'] in `=`j'+1'
            qui replace se  = _thse[1, `j'] in `=`j'+1'
        }
    }
    else {
        matrix _b = e(b)
        matrix _V = e(V)
        local cns : colnames _b
        local k : word count `cns'
        qui set obs `k'
        qui gen int ord = _n
        qui gen str32 term = ""
        qui gen double est = .
        qui gen double se = .
        forvalues j = 1/`k' {
            local cn : word `j' of `cns'
            qui replace term = "`cn'" in `j'
            qui replace est = _b[1, `j'] in `j'
            qui replace se  = sqrt(max(_V[`j', `j'], 0)) in `j'
        }
    }

    qui gen double pval = 2 * normal(-abs(est / max(se, 1e-12)))
    qui gen str4 stars = cond(pval < 0.01, "***", cond(pval < 0.05, "**", cond(pval < 0.10, "*", "")))
    qui gen double lo95 = est - 1.96 * se
    qui gen double hi95 = est + 1.96 * se
    qui gen double lo90 = est - 1.645 * se
    qui gen double hi90 = est + 1.645 * se
    if "`exp'" != "" {
        qui replace est  = exp(est)
        qui replace lo95 = exp(lo95)
        qui replace hi95 = exp(hi95)
        qui replace lo90 = exp(lo90)
        qui replace hi90 = exp(hi90)
    }
    qui gen str24 lbl = string(est, "%6.3f") + stars
    labmask ord, values(term)
    local N = _N
    local ylabs ""
    forvalues i = 1/`N' {
        local t = term[`i']
        local ylabs `ylabs' `i' "`t'"
    }
    twoway (rspike lo95 hi95 ord, horizontal lcolor("27 54 93") lwidth(medthin)) ///
           (rspike lo90 hi90 ord, horizontal lcolor("27 54 93%60") lwidth(thick)) ///
           (scatter ord est, mcolor("27 54 93") msymbol(O) msize(medium) mlabel(lbl) mlabposition(12) mlabsize(vsmall)), ///
           xline(`ref', lpattern(dash) lcolor(gs7)) ///
           ylabel(`ylabs', angle(0) labsize(small) nogrid) yscale(reverse) ///
           ytitle("") xtitle("Point Estimate (90% / 95% CI)") ///
           title("Coefficient / Forest Plot (`=upper("`which'")')", size(medsmall)) ///
           note("Thick bar = 90% CI, whisker = 95% CI. * p<0.10, ** p<0.05, *** p<0.01.", size(vsmall)) ///
           legend(off) graphregion(color(white)) plotregion(color(white))
    if "`export'" != "" graph export `export'
    restore
end
