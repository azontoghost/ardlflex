*! ardlflex_shocks.ado -- Pre-NARDL Large-Shock, Heavy-Tail & Asymmetry Screener
*! Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (https://orcid.org/0000-0001-5035-5983)
program define ardlflex_shocks, rclass
    version 16.0
    syntax varname [if] [in] [, Depvar(varname) Thresh(real 2.0)]
    marksample touse
    tempvar dx z absz
    qui gen double `dx' = D.`varlist' if `touse'
    qui sum `dx' if `touse', detail
    local n = r(N)
    local mu = r(mean)
    local sd = max(r(sd), 1e-12)
    local sk = r(skewness)
    local ku = r(kurtosis) - 3
    qui gen double `z' = (`dx' - `mu') / `sd' if `touse'
    qui gen double `absz' = abs(`z') if `touse'
    qui count if `absz' > `thresh' & !missing(`absz')
    local n2 = r(N)
    local pct2 = 100 * `n2' / max(`n', 1)
    qui count if `absz' > 3 & !missing(`absz')
    local n3 = r(N)

    qui sum `dx' if `dx' > 0 & !missing(`dx')
    local pm = cond(r(N) > 0, r(mean), 0)
    qui sum `dx' if `dx' < 0 & !missing(`dx')
    local nm = cond(r(N) > 0, abs(r(mean)), 0)
    local arat = cond(`nm' > 1e-12, `pm' / `nm', .)

    local large = (`pct2' >= 6) | (`n3' >= 2) | (`ku' > 1.5)
    local asym = (abs(`sk') > 0.5) | (`arat' != . & (`arat' > 1.25 | `arat' < 0.80))
    local rec "Linear ARDL sufficient (no severe large shocks or asymmetry)"
    if `large' & `asym' local rec "Multi-Threshold QARDL (qdecomp, nq(4)) STRONGLY RECOMMENDED"
    else if `asym' local rec "2-Regime Asymmetric NARDL (asymmetric) RECOMMENDED"
    else if `large' local rec "Large shocks detected: consider breaks(auto) or qdecomp"

    di as txt _n "{hline 72}"
    di as txt "ardlflex Pre-NARDL Large-Shock & Asymmetry Screening: `varlist'"
    di as txt "{hline 72}"
    di as txt "Large Shocks (|z| > `thresh') : " as res `n2' as txt " (" as res %5.2f `pct2' as txt "%) | Extreme (|z| > 3): " as res `n3'
    di as txt "Skewness : " as res %7.3f `sk' as txt " | Excess Kurtosis : " as res %7.3f `ku' as txt " | Pos/Neg Ratio : " as res %6.3f `arat'
    di as txt "Recommendation : " as res "`rec'"
    di as txt "{hline 72}"

    return scalar n_large_shocks = `n2'
    return scalar pct_large_shocks = `pct2'
    return scalar skewness = `sk'
    return scalar excess_kurtosis = `ku'
    return scalar asym_ratio = `arat'
    return scalar has_large_shocks = `large'
    return local recommendation "`rec'"
end
