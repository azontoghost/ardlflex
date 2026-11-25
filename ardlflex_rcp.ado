*! ardlflex_rcp.ado -- IPCC AR5 Representative Concentration Pathways (RCP 2.6/4.5/6.0/8.5 to 2100)
*! Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (https://orcid.org/0000-0001-5035-5983)
program define ardlflex_rcp, rclass
    version 16.0
    syntax , RCP(string) [Startyear(real 2025) Steps(integer 25) Metric(string)]
    if "`metric'" == "" local metric "forcing"
    local key = lower(subinstr(subinstr("`rcp'", ".", "", .), " ", "", .))
    di as txt _n "{hline 72}"
    di as txt "ardlflex IPCC AR5 Scenario Pathway: `=upper("`key'")' (`metric', `startyear' -> `=min(`startyear'+`steps', 2100)')"
    di as txt "{hline 72}"
    mata: _ardl_rcp_summary("`key'", `startyear', `steps', "`metric'")
    return local rcp "`key'"
    return local metric "`metric'"
    return scalar end_rel_index = r(end_rel_index)
end

mata:
void _ardl_rcp_summary(string scalar key, real scalar sy, real scalar steps, string scalar metric)
{
    real rowvector yrs, vals
    real scalar base_v, end_y, end_v, rel
    yrs = (2000, 2010, 2020, 2030, 2040, 2050, 2060, 2070, 2080, 2090, 2100)
    if (key == "rcp26")      vals = (1.75, 2.15, 2.65, 2.95, 3.05, 3.00, 2.90, 2.80, 2.72, 2.65, 2.60)
    else if (key == "rcp45") vals = (1.75, 2.15, 2.65, 3.15, 3.65, 4.05, 4.28, 4.38, 4.44, 4.48, 4.50)
    else if (key == "rcp60") vals = (1.75, 2.15, 2.60, 3.05, 3.55, 4.10, 4.70, 5.25, 5.65, 5.88, 6.00)
    else                     vals = (1.75, 2.15, 2.70, 3.35, 4.10, 4.95, 5.85, 6.70, 7.45, 8.05, 8.50)
    base_v = _ardl_lininterp(yrs, vals, min((sy, 2100)))
    end_y  = min((sy + steps, 2100))
    end_v  = _ardl_lininterp(yrs, vals, end_y)
    rel    = end_v / base_v
    printf("Start (%4.0f): %6.2f W/m^2 | End (%4.0f): %6.2f W/m^2 | Relative Index: %6.3fx\n", sy, base_v, end_y, end_v, rel)
    st_numscalar("r(end_rel_index)", rel)
}
real scalar _ardl_lininterp(real rowvector x, real rowvector y, real scalar x0)
{
    real scalar i, n
    n = cols(x)
    if (x0 <= x[1]) return(y[1])
    if (x0 >= x[n]) return(y[n])
    for (i = 1; i < n; i++) {
        if (x0 >= x[i] & x0 <= x[i+1]) {
            return(y[i] + (y[i+1] - y[i]) * (x0 - x[i]) / (x[i+1] - x[i]))
        }
    }
    return(y[n])
}
end
