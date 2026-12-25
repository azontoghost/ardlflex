*! ardlflex_report.ado -- One-Command HTML Executive Empirical Report Generator for ardlflex
*! Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana) <asumadusarkodiesamuel@yahoo.com>
*! Runs verification, bounds, CUSUM, CD/Moran diagnostics and writes a publication HTML report
*! Version 1.0.0

program define ardlflex_report
    version 16.0

    if "`e(cmd)'" != "ardlflex" {
        di as err "last estimates not found or not from {cmd:ardlflex}"
        exit 301
    }

    syntax using/ [, Title(string) REPlace]
    if `"`title'"' == "" local title `"ardlflex Empirical Report: `e(depvar)' (`e(model_type)')"'

    /* Run diagnostics quietly */
    quietly estat verify
    local ar1_p  = r(ar1_p)
    local arch_p = r(arch_p)
    local jb_p   = r(jb_p)
    local res_p  = r(reset_p)

    quietly estat cusum
    local c_stab  = r(cusum_stable)
    local cs_stab = r(cusumsq_stable)

    local has_bounds = 0
    capture quietly estat bounds
    if _rc == 0 {
        local has_bounds = 1
        local b_F   = r(F_stat)
        local b_t   = r(t_stat)
        local b_dec "`r(decision)'"
    }

    local has_cd = 0
    if "`e(panelvar)'" != "" {
        capture quietly estat cd
        if _rc == 0 {
            local has_cd = 1
            local cd_s = r(cd_stat)
            local cd_p = r(cd_p)
            local cd_a = r(cd_alpha)
        }
    }

    tempname fh th th_se
    file open `fh' using `"`using'"', write `replace'

    file write `fh' "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>" _n
    file write `fh' "<title>`title'</title>" _n
    file write `fh' "<style>body{font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;max-width:920px;margin:32px auto;padding:0 20px;color:#111827;line-height:1.55}" _n
    file write `fh' "h1{color:#1b365d;border-bottom:2px solid #1b365d;padding-bottom:8px}h2{color:#1b365d;margin-top:28px}" _n
    file write `fh' "table{width:100%;border-collapse:collapse;margin:14px 0;font-size:14px}th,td{padding:8px 10px;border-bottom:1px solid #e5e7eb;text-align:right}th:first-child,td:first-child{text-align:left}th{background:#f8fafc;color:#1b365d}" _n
    file write `fh' ".kpi{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin:16px 0}.card{background:#f8fafc;border:1px solid #e2e8f0;border-radius:8px;padding:12px}.card .v{font-size:20px;font-weight:700;color:#1b365d}.card .l{font-size:12px;color:#64748b}" _n
    file write `fh' ".badge-ok{background:#dcfce7;color:#166534;padding:2px 8px;border-radius:99px;font-size:12px;font-weight:600}.badge-warn{background:#fef3c7;color:#92400e;padding:2px 8px;border-radius:99px;font-size:12px;font-weight:600}" _n
    file write `fh' "footer{margin-top:36px;padding-top:12px;border-top:1px solid #e5e7eb;font-size:12px;color:#6b7280}</style></head><body>" _n

    file write `fh' "<h1>`title'</h1>" _n
    file write `fh' "<div class='kpi'>" _n
    file write `fh' "<div class='card'><div class='l'>Observations / Groups</div><div class='v'>" %9.0fc (e(N)) " / " %6.0fc (e(N_g)) "</div></div>" _n
    file write `fh' "<div class='card'><div class='l'>R-squared / RMSE</div><div class='v'>" %6.4f (e(r2)) " / " %6.4f (e(rmse)) "</div></div>" _n
    file write `fh' "<div class='card'><div class='l'>EC Speed (phi)</div><div class='v'>" %7.4f (e(phi)) "</div></div>" _n
    file write `fh' "<div class='card'><div class='l'>Half-Life (periods)</div><div class='v'>" %6.2f (e(halflife)) "</div></div>" _n
    file write `fh' "</div>" _n

    /* Long-Run Table */
    capture confirm matrix e(theta)
    if _rc == 0 {
        matrix `th'    = e(theta)
        matrix `th_se' = e(theta_se)
        local K = colsof(`th')
        local xnames : colnames `th'
        file write `fh' "<h2>1. Long-Run Equilibrium Multipliers</h2>" _n
        file write `fh' "<table><thead><tr><th>Parameter</th><th>Coef.</th><th>Delta SE</th><th>z</th><th>P&gt;|z|</th></tr></thead><tbody>" _n
        forvalues k = 1/`K' {
            local xn : word `k' of `xnames'
            local c  = `th'[1, `k']
            local s  = `th_se'[1, `k']
            local zv = cond(`s' > 0, `c' / `s', .)
            local pv = cond(!missing(`zv'), 2 * normal(-abs(`zv')), .)
            file write `fh' "<tr><td>LR: `xn'</td><td>" %9.4f (`c') "</td><td>" %9.4f (`s') "</td><td>" %7.2f (`zv') "</td><td>" %6.4f (`pv') "</td></tr>" _n
        }
        file write `fh' "</tbody></table>" _n
    }

    /* Verification & Stability Summary */
    local b_ar   = cond(`ar1_p'  >= 0.05, "<span class='badge-ok'>Pass</span>", "<span class='badge-warn'>Check Lags</span>")
    local b_arch = cond(`arch_p' >= 0.05, "<span class='badge-ok'>Pass</span>", "<span class='badge-warn'>Use HAC/Robust</span>")
    local b_jb   = cond(`jb_p'   >= 0.05, "<span class='badge-ok'>Pass</span>", "<span class='badge-warn'>Use Bootstrap</span>")
    local b_res  = cond(`res_p'  >= 0.05, "<span class='badge-ok'>Pass</span>", "<span class='badge-warn'>Check Nonlin.</span>")
    local b_cus  = cond(`c_stab' == 1 & `cs_stab' == 1, "<span class='badge-ok'>Stable</span>", "<span class='badge-warn'>Shift Detected</span>")

    file write `fh' "<h2>2. Model Verification &amp; Stability Summary</h2>" _n
    file write `fh' "<table><thead><tr><th>Diagnostic</th><th>Result / p-value</th><th>Status</th></tr></thead><tbody>" _n
    if `has_bounds' == 1 {
        file write `fh' "<tr><td>PSS/KS Bounds Cointegration</td><td>F = " %7.3f (`b_F') ", t = " %6.3f (`b_t') "</td><td>`b_dec'</td></tr>" _n
    }
    file write `fh' "<tr><td>Serial Correlation (AR1 LM)</td><td>p = " %6.4f (`ar1_p') "</td><td>`b_ar'</td></tr>" _n
    file write `fh' "<tr><td>Heteroskedasticity (ARCH1)</td><td>p = " %6.4f (`arch_p') "</td><td>`b_arch'</td></tr>" _n
    file write `fh' "<tr><td>Normality (Jarque-Bera)</td><td>p = " %6.4f (`jb_p') "</td><td>`b_jb'</td></tr>" _n
    file write `fh' "<tr><td>Functional Form (Ramsey RESET)</td><td>p = " %6.4f (`res_p') "</td><td>`b_res'</td></tr>" _n
    file write `fh' "<tr><td>Parameter Stability (CUSUM / CUSUMSQ)</td><td>5% Boundary Check</td><td>`b_cus'</td></tr>" _n
    if `has_cd' == 1 {
        local b_cd = cond(`cd_p' >= 0.05, "<span class='badge-ok'>Weak/None</span>", "<span class='badge-warn'>Use CSA</span>")
        file write `fh' "<tr><td>Cross-Sectional Dependence (CD / alpha)</td><td>CD = " %6.3f (`cd_s') " (p = " %6.4f (`cd_p') "), alpha = " %5.3f (`cd_a') "</td><td>`b_cd'</td></tr>" _n
    }
    file write `fh' "</tbody></table>" _n

    file write `fh' "<footer>Generated by <strong>ardlflex</strong> for Stata. Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana).</footer></body></html>" _n
    file close `fh'

    di as txt "(executive HTML report written to " as res `"`using'"' as txt ")"
end
