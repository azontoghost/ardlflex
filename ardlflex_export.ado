*! ardlflex_export.ado -- Publication-Quality Table Exporter for ardlflex
*! Exports Long-Run, Short-Run & Full Diagnostics to LaTeX (booktabs), RTF (Word), Markdown, or CSV
*! Version 1.0.0

program define ardlflex_export
    version 16.0

    syntax [namelist] using/ [, ///
        Format(string) ///
        Title(string) ///
        Dec(integer 4) ///
        REPlace ]

    /* Multi-model side-by-side comparison mode if namelist is provided */
    if "`namelist'" != "" {
        _ardlflex_export_multi `namelist' using `"`using'"', format(`format') title(`"`title'"') dec(`dec') `replace'
        exit
    }

    if "`e(cmd)'" != "ardlflex" {
        di as err "last estimates not found or not from {cmd:ardlflex}"
        exit 301
    }

    /* Auto-detect format from file extension if not specified */
    if "`format'" == "" {
        local low_fn = lower(`"`using'"')
        if regexm("`low_fn'", "\.tex$")      local format "tex"
        else if regexm("`low_fn'", "\.md$")  local format "md"
        else if regexm("`low_fn'", "\.csv$") local format "csv"
        else if regexm("`low_fn'", "\.(rtf|doc)$") local format "rtf"
        else local format "tex"
    }
    local format = lower(strtrim("`format'"))
    if !inlist("`format'", "tex", "md", "csv", "rtf") {
        di as err "option {cmd:format()} must be {cmd:tex}, {cmd:md}, {cmd:csv}, or {cmd:rtf}"
        exit 198
    }

    if `"`title'"' == "" {
        local title `"ardlflex Estimation Results: `e(depvar)' (`e(model_type)')"'
    }

    tempname b V th th_se fh
    matrix `b' = e(b)
    matrix `V' = e(V)
    local bnames : colnames `b'
    local kb = colsof(`b')

    local has_th = 0
    capture confirm matrix e(theta)
    if _rc == 0 {
        local has_th = 1
        matrix `th'    = e(theta)
        matrix `th_se' = e(theta_se)
        local tnames : colnames `th'
        local kt = colsof(`th')
    }

    local fmt "%9.`dec'f"
    file open `fh' using `"`using'"', write `replace'

    /* ========================================================================
       FORMAT 1: LaTeX (booktabs publication table)
       ======================================================================== */
    if "`format'" == "tex" {
        file write `fh' "\begin{table}[htbp]\centering" _n
        file write `fh' "\caption{`title'}" _n
        file write `fh' "\begin{tabular}{lccc}" _n
        file write `fh' "\toprule" _n
        file write `fh' "Parameter & Coef. & Std. Err. & $p$-value \\" _n
        file write `fh' "\midrule" _n

        if `has_th' == 1 {
            file write `fh' "\multicolumn{4}{l}{\textit{Panel A: Long-Run Equilibrium \& Error Correction}} \\" _n
            _ardlflex_exp_stars `=e(phi)' `=e(phi_se)'
            local st_phi "`r(stars)'"
            local pv_phi = r(pval)
            file write `fh' "EC Speed ($\phi$) & " `fmt' (e(phi)) "`st_phi' & (" `fmt' (e(phi_se)) ") & " %6.4f (`pv_phi') " \\" _n
            forvalues k = 1/`kt' {
                local vn : word `k' of `tnames'
                local vn_tex = subinstr("`vn'", "_", "\_", .)
                local c = `th'[1, `k']
                local s = `th_se'[1, `k']
                _ardlflex_exp_stars `c' `s'
                file write `fh' "LR: `vn_tex' & " `fmt' (`c') "`r(stars)' & (" `fmt' (`s') ") & " %6.4f (r(pval)) " \\" _n
            }
            file write `fh' "\midrule" _n
        }

        file write `fh' "\multicolumn{4}{l}{\textit{Panel B: Short-Run ARDL Dynamics}} \\" _n
        forvalues j = 1/`kb' {
            local vn : word `j' of `bnames'
            local vn_tex = subinstr("`vn'", "_", "\_", .)
            local c = `b'[1, `j']
            local s = sqrt(`V'[`j', `j'])
            _ardlflex_exp_stars `c' `s'
            file write `fh' "`vn_tex' & " `fmt' (`c') "`r(stars)' & (" `fmt' (`s') ") & " %6.4f (r(pval)) " \\" _n
        }

        file write `fh' "\midrule" _n
        file write `fh' "\multicolumn{4}{l}{\textit{Panel C: Model Diagnostics}} \\" _n
        file write `fh' "Observations & \multicolumn{3}{c}{" %9.0fc (e(N)) "} \\" _n
        if e(N_g) > 1 {
            file write `fh' "Panel Groups & \multicolumn{3}{c}{" %9.0fc (e(N_g)) "} \\" _n
        }
        file write `fh' "$R^2$ / RMSE & \multicolumn{3}{c}{" %6.4f (e(r2)) " / " %6.4f (e(rmse)) "} \\" _n
        if `has_th' == 1 {
            file write `fh' "Bounds Wald $F$ & \multicolumn{3}{c}{" %8.3f (e(bounds_F)) "} \\" _n
            file write `fh' "Half-Life (periods) & \multicolumn{3}{c}{" %6.2f (e(halflife)) "} \\" _n
        }
        if !missing(e(iv_F)) {
            file write `fh' "Panel IV First-Stage $F$ & \multicolumn{3}{c}{" %8.3f (e(iv_F)) "} \\" _n
        }
        if !missing(e(iv_J)) {
            file write `fh' "Overidentification $J$ ($p$) & \multicolumn{3}{c}{" %7.3f (e(iv_J)) " (" %5.3f (e(iv_Jp)) ")} \\" _n
        }
        file write `fh' "\bottomrule" _n
        file write `fh' "\multicolumn{4}{l}{\footnotesize Notes: $^{***}p<0.01$, $^{**}p<0.05$, $^{*}p<0.10$. VCE: `e(vce)'; Gap mode: `e(gapmode)'.}" _n
        file write `fh' "\end{tabular}" _n
        file write `fh' "\end{table}" _n
    }

    /* ========================================================================
       FORMAT 2: Markdown Table
       ======================================================================== */
    else if "`format'" == "md" {
        file write `fh' "### `title'" _n _n
        file write `fh' "| Section | Parameter | Coef. | Std. Err. | p-value |" _n
        file write `fh' "| :--- | :--- | ---: | ---: | ---: |" _n
        if `has_th' == 1 {
            _ardlflex_exp_stars `=e(phi)' `=e(phi_se)'
            file write `fh' "| Long-Run | EC Speed (phi) | " `fmt' (e(phi)) "`r(stars)' | (" `fmt' (e(phi_se)) ") | " %6.4f (r(pval)) " |" _n
            forvalues k = 1/`kt' {
                local vn : word `k' of `tnames'
                local c = `th'[1, `k']
                local s = `th_se'[1, `k']
                _ardlflex_exp_stars `c' `s'
                file write `fh' "| Long-Run | `vn' | " `fmt' (`c') "`r(stars)' | (" `fmt' (`s') ") | " %6.4f (r(pval)) " |" _n
            }
        }
        forvalues j = 1/`kb' {
            local vn : word `j' of `bnames'
            local c = `b'[1, `j']
            local s = sqrt(`V'[`j', `j'])
            _ardlflex_exp_stars `c' `s'
            file write `fh' "| Short-Run | `vn' | " `fmt' (`c') "`r(stars)' | (" `fmt' (`s') ") | " %6.4f (r(pval)) " |" _n
        }
        file write `fh' _n "*Diagnostics:* N = " %9.0f (e(N)) ", R2 = " %6.4f (e(r2)) ", RMSE = " %6.4f (e(rmse))
        if `has_th' == 1 {
            file write `fh' ", Bounds F = " %7.3f (e(bounds_F)) ", Half-life = " %6.2f (e(halflife))
        }
        if !missing(e(iv_F)) {
            file write `fh' ", IV First-stage F = " %7.3f (e(iv_F))
        }
        file write `fh' ". *** p<0.01, ** p<0.05, * p<0.10." _n
    }

    /* ========================================================================
       FORMAT 3: CSV
       ======================================================================== */
    else if "`format'" == "csv" {
        file write `fh' "section,parameter,coef,se,z,pvalue,stars" _n
        if `has_th' == 1 {
            _ardlflex_exp_stars `=e(phi)' `=e(phi_se)'
            file write `fh' "long_run,phi," `fmt' (e(phi)) "," `fmt' (e(phi_se)) "," %8.4f (r(z)) "," %6.4f (r(pval)) ",`r(stars)'" _n
            forvalues k = 1/`kt' {
                local vn : word `k' of `tnames'
                local c = `th'[1, `k']
                local s = `th_se'[1, `k']
                _ardlflex_exp_stars `c' `s'
                file write `fh' "long_run,`vn'," `fmt' (`c') "," `fmt' (`s') "," %8.4f (r(z)) "," %6.4f (r(pval)) ",`r(stars)'" _n
            }
        }
        forvalues j = 1/`kb' {
            local vn : word `j' of `bnames'
            local c = `b'[1, `j']
            local s = sqrt(`V'[`j', `j'])
            _ardlflex_exp_stars `c' `s'
            file write `fh' "short_run,`vn'," `fmt' (`c') "," `fmt' (`s') "," %8.4f (r(z)) "," %6.4f (r(pval)) ",`r(stars)'" _n
        }
    }

    /* ========================================================================
       FORMAT 4: Word-Compatible RTF
       ======================================================================== */
    else if "`format'" == "rtf" {
        file write `fh' "{\rtf1\ansi\deff0 {\fonttbl {\f0 Times New Roman;}}" _n
        file write `fh' "\f0\fs22\b `title'\b0\par\par" _n
        file write `fh' "\trowd\trgaph108\cellx3400\cellx5300\cellx7200\cellx9000" _n
        file write `fh' "\intbl \b Parameter\b0\cell \b Coef.\b0\cell \b Std. Err.\b0\cell \b p-value\b0\cell\row" _n
        if `has_th' == 1 {
            file write `fh' "\trowd\trgaph108\cellx9000" _n
            file write `fh' "\intbl \b\i Panel A: Long-Run Equilibrium & Error Correction\i0\b0\cell\row" _n
            _ardlflex_exp_stars `=e(phi)' `=e(phi_se)'
            file write `fh' "\trowd\trgaph108\cellx3400\cellx5300\cellx7200\cellx9000" _n
            file write `fh' "\intbl EC Speed (phi)\cell " `fmt' (e(phi)) "`r(stars)'\cell (" `fmt' (e(phi_se)) ")\cell " %6.4f (r(pval)) "\cell\row" _n
            forvalues k = 1/`kt' {
                local vn : word `k' of `tnames'
                local c = `th'[1, `k']
                local s = `th_se'[1, `k']
                _ardlflex_exp_stars `c' `s'
                file write `fh' "\trowd\trgaph108\cellx3400\cellx5300\cellx7200\cellx9000" _n
                file write `fh' "\intbl LR: `vn'\cell " `fmt' (`c') "`r(stars)'\cell (" `fmt' (`s') ")\cell " %6.4f (r(pval)) "\cell\row" _n
            }
        }
        file write `fh' "\trowd\trgaph108\cellx9000" _n
        file write `fh' "\intbl \b\i Panel B: Short-Run ARDL Dynamics\i0\b0\cell\row" _n
        forvalues j = 1/`kb' {
            local vn : word `j' of `bnames'
            local c = `b'[1, `j']
            local s = sqrt(`V'[`j', `j'])
            _ardlflex_exp_stars `c' `s'
            file write `fh' "\trowd\trgaph108\cellx3400\cellx5300\cellx7200\cellx9000" _n
            file write `fh' "\intbl `vn'\cell " `fmt' (`c') "`r(stars)'\cell (" `fmt' (`s') ")\cell " %6.4f (r(pval)) "\cell\row" _n
        }
        file write `fh' "\trowd\trgaph108\cellx9000" _n
        file write `fh' "\intbl \b\i Panel C: Error-Correction & Model Diagnostics\i0\b0\cell\row" _n
        file write `fh' "\trowd\trgaph108\cellx3400\cellx9000" _n
        file write `fh' "\intbl Observations\cell " %9.0fc (e(N)) "\cell\row" _n
        if e(N_g) > 1 {
            file write `fh' "\trowd\trgaph108\cellx3400\cellx9000" _n
            file write `fh' "\intbl Panel Groups\cell " %9.0fc (e(N_g)) "\cell\row" _n
        }
        file write `fh' "\trowd\trgaph108\cellx3400\cellx9000" _n
        file write `fh' "\intbl R-squared / RMSE\cell " %6.4f (e(r2)) " / " %6.4f (e(rmse)) "\cell\row" _n
        if `has_th' == 1 {
            file write `fh' "\trowd\trgaph108\cellx3400\cellx9000" _n
            file write `fh' "\intbl Bounds Wald F\cell " %8.3f (e(bounds_F)) "\cell\row" _n
            file write `fh' "\trowd\trgaph108\cellx3400\cellx9000" _n
            file write `fh' "\intbl Half-Life (periods)\cell " %6.2f (e(halflife)) "\cell\row" _n
            file write `fh' "\trowd\trgaph108\cellx3400\cellx9000" _n
            file write `fh' "\intbl Spectral Radius\cell " %6.4f (e(spec_rad)) "\cell\row" _n
        }
        if !missing(e(iv_F)) {
            file write `fh' "\trowd\trgaph108\cellx3400\cellx9000" _n
            file write `fh' "\intbl Panel IV First-Stage F\cell " %8.3f (e(iv_F)) "\cell\row" _n
        }
        if !missing(e(iv_J)) {
            file write `fh' "\trowd\trgaph108\cellx3400\cellx9000" _n
            file write `fh' "\intbl Overidentification J (p)\cell " %7.3f (e(iv_J)) " (" %5.3f (e(iv_Jp)) ")\cell\row" _n
        }
        file write `fh' "\par\fs18 Notes: *** p<0.01, ** p<0.05, * p<0.10. VCE: `e(vce)'; Gap mode: `e(gapmode)'.\par}" _n
    }

    file close `fh'
    di as txt "(publication table exported to " as res `"`using'"' as txt " in " as res "`format'" as txt " format)"
end

program define _ardlflex_exp_stars, rclass
    args c s
    local zv = cond(`s' > 0 & !missing(`s'), `c' / `s', .)
    local pv = cond(!missing(`zv'), 2 * normal(-abs(`zv')), .)
    local st ""
    if !missing(`pv') {
        if `pv' < 0.01      local st "***"
        else if `pv' < 0.05 local st "**"
        else if `pv' < 0.10 local st "*"
    }
    return scalar z     = `zv'
    return scalar pval  = `pv'
    return local  stars "`st'"
end

/* ============================================================================
   MULTI-MODEL SIDE-BY-SIDE COMPARISON TABLE EXPORTER (LaTeX / MD / CSV / RTF)
   ============================================================================ */
program define _ardlflex_export_multi
    syntax namelist using/ [, Format(string) Title(string) Dec(integer 4) REPlace]

    if "`format'" == "" {
        local low_fn = lower(`"`using'"')
        if regexm("`low_fn'", "\.tex$")      local format "tex"
        else if regexm("`low_fn'", "\.md$")  local format "md"
        else if regexm("`low_fn'", "\.csv$") local format "csv"
        else if regexm("`low_fn'", "\.(rtf|doc)$") local format "rtf"
        else local format "tex"
    }
    local format = lower(strtrim("`format'"))
    if `"`title'"' == "" local title "ardlflex Multi-Model Comparison Table"

    local nmod : word count `namelist'
    tempname est_orig fh
    capture quietly _estimates hold `est_orig', copy

    /* Collect union of long-run parameter names across all models */
    local all_lr ""
    local m_idx = 0
    foreach m of local namelist {
        local ++m_idx
        quietly estimates restore `m'
        local m_type_`m_idx' "`e(model_type)'"
        local m_N_`m_idx'    = e(N)
        local m_r2_`m_idx'   = e(r2)
        local m_phi_`m_idx'  = e(phi)
        local m_phis_`m_idx' = e(phi_se)
        local m_bf_`m_idx'   = e(bounds_F)
        local m_hl_`m_idx'   = e(halflife)
        local m_sr_`m_idx'   = e(spec_rad)
        capture confirm matrix e(theta)
        if _rc == 0 {
            local cns : colnames e(theta)
            foreach cn of local cns {
                local in_u : list cn in all_lr
                if !`in_u' local all_lr "`all_lr' `cn'"
            }
            tempname th_`m_idx' se_`m_idx'
            matrix `th_`m_idx'' = e(theta)
            matrix `se_`m_idx'' = e(theta_se)
        }
    }
    local all_lr = strtrim("`all_lr'")
    local fmt "%9.`dec'f"

    file open `fh' using `"`using'"', write `replace'

    if "`format'" == "tex" {
        local colspec "l"
        forvalues j = 1/`nmod' {
            local colspec "`colspec'c"
        }
        file write `fh' "\begin{table}[htbp]\centering" _n
        file write `fh' "\caption{`title'}" _n
        file write `fh' "\begin{tabular}{`colspec'}" _n
        file write `fh' "\toprule" _n
        file write `fh' "Long-Run Parameter"
        forvalues j = 1/`nmod' {
            local mn : word `j' of `namelist'
            file write `fh' " & (`j') `mn'"
        }
        file write `fh' " \\" _n "\midrule" _n

        /* EC Speed phi */
        file write `fh' "EC Speed ($\phi$)"
        forvalues j = 1/`nmod' {
            _ardlflex_exp_stars `m_phi_`j'' `m_phis_`j''
            file write `fh' " & " `fmt' (`m_phi_`j'') "`r(stars)'"
        }
        file write `fh' " \\" _n
        file write `fh' " "
        forvalues j = 1/`nmod' {
            file write `fh' " & (" `fmt' (`m_phis_`j'') ")"
        }
        file write `fh' " \\" _n

        foreach v of local all_lr {
            local v_tex = subinstr("`v'", "_", "\_", .)
            file write `fh' "LR: `v_tex'"
            forvalues j = 1/`nmod' {
                local cns : colnames `th_`j''
                local pos : list posof "`v'" in cns
                if `pos' > 0 {
                    local c = `th_`j''[1, `pos']
                    local s = `se_`j''[1, `pos']
                    _ardlflex_exp_stars `c' `s'
                    file write `fh' " & " `fmt' (`c') "`r(stars)'"
                }
                else file write `fh' " & --"
            }
            file write `fh' " \\" _n " "
            forvalues j = 1/`nmod' {
                local cns : colnames `th_`j''
                local pos : list posof "`v'" in cns
                if `pos' > 0 {
                    local s = `se_`j''[1, `pos']
                    file write `fh' " & (" `fmt' (`s') ")"
                }
                else file write `fh' " & "
            }
            file write `fh' " \\" _n
        }
        file write `fh' "\midrule" _n
        file write `fh' "Observations"
        forvalues j = 1/`nmod' {
            file write `fh' " & " %9.0fc (`m_N_`j'')
        }
        file write `fh' " \\" _n "$R^2$"
        forvalues j = 1/`nmod' {
            file write `fh' " & " %6.4f (`m_r2_`j'')
        }
        file write `fh' " \\" _n "Bounds $F$"
        forvalues j = 1/`nmod' {
            file write `fh' " & " %7.2f (`m_bf_`j'')
        }
        file write `fh' " \\" _n "\bottomrule" _n "\end{tabular}" _n "\end{table}" _n
    }
    else if "`format'" == "rtf" {
        local c0 = 3200
        local cw = 1800
        local rdef "\trowd\trgaph108\cellx`c0'"
        forvalues j = 1/`nmod' {
            local cx = `c0' + `j' * `cw'
            local rdef "`rdef'\cellx`cx'"
        }

        file write `fh' "{\rtf1\ansi\deff0 {\fonttbl {\f0 Times New Roman;}}" _n
        file write `fh' "\f0\fs22\b `title'\b0\par\par" _n
        file write `fh' "`rdef'" _n
        file write `fh' "\intbl \b Long-Run Parameter\b0\cell"
        forvalues j = 1/`nmod' {
            local mn : word `j' of `namelist'
            file write `fh' " \b (`j') `mn'\b0\cell"
        }
        file write `fh' "\row" _n

        /* EC Speed phi + SE */
        file write `fh' "`rdef'" _n
        file write `fh' "\intbl EC Speed (phi)\cell"
        forvalues j = 1/`nmod' {
            _ardlflex_exp_stars `m_phi_`j'' `m_phis_`j''
            file write `fh' " " `fmt' (`m_phi_`j'') "`r(stars)'\cell"
        }
        file write `fh' "\row" _n
        file write `fh' "`rdef'" _n
        file write `fh' "\intbl \cell"
        forvalues j = 1/`nmod' {
            file write `fh' " (" `fmt' (`m_phis_`j'') ")\cell"
        }
        file write `fh' "\row" _n

        foreach v of local all_lr {
            file write `fh' "`rdef'" _n
            file write `fh' "\intbl LR: `v'\cell"
            forvalues j = 1/`nmod' {
                local cns : colnames `th_`j''
                local pos : list posof "`v'" in cns
                if `pos' > 0 {
                    local c = `th_`j''[1, `pos']
                    local s = `se_`j''[1, `pos']
                    _ardlflex_exp_stars `c' `s'
                    file write `fh' " " `fmt' (`c') "`r(stars)'\cell"
                }
                else file write `fh' " --\cell"
            }
            file write `fh' "\row" _n
            file write `fh' "`rdef'" _n
            file write `fh' "\intbl \cell"
            forvalues j = 1/`nmod' {
                local cns : colnames `th_`j''
                local pos : list posof "`v'" in cns
                if `pos' > 0 {
                    local s = `se_`j''[1, `pos']
                    file write `fh' " (" `fmt' (`s') ")\cell"
                }
                else file write `fh' " \cell"
            }
            file write `fh' "\row" _n
        }

        /* Diagnostics rows */
        file write `fh' "`rdef'" _n
        file write `fh' "\intbl \b Observations\b0\cell"
        forvalues j = 1/`nmod' {
            file write `fh' " " %9.0fc (`m_N_`j'') "\cell"
        }
        file write `fh' "\row" _n
        file write `fh' "`rdef'" _n
        file write `fh' "\intbl \b R-squared\b0\cell"
        forvalues j = 1/`nmod' {
            file write `fh' " " %6.4f (`m_r2_`j'') "\cell"
        }
        file write `fh' "\row" _n
        file write `fh' "`rdef'" _n
        file write `fh' "\intbl \b Bounds F\b0\cell"
        forvalues j = 1/`nmod' {
            file write `fh' " " %7.2f (`m_bf_`j'') "\cell"
        }
        file write `fh' "\row" _n
        file write `fh' "`rdef'" _n
        file write `fh' "\intbl \b Half-Life (periods)\b0\cell"
        forvalues j = 1/`nmod' {
            file write `fh' " " %6.2f (`m_hl_`j'') "\cell"
        }
        file write `fh' "\row" _n
        file write `fh' "`rdef'" _n
        file write `fh' "\intbl \b Spectral Radius\b0\cell"
        forvalues j = 1/`nmod' {
            file write `fh' " " %6.4f (`m_sr_`j'') "\cell"
        }
        file write `fh' "\row" _n
        file write `fh' "\par\fs18 Notes: *** p<0.01, ** p<0.05, * p<0.10.\par}" _n
    }
    else {
        /* Markdown / CSV clean comparison table */
        local sep = cond("`format'" == "csv", ",", " | ")
        if "`format'" == "md" file write `fh' "### `title'" _n _n "| Parameter"
        else file write `fh' "parameter"
        forvalues j = 1/`nmod' {
            local mn : word `j' of `namelist'
            file write `fh' "`sep'`mn'"
        }
        if "`format'" == "md" {
            file write `fh' " |" _n "| :---"
            forvalues j = 1/`nmod' {
                file write `fh' " | ---: "
            }
            file write `fh' "|" _n
        }
        else file write `fh' _n

        if "`format'" == "md" file write `fh' "| EC Speed (phi)"
        else file write `fh' "phi"
        forvalues j = 1/`nmod' {
            _ardlflex_exp_stars `m_phi_`j'' `m_phis_`j''
            file write `fh' "`sep'" `fmt' (`m_phi_`j'') "`r(stars)'"
        }
        if "`format'" == "md" file write `fh' " |" _n
        else file write `fh' _n

        foreach v of local all_lr {
            if "`format'" == "md" file write `fh' "| LR: `v'"
            else file write `fh' "LR_`v'"
            forvalues j = 1/`nmod' {
                local cns : colnames `th_`j''
                local pos : list posof "`v'" in cns
                if `pos' > 0 {
                    local c = `th_`j''[1, `pos']
                    local s = `se_`j''[1, `pos']
                    _ardlflex_exp_stars `c' `s'
                    file write `fh' "`sep'" `fmt' (`c') "`r(stars)'"
                }
                else file write `fh' "`sep'--"
            }
            if "`format'" == "md" file write `fh' " |" _n
            else file write `fh' _n
        }
    }

    file close `fh'
    capture quietly _estimates unhold `est_orig'
    di as txt "(multi-model comparison table exported to " as res `"`using'"' as txt " in " as res "`format'" as txt " format)"
end
