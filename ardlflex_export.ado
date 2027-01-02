*! ardlflex_export.ado -- Publication-Quality Table Exporter for ardlflex
*! Exports Long-Run, Short-Run & Full Diagnostics to LaTeX (booktabs), RTF (Word), Markdown, or CSV
*! Version 1.0.0

program define ardlflex_export
    version 16.0

    syntax [namelist] using/ [, ///
        Format(string) ///
        Title(string) ///
        Dec(integer 4) ///
        REPlace ///
        APPend ///
        LRonly ///
        SIDEway ///
        PValue ]

    if "`replace'" != "" & "`append'" != "" {
        di as err "options {cmd:replace} and {cmd:append} may not be combined"
        exit 198
    }

    /* Multi-model side-by-side comparison mode if namelist is provided */
    if "`namelist'" != "" {
        _ardlflex_export_multi `namelist' using `"`using'"', format(`format') title(`"`title'"') dec(`dec') `replace' `append' `lronly' `sideway' `pvalue'
        exit
    }

    if !inlist("`e(cmd)'", "ardlflex", "ardlflex_postlr") {
        di as err "last estimates not found or not from {cmd:ardlflex}"
        exit 301
    }

    /* Auto-detect format from file extension if not specified */
    if "`format'" == "" {
        local low_fn = lower(`"`using'"')
        if regexm("`low_fn'", "\.tex$")           local format "tex"
        else if regexm("`low_fn'", "\.md$")       local format "md"
        else if regexm("`low_fn'", "\.csv$")      local format "csv"
        else if regexm("`low_fn'", "\.docx$")     local format "docx"
        else if regexm("`low_fn'", "\.(rtf|doc)$") local format "rtf"
        else local format "tex"
    }
    local format = lower(strtrim("`format'"))
    if !inlist("`format'", "tex", "md", "csv", "rtf", "docx") {
        di as err "option {cmd:format()} must be {cmd:tex}, {cmd:md}, {cmd:csv}, {cmd:rtf}, or {cmd:docx}"
        exit 198
    }

    if "`format'" == "rtf" & "`append'" != "" {
        di as err "option {cmd:append} is not supported for .rtf/.doc files; use {cmd:.docx} (native Word) with {cmd:append} or {cmd:ardlflex_export m1 m2 using ...} for side-by-side comparison"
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
    if "`format'" != "docx" {
        file open `fh' using `"`using'"', write `replace' `append'
        if "`append'" != "" {
            file write `fh' _n
        }
    }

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
       FORMAT 4: Word-Compatible RTF (LaTeX booktabs typography)
       ======================================================================== */
    else if "`format'" == "rtf" {
        local rpad "\trkeep\trqc\trpaddl110\trpaddr110\trpaddt65\trpaddb65\trpaddfl3\trpaddfr3\trpaddft3\trpaddfb3"
        local rtop "\clbrdrt\brdrs\brdrw24\brdrcf1"
        local rmid "\clbrdrb\brdrs\brdrw12\brdrcf1"
        local rbot "\clbrdrb\brdrs\brdrw24\brdrcf1"
        local rsub "\clcbpat3\clbrdrt\brdrs\brdrw8\brdrcf4\clbrdrb\brdrs\brdrw8\brdrcf4"

        file write `fh' "{\rtf1\ansi\deff0\nouicompat" _n
        file write `fh' "{\fonttbl{\f0\froman\fcharset0 Times New Roman;}}" _n
        file write `fh' "{\colortbl;\red20\green24\blue31;\red100\green116\blue139;\red244\green246\blue249;\red180\green188\blue200;}" _n
        file write `fh' "\paperw11906\paperh16838\margl1440\margr1440\margt1440\margb1440" _n
        file write `fh' "\pard\plain\f0\fs23\b\cf1\keepn\sa120 `title'\b0\par" _n

        /* Header row: heavy top rule + crisp midrule */
        file write `fh' "\trowd\trgaph108`rpad'`rtop'`rmid'\cellx3600`rtop'`rmid'\cellx5400`rtop'`rmid'\cellx7200`rtop'`rmid'\cellx9000" _n
        file write `fh' "\pard\intbl\f0\fs20\cf1\ql\b Parameter\b0\cell\qr\b Coef.\b0\cell\qr\b Std. Err.\b0\cell\qr\b {\i p}-value\b0\cell\row" _n

        if `has_th' == 1 {
            file write `fh' "\trowd\trgaph108`rpad'`rsub'\cellx9000" _n
            file write `fh' "\pard\intbl\f0\fs20\cf1\ql{\b\i Panel A: Long-Run Equilibrium & Error Correction}\cell\row" _n
            _ardlflex_exp_stars `=e(phi)' `=e(phi_se)'
            local c_s = strtrim(string(e(phi), "`fmt'"))
            local s_s = strtrim(string(e(phi_se), "`fmt'"))
            local p_s = strtrim(string(r(pval), "%6.4f"))
            file write `fh' "\trowd\trgaph108`rpad'\cellx3600\cellx5400\cellx7200\cellx9000" _n
            file write `fh' "\pard\intbl\f0\fs20\cf1\ql\li160 EC Speed (\u966?)\cell\qr `c_s'`r(rtf_stars)'\cell\qr (`s_s')\cell\qr `p_s'\cell\row" _n
            forvalues k = 1/`kt' {
                local vn : word `k' of `tnames'
                local c = `th'[1, `k']
                local s = `th_se'[1, `k']
                _ardlflex_exp_stars `c' `s'
                local c_s = strtrim(string(`c', "`fmt'"))
                local s_s = strtrim(string(`s', "`fmt'"))
                local p_s = strtrim(string(r(pval), "%6.4f"))
                file write `fh' "\trowd\trgaph108`rpad'\cellx3600\cellx5400\cellx7200\cellx9000" _n
                file write `fh' "\pard\intbl\f0\fs20\cf1\ql\li160 LR: `vn'\cell\qr `c_s'`r(rtf_stars)'\cell\qr (`s_s')\cell\qr `p_s'\cell\row" _n
            }
        }

        file write `fh' "\trowd\trgaph108`rpad'`rsub'\cellx9000" _n
        file write `fh' "\pard\intbl\f0\fs20\cf1\ql{\b\i Panel B: Short-Run ARDL Dynamics}\cell\row" _n
        forvalues j = 1/`kb' {
            local vn : word `j' of `bnames'
            local vn_disp "`vn'"
            if "`vn'" == "_cons" local vn_disp "Intercept"
            local c = `b'[1, `j']
            local s = sqrt(`V'[`j', `j'])
            _ardlflex_exp_stars `c' `s'
            local c_s = strtrim(string(`c', "`fmt'"))
            local s_s = strtrim(string(`s', "`fmt'"))
            local p_s = strtrim(string(r(pval), "%6.4f"))
            file write `fh' "\trowd\trgaph108`rpad'\cellx3600\cellx5400\cellx7200\cellx9000" _n
            file write `fh' "\pard\intbl\f0\fs20\cf1\ql\li160 `vn_disp'\cell\qr `c_s'`r(rtf_stars)'\cell\qr (`s_s')\cell\qr `p_s'\cell\row" _n
        }

        file write `fh' "\trowd\trgaph108`rpad'`rsub'\cellx9000" _n
        file write `fh' "\pard\intbl\f0\fs20\cf1\ql{\b\i Panel C: Error-Correction & Model Diagnostics}\cell\row" _n

        /* Collect diagnostic rows so heavy bottom rule lands cleanly on the very last row */
        local ndiag = 0
        local ++ndiag
        local dl_`ndiag' "Observations"
        local dv_`ndiag' = strtrim(string(e(N), "%12.0fc"))
        if e(N_g) > 1 {
            local ++ndiag
            local dl_`ndiag' "Panel Groups"
            local dv_`ndiag' = strtrim(string(e(N_g), "%12.0fc"))
        }
        local ++ndiag
        local dl_`ndiag' "R{\super 2} / RMSE"
        local dv_`ndiag' = strtrim(string(e(r2), "%6.4f")) + " / " + strtrim(string(e(rmse), "%6.4f"))
        if `has_th' == 1 {
            local ++ndiag
            local dl_`ndiag' "Bounds Wald {\i F}"
            local dv_`ndiag' = strtrim(string(e(bounds_F), "%9.3f"))
            local ++ndiag
            local dl_`ndiag' "Half-Life (periods)"
            local dv_`ndiag' = strtrim(string(e(halflife), "%8.2f"))
            local ++ndiag
            local dl_`ndiag' "Spectral Radius"
            local dv_`ndiag' = strtrim(string(e(spec_rad), "%8.4f"))
        }
        if !missing(e(iv_F)) {
            local ++ndiag
            local dl_`ndiag' "Panel IV First-Stage {\i F}"
            local dv_`ndiag' = strtrim(string(e(iv_F), "%9.3f"))
        }
        if !missing(e(iv_J)) {
            local ++ndiag
            local dl_`ndiag' "Overidentification {\i J} ({\i p})"
            local dv_`ndiag' = strtrim(string(e(iv_J), "%8.3f")) + " (" + strtrim(string(e(iv_Jp), "%5.3f")) + ")"
        }

        forvalues di_i = 1/`ndiag' {
            local b_edge ""
            if `di_i' == `ndiag' local b_edge "`rbot'"
            file write `fh' "\trowd\trgaph108`rpad'`b_edge'\cellx3600`b_edge'\cellx9000" _n
            file write `fh' "\pard\intbl\f0\fs20\cf1\ql\li160 `dl_`di_i''\cell\qr `dv_`di_i''\cell\row" _n
        }

        file write `fh' "\pard\plain\f0\fs18\cf2\sb100\sa120 {\i Notes:} Standard errors in parentheses. {\super ***}{\i p} < 0.01, {\super **}{\i p} < 0.05, {\super *}{\i p} < 0.10. VCE: `e(vce)'; Gap mode: `e(gapmode)'.\par}" _n
    }

    /* ========================================================================
       FORMAT 5: Native Microsoft Word (.docx via putdocx)
       ======================================================================== */
    else if "`format'" == "docx" {
        /* Collect Panel C diagnostics first so exact row count is known */
        local ndiag = 0
        local ++ndiag
        local dl_`ndiag' "Observations"
        local dv_`ndiag' = strtrim(string(e(N), "%12.0fc"))
        if !missing(e(N_g)) & e(N_g) > 1 {
            local ++ndiag
            local dl_`ndiag' "Panel Groups"
            local dv_`ndiag' = strtrim(string(e(N_g), "%12.0fc"))
        }
        local ++ndiag
        local dl_`ndiag' "R-squared / RMSE"
        local dv_`ndiag' = strtrim(string(e(r2), "%6.4f")) + " / " + strtrim(string(e(rmse), "%6.4f"))
        if `has_th' == 1 {
            local ++ndiag
            local dl_`ndiag' "Bounds Wald F"
            local dv_`ndiag' = strtrim(string(e(bounds_F), "%9.3f"))
            local ++ndiag
            local dl_`ndiag' "Half-Life (periods)"
            local dv_`ndiag' = strtrim(string(e(halflife), "%8.2f"))
            local ++ndiag
            local dl_`ndiag' "Spectral Radius"
            local dv_`ndiag' = strtrim(string(e(spec_rad), "%8.4f"))
        }
        if !missing(e(iv_F)) {
            local ++ndiag
            local dl_`ndiag' "Panel IV First-Stage F"
            local dv_`ndiag' = strtrim(string(e(iv_F), "%9.3f"))
        }
        if !missing(e(iv_J)) {
            local ++ndiag
            local dl_`ndiag' "Overidentification J (p)"
            local dv_`ndiag' = strtrim(string(e(iv_J), "%8.3f")) + " (" + strtrim(string(e(iv_Jp), "%5.3f")) + ")"
        }

        local nrows = 1 + (cond(`has_th' == 1, 2 + `kt', 0)) + (1 + `kb') + (1 + `ndiag')

        capture putdocx clear
        putdocx begin, pagesize(A4) font("Times New Roman", 10)
        if "`append'" != "" {
            putdocx paragraph, spacing(before, 14) spacing(after, 6)
        }
        else {
            putdocx paragraph, spacing(after, 6)
        }
        putdocx text (`"`title'"'), bold font("Times New Roman", 11.5)

        putdocx table tbl = (`nrows', 4), border(all, nil) width(100%)

        /* Header row */
        local r = 1
        putdocx table tbl(`r', 1) = ("Parameter"), bold
        putdocx table tbl(`r', 2) = ("Coef."), bold halign(right)
        putdocx table tbl(`r', 3) = ("Std. Err."), bold halign(right)
        putdocx table tbl(`r', 4) = ("p-value"), bold halign(right)
        putdocx table tbl(`r', .), border(top, single, 14181F, 1.5pt) border(bottom, single, 14181F, 0.75pt)

        /* Panel A */
        if `has_th' == 1 {
            local ++r
            putdocx table tbl(`r', 1) = ("Panel A: Long-Run Equilibrium & Error Correction"), colspan(4) bold italic shading(F4F6F9)
            putdocx table tbl(`r', 1), border(top, single, B4BCC8, 0.5pt) border(bottom, single, B4BCC8, 0.5pt)

            local ++r
            _ardlflex_exp_stars `=e(phi)' `=e(phi_se)'
            local c_s = strtrim(string(e(phi), "`fmt'"))
            local s_s = strtrim(string(e(phi_se), "`fmt'"))
            local p_s = strtrim(string(r(pval), "%6.4f"))
            putdocx table tbl(`r', 1) = ("  EC Speed (" + uchar(966) + ")")
            putdocx table tbl(`r', 2) = ("`c_s'`r(stars)'"), halign(right)
            putdocx table tbl(`r', 3) = ("(`s_s')"), halign(right)
            putdocx table tbl(`r', 4) = ("`p_s'"), halign(right)

            forvalues k = 1/`kt' {
                local ++r
                local vn : word `k' of `tnames'
                local c = `th'[1, `k']
                local s = `th_se'[1, `k']
                _ardlflex_exp_stars `c' `s'
                local c_s = strtrim(string(`c', "`fmt'"))
                local s_s = strtrim(string(`s', "`fmt'"))
                local p_s = strtrim(string(r(pval), "%6.4f"))
                putdocx table tbl(`r', 1) = ("  LR: `vn'")
                putdocx table tbl(`r', 2) = ("`c_s'`r(stars)'"), halign(right)
                putdocx table tbl(`r', 3) = ("(`s_s')"), halign(right)
                putdocx table tbl(`r', 4) = ("`p_s'"), halign(right)
            }
        }

        /* Panel B */
        local ++r
        putdocx table tbl(`r', 1) = ("Panel B: Short-Run ARDL Dynamics"), colspan(4) bold italic shading(F4F6F9)
        putdocx table tbl(`r', 1), border(top, single, B4BCC8, 0.5pt) border(bottom, single, B4BCC8, 0.5pt)
        forvalues j = 1/`kb' {
            local ++r
            local vn : word `j' of `bnames'
            local vn_disp "`vn'"
            if "`vn'" == "_cons" local vn_disp "Intercept"
            local c = `b'[1, `j']
            local s = sqrt(`V'[`j', `j'])
            _ardlflex_exp_stars `c' `s'
            local c_s = strtrim(string(`c', "`fmt'"))
            local s_s = strtrim(string(`s', "`fmt'"))
            local p_s = strtrim(string(r(pval), "%6.4f"))
            putdocx table tbl(`r', 1) = ("  `vn_disp'")
            putdocx table tbl(`r', 2) = ("`c_s'`r(stars)'"), halign(right)
            putdocx table tbl(`r', 3) = ("(`s_s')"), halign(right)
            putdocx table tbl(`r', 4) = ("`p_s'"), halign(right)
        }

        /* Panel C */
        local ++r
        putdocx table tbl(`r', 1) = ("Panel C: Error-Correction & Model Diagnostics"), colspan(4) bold italic shading(F4F6F9)
        putdocx table tbl(`r', 1), border(top, single, B4BCC8, 0.5pt) border(bottom, single, B4BCC8, 0.5pt)
        forvalues di_i = 1/`ndiag' {
            local ++r
            putdocx table tbl(`r', 1) = ("  `dl_`di_i''"), colspan(2)
            putdocx table tbl(`r', 2) = ("`dv_`di_i''"), colspan(2) halign(right)
        }
        putdocx table tbl(`nrows', 1), border(bottom, single, 14181F, 1.5pt)
        putdocx table tbl(`nrows', 2), border(bottom, single, 14181F, 1.5pt)

        putdocx paragraph, spacing(before, 4)
        putdocx text ("Notes: "), italic font("Times New Roman", 9)
        putdocx text ("Standard errors in parentheses. *** p < 0.01, ** p < 0.05, * p < 0.10. VCE: `e(vce)'; Gap mode: `e(gapmode)'."), font("Times New Roman", 9)

        putdocx save `"`using'"', `replace' `append'
    }

    if "`format'" != "docx" {
        file close `fh'
    }
    di as txt "(publication table exported to " as res `"`using'"' as txt " in " as res "`format'" as txt " format)"
end

program define _ardlflex_exp_stars, rclass
    args c s
    local zv = cond(`s' > 0 & !missing(`s'), `c' / `s', .)
    local pv = cond(!missing(`zv'), 2 * normal(-abs(`zv')), .)
    local st ""
    local rtf_st ""
    if !missing(`pv') {
        if `pv' < 0.01 {
            local st "***"
            local rtf_st "{\super ***}"
        }
        else if `pv' < 0.05 {
            local st "**"
            local rtf_st "{\super **}"
        }
        else if `pv' < 0.10 {
            local st "*"
            local rtf_st "{\super *}"
        }
    }
    return scalar z         = `zv'
    return scalar pval      = `pv'
    return local  stars     "`st'"
    return local  rtf_stars "`rtf_st'"
end

/* ============================================================================
   MULTI-MODEL SIDE-BY-SIDE COMPARISON TABLE EXPORTER (LaTeX / MD / CSV / RTF)
   ============================================================================ */
program define _ardlflex_export_multi
    syntax namelist using/ [, Format(string) Title(string) Dec(integer 4) REPlace APPend LRonly SIDEway PValue]

    if "`replace'" != "" & "`append'" != "" {
        di as err "options {cmd:replace} and {cmd:append} may not be combined"
        exit 198
    }

    if "`format'" == "" {
        local low_fn = lower(`"`using'"')
        if regexm("`low_fn'", "\.tex$")           local format "tex"
        else if regexm("`low_fn'", "\.md$")       local format "md"
        else if regexm("`low_fn'", "\.csv$")      local format "csv"
        else if regexm("`low_fn'", "\.docx$")     local format "docx"
        else if regexm("`low_fn'", "\.(rtf|doc)$") local format "rtf"
        else local format "tex"
    }
    local format = lower(strtrim("`format'"))
    if !inlist("`format'", "tex", "md", "csv", "rtf", "docx") {
        di as err "option {cmd:format()} must be {cmd:tex}, {cmd:md}, {cmd:csv}, {cmd:rtf}, or {cmd:docx}"
        exit 198
    }
    if "`format'" == "rtf" & "`append'" != "" {
        di as err "option {cmd:append} is not supported for .rtf/.doc files; use {cmd:.docx} (native Word) with {cmd:append} or {cmd:replace}"
        exit 198
    }
    if `"`title'"' == "" local title "ardlflex Multi-Model Comparison Table"

    local nmod : word count `namelist'
    tempname est_orig fh
    capture quietly _estimates hold `est_orig', copy

    /* Collect union of long-run and short-run parameter names across all models */
    local all_lr ""
    local all_sr ""
    local has_cons = 0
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
        tempname b_`m_idx' V_`m_idx'
        matrix `b_`m_idx'' = e(b)
        matrix `V_`m_idx'' = e(V)
        local bcns : colnames e(b)
        foreach bn of local bcns {
            if "`bn'" == "_cons" local has_cons = 1
            else {
                local in_s : list bn in all_sr
                if !`in_s' local all_sr "`all_sr' `bn'"
            }
        }
    }
    if `has_cons' == 1 local all_sr "`all_sr' _cons"
    local all_lr = strtrim("`all_lr'")
    local all_sr = strtrim("`all_sr'")
    local fmt "%9.`dec'f"
    local is_sw = ("`sideway'" != "")
    local is_pv = ("`pvalue'" != "")
    local stat_lbl = cond(`is_pv', "p-val", "Std. Err.")
    local stat_note = cond(`is_pv', "p-values in parentheses.", "Standard errors in parentheses.")

    if "`format'" != "docx" {
        file open `fh' using `"`using'"', write `replace' `append'
        if "`append'" != "" {
            file write `fh' _n
        }
    }

    if "`format'" == "tex" {
        local colspec "l"
        forvalues j = 1/`nmod' {
            if `is_sw' == 1 local colspec "`colspec'cc"
            else local colspec "`colspec'c"
        }
        file write `fh' "\begin{table}[htbp]\centering" _n
        file write `fh' "\caption{`title'}" _n
        file write `fh' "\begin{tabular}{`colspec'}" _n
        file write `fh' "\toprule" _n
        file write `fh' "Parameter"
        forvalues j = 1/`nmod' {
            local mn : word `j' of `namelist'
            _ardlflex_fmt_mname "`mn'"
            if `is_sw' == 1 file write `fh' " & (`j') `r(label)' & `stat_lbl'"
            else file write `fh' " & (`j') `r(label)'"
        }
        file write `fh' " \\" _n "\midrule" _n
        local ncols_tex = cond(`is_sw' == 1, 1 + 2 * `nmod', 1 + `nmod')
        file write `fh' "\multicolumn{`ncols_tex'}{l}{\textit{Panel A: Long-Run Equilibrium \& Error Correction}} \\" _n

        /* EC Speed phi */
        file write `fh' "EC Speed ($\phi$)"
        forvalues j = 1/`nmod' {
            _ardlflex_exp_stars `m_phi_`j'' `m_phis_`j''
            local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`m_phis_`j'', "`fmt'")))
            if `is_sw' == 1 file write `fh' " & " `fmt' (`m_phi_`j'') "`r(stars)' & (`st_s')"
            else file write `fh' " & " `fmt' (`m_phi_`j'') "`r(stars)'"
        }
        file write `fh' " \\" _n
        if `is_sw' == 0 {
            file write `fh' " "
            forvalues j = 1/`nmod' {
                _ardlflex_exp_stars `m_phi_`j'' `m_phis_`j''
                local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`m_phis_`j'', "`fmt'")))
                file write `fh' " & (`st_s')"
            }
            file write `fh' " \\" _n
        }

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
                    local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                    if `is_sw' == 1 file write `fh' " & " `fmt' (`c') "`r(stars)' & (`st_s')"
                    else file write `fh' " & " `fmt' (`c') "`r(stars)'"
                }
                else {
                    if `is_sw' == 1 file write `fh' " & -- & "
                    else file write `fh' " & --"
                }
            }
            file write `fh' " \\" _n
            if `is_sw' == 0 {
                file write `fh' " "
                forvalues j = 1/`nmod' {
                    local cns : colnames `th_`j''
                    local pos : list posof "`v'" in cns
                    if `pos' > 0 {
                        local c = `th_`j''[1, `pos']
                        local s = `se_`j''[1, `pos']
                        _ardlflex_exp_stars `c' `s'
                        local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                        file write `fh' " & (`st_s')"
                    }
                    else file write `fh' " & "
                }
                file write `fh' " \\" _n
            }
        }
        if "`lronly'" == "" {
            file write `fh' "\midrule" _n
            file write `fh' "\multicolumn{`ncols_tex'}{l}{\textit{Panel B: Short-Run ARDL Dynamics}} \\" _n
            foreach v of local all_sr {
                local v_disp "`v'"
                if "`v'" == "_cons" local v_disp "Intercept"
                else local v_disp = subinstr("`v'", "_", "\_", .)
                file write `fh' "`v_disp'"
                forvalues j = 1/`nmod' {
                    local cns : colnames `b_`j''
                    local pos : list posof "`v'" in cns
                    if `pos' > 0 {
                        local c = `b_`j''[1, `pos']
                        local s = sqrt(`V_`j''[`pos', `pos'])
                        _ardlflex_exp_stars `c' `s'
                        local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                        if `is_sw' == 1 file write `fh' " & " `fmt' (`c') "`r(stars)' & (`st_s')"
                        else file write `fh' " & " `fmt' (`c') "`r(stars)'"
                    }
                    else {
                        if `is_sw' == 1 file write `fh' " & -- & "
                        else file write `fh' " & --"
                    }
                }
                file write `fh' " \\" _n
                if `is_sw' == 0 {
                    file write `fh' " "
                    forvalues j = 1/`nmod' {
                        local cns : colnames `b_`j''
                        local pos : list posof "`v'" in cns
                        if `pos' > 0 {
                            local c = `b_`j''[1, `pos']
                            local s = sqrt(`V_`j''[`pos', `pos'])
                            _ardlflex_exp_stars `c' `s'
                            local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                            file write `fh' " & (`st_s')"
                        }
                        else file write `fh' " & "
                    }
                    file write `fh' " \\" _n
                }
            }
        }
        file write `fh' "\midrule" _n
        file write `fh' "\multicolumn{`ncols_tex'}{l}{\textit{Panel C: Error-Correction \& Model Diagnostics}} \\" _n
        file write `fh' "Observations"
        forvalues j = 1/`nmod' {
            if `is_sw' == 1 file write `fh' " & \multicolumn{2}{c}{" %9.0fc (`m_N_`j'') "}"
            else file write `fh' " & " %9.0fc (`m_N_`j'')
        }
        file write `fh' " \\" _n "$R^2$"
        forvalues j = 1/`nmod' {
            if `is_sw' == 1 file write `fh' " & \multicolumn{2}{c}{" %6.4f (`m_r2_`j'') "}"
            else file write `fh' " & " %6.4f (`m_r2_`j'')
        }
        file write `fh' " \\" _n "Bounds $F$"
        forvalues j = 1/`nmod' {
            if `is_sw' == 1 file write `fh' " & \multicolumn{2}{c}{" %7.2f (`m_bf_`j'') "}"
            else file write `fh' " & " %7.2f (`m_bf_`j'')
        }
        file write `fh' " \\" _n "\bottomrule" _n "\end{tabular}" _n "\end{table}" _n
    }
    else if "`format'" == "rtf" {
        local c0 = 3000
        local cw = 1800
        local cw_c = 1350
        local cw_s = 1050
        local rpad_c "\trkeep\trqc\trpaddl90\trpaddr90\trpaddt65\trpaddb20\trpaddfl3\trpaddfr3\trpaddft3\trpaddfb3"
        local rpad_s "\trkeep\trqc\trpaddl90\trpaddr90\trpaddt15\trpaddb65\trpaddfl3\trpaddfr3\trpaddft3\trpaddfb3"
        local rpad_d "\trkeep\trqc\trpaddl90\trpaddr90\trpaddt55\trpaddb55\trpaddfl3\trpaddfr3\trpaddft3\trpaddfb3"
        local rtop "\clbrdrt\brdrs\brdrw24\brdrcf1"
        local rmid "\clbrdrb\brdrs\brdrw12\brdrcf1"
        local rbot "\clbrdrb\brdrs\brdrw24\brdrcf1"

        local rdef_hdr "\trowd\trgaph108`rpad_d'`rtop'`rmid'\cellx`c0'"
        local rdef_c   "\trowd\trgaph108`rpad_c'\cellx`c0'"
        local rdef_s   "\trowd\trgaph108`rpad_s'\cellx`c0'"
        local rdef_d   "\trowd\trgaph108`rpad_d'\cellx`c0'"
        local rdef_db  "\trowd\trgaph108`rpad_d'`rbot'\cellx`c0'"
        local cx = `c0'
        forvalues j = 1/`nmod' {
            if `is_sw' == 1 {
                local cx1 = `cx' + `cw_c'
                local cx2 = `cx1' + `cw_s'
                local rdef_hdr "`rdef_hdr'`rtop'`rmid'\cellx`cx1'`rtop'`rmid'\cellx`cx2'"
                local rdef_c   "`rdef_c'\cellx`cx1'\cellx`cx2'"
                local rdef_s   "`rdef_s'\cellx`cx1'\cellx`cx2'"
                local rdef_d   "`rdef_d'\cellx`cx1'\cellx`cx2'"
                local rdef_db  "`rdef_db'`rbot'\cellx`cx1'`rbot'\cellx`cx2'"
                local cx = `cx2'
            }
            else {
                local cx = `cx' + `cw'
                local rdef_hdr "`rdef_hdr'`rtop'`rmid'\cellx`cx'"
                local rdef_c   "`rdef_c'\cellx`cx'"
                local rdef_s   "`rdef_s'\cellx`cx'"
                local rdef_d   "`rdef_d'\cellx`cx'"
                local rdef_db  "`rdef_db'`rbot'\cellx`cx'"
            }
        }

        file write `fh' "{\rtf1\ansi\deff0\nouicompat" _n
        file write `fh' "{\fonttbl{\f0\froman\fcharset0 Times New Roman;}}" _n
        file write `fh' "{\colortbl;\red20\green24\blue31;\red100\green116\blue139;\red244\green246\blue249;\red180\green188\blue200;}" _n
        file write `fh' "\paperw11906\paperh16838\margl1440\margr1440\margt1440\margb1440" _n
        file write `fh' "\pard\plain\f0\fs23\b\cf1\keepn\sa120 `title'\b0\par" _n

        local rdef_sub "\trowd\trgaph108`rpad_d'\clcbpat3\clbrdrt\brdrs\brdrw8\brdrcf4\clbrdrb\brdrs\brdrw8\brdrcf4\cellx`cx'"

        file write `fh' "`rdef_hdr'" _n
        file write `fh' "\pard\intbl\f0\fs20\cf1\ql\b Parameter\b0\cell"
        forvalues j = 1/`nmod' {
            local mn : word `j' of `namelist'
            _ardlflex_fmt_mname "`mn'"
            if `is_sw' == 1 file write `fh' "\qr\b (`j') `r(label)'\b0\cell\qr\b `stat_lbl'\b0\cell"
            else file write `fh' "\qc\b (`j') `r(label)'\b0\cell"
        }
        file write `fh' "\row" _n

        file write `fh' "`rdef_sub'" _n
        file write `fh' "\pard\intbl\f0\fs20\cf1\ql{\b\i Panel A: Long-Run Equilibrium & Error Correction}\cell\row" _n

        /* EC Speed phi + stat */
        file write `fh' "`rdef_c'" _n
        file write `fh' "\pard\intbl\f0\fs20\cf1\ql\li160 EC Speed (\u966?)\cell"
        forvalues j = 1/`nmod' {
            _ardlflex_exp_stars `m_phi_`j'' `m_phis_`j''
            local c_s = strtrim(string(`m_phi_`j'', "`fmt'"))
            local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`m_phis_`j'', "`fmt'")))
            if `is_sw' == 1 file write `fh' "\qr `c_s'`r(rtf_stars)'\cell\qr\cf2 (`st_s')\cf1\cell"
            else file write `fh' "\qc `c_s'`r(rtf_stars)'\cell"
        }
        file write `fh' "\row" _n
        if `is_sw' == 0 {
            file write `fh' "`rdef_s'" _n
            file write `fh' "\pard\intbl\f0\fs19\cf2\ql\cell"
            forvalues j = 1/`nmod' {
                _ardlflex_exp_stars `m_phi_`j'' `m_phis_`j''
                local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`m_phis_`j'', "`fmt'")))
                file write `fh' "\qc (`st_s')\cell"
            }
            file write `fh' "\row" _n
        }

        foreach v of local all_lr {
            file write `fh' "`rdef_c'" _n
            file write `fh' "\pard\intbl\f0\fs20\cf1\ql\li160 LR: `v'\cell"
            forvalues j = 1/`nmod' {
                local cns : colnames `th_`j''
                local pos : list posof "`v'" in cns
                if `pos' > 0 {
                    local c = `th_`j''[1, `pos']
                    local s = `se_`j''[1, `pos']
                    _ardlflex_exp_stars `c' `s'
                    local c_s = strtrim(string(`c', "`fmt'"))
                    local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                    if `is_sw' == 1 file write `fh' "\qr `c_s'`r(rtf_stars)'\cell\qr\cf2 (`st_s')\cf1\cell"
                    else file write `fh' "\qc `c_s'`r(rtf_stars)'\cell"
                }
                else {
                    if `is_sw' == 1 file write `fh' "\qr --\cell\cell"
                    else file write `fh' "\qc --\cell"
                }
            }
            file write `fh' "\row" _n
            if `is_sw' == 0 {
                file write `fh' "`rdef_s'" _n
                file write `fh' "\pard\intbl\f0\fs19\cf2\ql\cell"
                forvalues j = 1/`nmod' {
                    local cns : colnames `th_`j''
                    local pos : list posof "`v'" in cns
                    if `pos' > 0 {
                        local c = `th_`j''[1, `pos']
                        local s = `se_`j''[1, `pos']
                        _ardlflex_exp_stars `c' `s'
                        local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                        file write `fh' "\qc (`st_s')\cell"
                    }
                    else file write `fh' "\qc\cell"
                }
                file write `fh' "\row" _n
            }
        }

        if "`lronly'" == "" {
            file write `fh' "`rdef_sub'" _n
            file write `fh' "\pard\intbl\f0\fs20\cf1\ql{\b\i Panel B: Short-Run ARDL Dynamics}\cell\row" _n
            foreach v of local all_sr {
                local v_disp "`v'"
                if "`v'" == "_cons" local v_disp "Intercept"
                file write `fh' "`rdef_c'" _n
                file write `fh' "\pard\intbl\f0\fs20\cf1\ql\li160 `v_disp'\cell"
                forvalues j = 1/`nmod' {
                    local cns : colnames `b_`j''
                    local pos : list posof "`v'" in cns
                    if `pos' > 0 {
                        local c = `b_`j''[1, `pos']
                        local s = sqrt(`V_`j''[`pos', `pos'])
                        _ardlflex_exp_stars `c' `s'
                        local c_s = strtrim(string(`c', "`fmt'"))
                        local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                        if `is_sw' == 1 file write `fh' "\qr `c_s'`r(rtf_stars)'\cell\qr\cf2 (`st_s')\cf1\cell"
                        else file write `fh' "\qc `c_s'`r(rtf_stars)'\cell"
                    }
                    else {
                        if `is_sw' == 1 file write `fh' "\qr --\cell\cell"
                        else file write `fh' "\qc --\cell"
                    }
                }
                file write `fh' "\row" _n
                if `is_sw' == 0 {
                    file write `fh' "`rdef_s'" _n
                    file write `fh' "\pard\intbl\f0\fs19\cf2\ql\cell"
                    forvalues j = 1/`nmod' {
                        local cns : colnames `b_`j''
                        local pos : list posof "`v'" in cns
                        if `pos' > 0 {
                            local c = `b_`j''[1, `pos']
                            local s = sqrt(`V_`j''[`pos', `pos'])
                            _ardlflex_exp_stars `c' `s'
                            local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                            file write `fh' "\qc (`st_s')\cell"
                        }
                        else file write `fh' "\qc\cell"
                    }
                    file write `fh' "\row" _n
                }
            }
        }

        file write `fh' "`rdef_sub'" _n
        file write `fh' "\pard\intbl\f0\fs20\cf1\ql{\b\i Panel C: Error-Correction & Model Diagnostics}\cell\row" _n
        /* Diagnostics rows with heavy bottom rule on final row */
        file write `fh' "`rdef_d'" _n
        file write `fh' "\pard\intbl\f0\fs20\cf1\ql\li160 Observations\cell"
        forvalues j = 1/`nmod' {
            local v_s = strtrim(string(`m_N_`j'', "%12.0fc"))
            if `is_sw' == 1 file write `fh' "\qr `v_s'\cell\cell"
            else file write `fh' "\qc `v_s'\cell"
        }
        file write `fh' "\row" _n
        file write `fh' "`rdef_d'" _n
        file write `fh' "\pard\intbl\f0\fs20\cf1\ql\li160 R{\super 2}\cell"
        forvalues j = 1/`nmod' {
            local v_s = strtrim(string(`m_r2_`j'', "%6.4f"))
            if `is_sw' == 1 file write `fh' "\qr `v_s'\cell\cell"
            else file write `fh' "\qc `v_s'\cell"
        }
        file write `fh' "\row" _n
        file write `fh' "`rdef_d'" _n
        file write `fh' "\pard\intbl\f0\fs20\cf1\ql\li160 Bounds Wald {\i F}\cell"
        forvalues j = 1/`nmod' {
            local v_s = strtrim(string(`m_bf_`j'', "%8.2f"))
            if `is_sw' == 1 file write `fh' "\qr `v_s'\cell\cell"
            else file write `fh' "\qc `v_s'\cell"
        }
        file write `fh' "\row" _n
        file write `fh' "`rdef_d'" _n
        file write `fh' "\pard\intbl\f0\fs20\cf1\ql\li160 Half-Life (periods)\cell"
        forvalues j = 1/`nmod' {
            local v_s = strtrim(string(`m_hl_`j'', "%8.2f"))
            if `is_sw' == 1 file write `fh' "\qr `v_s'\cell\cell"
            else file write `fh' "\qc `v_s'\cell"
        }
        file write `fh' "\row" _n
        file write `fh' "`rdef_db'" _n
        file write `fh' "\pard\intbl\f0\fs20\cf1\ql\li160 Spectral Radius\cell"
        forvalues j = 1/`nmod' {
            local v_s = strtrim(string(`m_sr_`j'', "%8.4f"))
            if `is_sw' == 1 file write `fh' "\qr `v_s'\cell\cell"
            else file write `fh' "\qc `v_s'\cell"
        }
        file write `fh' "\row" _n
        file write `fh' "\pard\plain\f0\fs18\cf2\sb100\sa120 {\i Notes:} `stat_note' {\super ***}{\i p} < 0.01, {\super **}{\i p} < 0.05, {\super *}{\i p} < 0.10.\par}" _n
    }
    else if "`format'" == "docx" {
        local nlr : word count `all_lr'
        local nsr : word count `all_sr'
        local ncols = cond(`is_sw' == 1, 1 + 2 * `nmod', 1 + `nmod')
        local r_mult = cond(`is_sw' == 1, 1, 2)
        local nrows = 1 + (1 + `r_mult' * (1 + `nlr')) + (cond("`lronly'" == "", 1 + `r_mult' * `nsr', 0)) + (1 + 5)

        capture putdocx clear
        putdocx begin, pagesize(A4) font("Times New Roman", 10)
        if "`append'" != "" {
            putdocx paragraph, spacing(before, 14) spacing(after, 6)
        }
        else {
            putdocx paragraph, spacing(after, 6)
        }
        putdocx text (`"`title'"'), bold font("Times New Roman", 11.5)

        putdocx table tbl = (`nrows', `ncols'), border(all, nil) width(100%)

        local r = 1
        putdocx table tbl(`r', 1) = ("Parameter"), bold
        forvalues j = 1/`nmod' {
            local mn : word `j' of `namelist'
            _ardlflex_fmt_mname "`mn'"
            if `is_sw' == 1 {
                local c1 = 2 * `j'
                local c2 = 2 * `j' + 1
                putdocx table tbl(`r', `c1') = ("(`j') `r(label)'"), bold halign(right)
                putdocx table tbl(`r', `c2') = ("`stat_lbl'"), bold halign(right)
            }
            else {
                local col = `j' + 1
                putdocx table tbl(`r', `col') = ("(`j') `r(label)'"), bold halign(center)
            }
        }
        putdocx table tbl(`r', .), border(top, single, 14181F, 1.5pt) border(bottom, single, 14181F, 0.75pt)

        /* Panel A banner */
        local ++r
        putdocx table tbl(`r', 1) = ("Panel A: Long-Run Equilibrium & Error Correction"), colspan(`ncols') bold italic shading(F4F6F9)
        putdocx table tbl(`r', 1), border(top, single, B4BCC8, 0.5pt) border(bottom, single, B4BCC8, 0.5pt)

        /* EC Speed phi + stat */
        local ++r
        putdocx table tbl(`r', 1) = ("  EC Speed (" + uchar(966) + ")")
        forvalues j = 1/`nmod' {
            _ardlflex_exp_stars `m_phi_`j'' `m_phis_`j''
            local c_s = strtrim(string(`m_phi_`j'', "`fmt'"))
            local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`m_phis_`j'', "`fmt'")))
            if `is_sw' == 1 {
                local c1 = 2 * `j'
                local c2 = 2 * `j' + 1
                putdocx table tbl(`r', `c1') = ("`c_s'`r(stars)'"), halign(right)
                putdocx table tbl(`r', `c2') = ("(`st_s')"), halign(right) font("Times New Roman", 9.5, 64748B)
            }
            else {
                local col = `j' + 1
                putdocx table tbl(`r', `col') = ("`c_s'`r(stars)'"), halign(center)
            }
        }
        if `is_sw' == 0 {
            local ++r
            forvalues j = 1/`nmod' {
                _ardlflex_exp_stars `m_phi_`j'' `m_phis_`j''
                local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`m_phis_`j'', "`fmt'")))
                local col = `j' + 1
                putdocx table tbl(`r', `col') = ("(`st_s')"), halign(center) font("Times New Roman", 9.5, 64748B)
            }
        }

        foreach v of local all_lr {
            local ++r
            putdocx table tbl(`r', 1) = ("  LR: `v'")
            forvalues j = 1/`nmod' {
                local cns : colnames `th_`j''
                local pos : list posof "`v'" in cns
                if `is_sw' == 1 {
                    local c1 = 2 * `j'
                    local c2 = 2 * `j' + 1
                    if `pos' > 0 {
                        local c = `th_`j''[1, `pos']
                        local s = `se_`j''[1, `pos']
                        _ardlflex_exp_stars `c' `s'
                        local c_s = strtrim(string(`c', "`fmt'"))
                        local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                        putdocx table tbl(`r', `c1') = ("`c_s'`r(stars)'"), halign(right)
                        putdocx table tbl(`r', `c2') = ("(`st_s')"), halign(right) font("Times New Roman", 9.5, 64748B)
                    }
                    else {
                        putdocx table tbl(`r', `c1') = ("--"), halign(right)
                    }
                }
                else {
                    local col = `j' + 1
                    if `pos' > 0 {
                        local c = `th_`j''[1, `pos']
                        local s = `se_`j''[1, `pos']
                        _ardlflex_exp_stars `c' `s'
                        local c_s = strtrim(string(`c', "`fmt'"))
                        putdocx table tbl(`r', `col') = ("`c_s'`r(stars)'"), halign(center)
                    }
                    else putdocx table tbl(`r', `col') = ("--"), halign(center)
                }
            }
            if `is_sw' == 0 {
                local ++r
                forvalues j = 1/`nmod' {
                    local col = `j' + 1
                    local cns : colnames `th_`j''
                    local pos : list posof "`v'" in cns
                    if `pos' > 0 {
                        local c = `th_`j''[1, `pos']
                        local s = `se_`j''[1, `pos']
                        _ardlflex_exp_stars `c' `s'
                        local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                        putdocx table tbl(`r', `col') = ("(`st_s')"), halign(center) font("Times New Roman", 9.5, 64748B)
                    }
                }
            }
        }

        /* Panel B: Short-Run ARDL Dynamics */
        if "`lronly'" == "" {
            local ++r
            putdocx table tbl(`r', 1) = ("Panel B: Short-Run ARDL Dynamics"), colspan(`ncols') bold italic shading(F4F6F9)
            putdocx table tbl(`r', 1), border(top, single, B4BCC8, 0.5pt) border(bottom, single, B4BCC8, 0.5pt)
            foreach v of local all_sr {
                local v_disp "`v'"
                if "`v'" == "_cons" local v_disp "Intercept"
                local ++r
                putdocx table tbl(`r', 1) = ("  `v_disp'")
                forvalues j = 1/`nmod' {
                    local cns : colnames `b_`j''
                    local pos : list posof "`v'" in cns
                    if `is_sw' == 1 {
                        local c1 = 2 * `j'
                        local c2 = 2 * `j' + 1
                        if `pos' > 0 {
                            local c = `b_`j''[1, `pos']
                            local s = sqrt(`V_`j''[`pos', `pos'])
                            _ardlflex_exp_stars `c' `s'
                            local c_s = strtrim(string(`c', "`fmt'"))
                            local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                            putdocx table tbl(`r', `c1') = ("`c_s'`r(stars)'"), halign(right)
                            putdocx table tbl(`r', `c2') = ("(`st_s')"), halign(right) font("Times New Roman", 9.5, 64748B)
                        }
                        else {
                            putdocx table tbl(`r', `c1') = ("--"), halign(right)
                        }
                    }
                    else {
                        local col = `j' + 1
                        if `pos' > 0 {
                            local c = `b_`j''[1, `pos']
                            local s = sqrt(`V_`j''[`pos', `pos'])
                            _ardlflex_exp_stars `c' `s'
                            local c_s = strtrim(string(`c', "`fmt'"))
                            putdocx table tbl(`r', `col') = ("`c_s'`r(stars)'"), halign(center)
                        }
                        else putdocx table tbl(`r', `col') = ("--"), halign(center)
                    }
                }
                if `is_sw' == 0 {
                    local ++r
                    forvalues j = 1/`nmod' {
                        local col = `j' + 1
                        local cns : colnames `b_`j''
                        local pos : list posof "`v'" in cns
                        if `pos' > 0 {
                            local c = `b_`j''[1, `pos']
                            local s = sqrt(`V_`j''[`pos', `pos'])
                            _ardlflex_exp_stars `c' `s'
                            local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                            putdocx table tbl(`r', `col') = ("(`st_s')"), halign(center) font("Times New Roman", 9.5, 64748B)
                        }
                    }
                }
            }
        }

        /* Panel C: Diagnostics rows */
        local ++r
        putdocx table tbl(`r', 1) = ("Panel C: Error-Correction & Model Diagnostics"), colspan(`ncols') bold italic shading(F4F6F9)
        putdocx table tbl(`r', 1), border(top, single, B4BCC8, 0.5pt) border(bottom, single, B4BCC8, 0.5pt)

        local ++r
        putdocx table tbl(`r', 1) = ("  Observations")
        forvalues j = 1/`nmod' {
            local col = `j' + 1
            local v_s = strtrim(string(`m_N_`j'', "%12.0fc"))
            if `is_sw' == 1 putdocx table tbl(`r', `col') = ("`v_s'"), colspan(2) halign(center)
            else putdocx table tbl(`r', `col') = ("`v_s'"), halign(center)
        }

        local ++r
        putdocx table tbl(`r', 1) = ("R-squared")
        forvalues j = 1/`nmod' {
            local col = `j' + 1
            local v_s = strtrim(string(`m_r2_`j'', "%6.4f"))
            if `is_sw' == 1 putdocx table tbl(`r', `col') = ("`v_s'"), colspan(2) halign(center)
            else putdocx table tbl(`r', `col') = ("`v_s'"), halign(center)
        }

        local ++r
        putdocx table tbl(`r', 1) = ("Bounds Wald F")
        forvalues j = 1/`nmod' {
            local col = `j' + 1
            local v_s = strtrim(string(`m_bf_`j'', "%8.2f"))
            if `is_sw' == 1 putdocx table tbl(`r', `col') = ("`v_s'"), colspan(2) halign(center)
            else putdocx table tbl(`r', `col') = ("`v_s'"), halign(center)
        }

        local ++r
        putdocx table tbl(`r', 1) = ("Half-Life (periods)")
        forvalues j = 1/`nmod' {
            local col = `j' + 1
            local v_s = strtrim(string(`m_hl_`j'', "%8.2f"))
            if `is_sw' == 1 putdocx table tbl(`r', `col') = ("`v_s'"), colspan(2) halign(center)
            else putdocx table tbl(`r', `col') = ("`v_s'"), halign(center)
        }

        local ++r
        putdocx table tbl(`r', 1) = ("Spectral Radius")
        forvalues j = 1/`nmod' {
            local col = `j' + 1
            local v_s = strtrim(string(`m_sr_`j'', "%8.4f"))
            if `is_sw' == 1 putdocx table tbl(`r', `col') = ("`v_s'"), colspan(2) halign(center)
            else putdocx table tbl(`r', `col') = ("`v_s'"), halign(center)
        }
        if `is_sw' == 1 {
            putdocx table tbl(`nrows', 1), border(bottom, single, 14181F, 1.5pt)
            forvalues j = 1/`nmod' {
                local col = `j' + 1
                putdocx table tbl(`nrows', `col'), border(bottom, single, 14181F, 1.5pt)
            }
        }
        else {
            putdocx table tbl(`nrows', .), border(bottom, single, 14181F, 1.5pt)
        }

        putdocx paragraph, spacing(before, 4)
        putdocx text ("Notes: "), italic font("Times New Roman", 9)
        putdocx text ("`stat_note' *** p < 0.01, ** p < 0.05, * p < 0.10."), font("Times New Roman", 9)

        putdocx save `"`using'"', `replace' `append'
    }
    else {
        /* Markdown / CSV clean comparison table */
        local sep = cond("`format'" == "csv", ",", " | ")
        if "`format'" == "md" file write `fh' "### `title'" _n _n "| Parameter"
        else file write `fh' "parameter"
        forvalues j = 1/`nmod' {
            local mn : word `j' of `namelist'
            _ardlflex_fmt_mname "`mn'"
            if `is_sw' == 1 file write `fh' "`sep'`r(label)' (Coef)`sep'`r(label)' (`stat_lbl')"
            else file write `fh' "`sep'`r(label)'"
        }
        if "`format'" == "md" {
            file write `fh' " |" _n "| :---"
            forvalues j = 1/`nmod' {
                if `is_sw' == 1 file write `fh' " | ---: | ---: "
                else file write `fh' " | ---: "
            }
            file write `fh' "|" _n
        }
        else file write `fh' _n

        if "`format'" == "md" file write `fh' "| EC Speed (phi)"
        else file write `fh' "phi"
        forvalues j = 1/`nmod' {
            _ardlflex_exp_stars `m_phi_`j'' `m_phis_`j''
            local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`m_phis_`j'', "`fmt'")))
            if `is_sw' == 1 file write `fh' "`sep'" `fmt' (`m_phi_`j'') "`r(stars)'`sep'(`st_s')"
            else file write `fh' "`sep'" `fmt' (`m_phi_`j'') "`r(stars)'"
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
                    local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                    if `is_sw' == 1 file write `fh' "`sep'" `fmt' (`c') "`r(stars)'`sep'(`st_s')"
                    else file write `fh' "`sep'" `fmt' (`c') "`r(stars)'"
                }
                else {
                    if `is_sw' == 1 file write `fh' "`sep'--`sep'"
                    else file write `fh' "`sep'--"
                }
            }
            if "`format'" == "md" file write `fh' " |" _n
            else file write `fh' _n
        }
        if "`lronly'" == "" {
            foreach v of local all_sr {
                local v_disp "`v'"
                if "`v'" == "_cons" local v_disp "Intercept"
                if "`format'" == "md" file write `fh' "| SR: `v_disp'"
                else file write `fh' "SR_`v_disp'"
                forvalues j = 1/`nmod' {
                    local cns : colnames `b_`j''
                    local pos : list posof "`v'" in cns
                    if `pos' > 0 {
                        local c = `b_`j''[1, `pos']
                        local s = sqrt(`V_`j''[`pos', `pos'])
                        _ardlflex_exp_stars `c' `s'
                        local st_s = cond(`is_pv' == 1, strtrim(string(r(pval), "%6.4f")), strtrim(string(`s', "`fmt'")))
                        if `is_sw' == 1 file write `fh' "`sep'" `fmt' (`c') "`r(stars)'`sep'(`st_s')"
                        else file write `fh' "`sep'" `fmt' (`c') "`r(stars)'"
                    }
                    else {
                        if `is_sw' == 1 file write `fh' "`sep'--`sep'"
                        else file write `fh' "`sep'--"
                    }
                }
                if "`format'" == "md" file write `fh' " |" _n
                else file write `fh' _n
            }
        }
    }

    if "`format'" != "docx" {
        file close `fh'
    }
    capture quietly _estimates unhold `est_orig'
    di as txt "(multi-model comparison table exported to " as res `"`using'"' as txt " in " as res "`format'" as txt " format)"
end

program define _ardlflex_fmt_mname, rclass
    args raw
    local lbl = strtrim(subinstr("`raw'", "_", " ", .))
    if regexm("`lbl'", "^(.*[A-Za-z])([0-9]+)$") {
        local lbl = regexs(1) + " " + regexs(2)
    }
    return local label "`lbl'"
end
