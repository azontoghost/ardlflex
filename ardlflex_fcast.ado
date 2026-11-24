*! ardlflex_fcast.ado -- Multi-Step Dynamic Forecasting & Scenario Engine for ardlflex
*! Supports: Time-Series & Panel (DFE/PMG), exog(hold|drift|ar|frame()|var()), Analytic & Bootstrap CIs
*! Version 1.0.0

program define ardlflex_fcast, rclass sortpreserve
    version 16.0

    if "`e(cmd)'" != "ardlflex" {
        di as err "last estimates not found or not from {cmd:ardlflex}"
        exit 301
    }

    syntax , Steps(integer) [ ///
        Origin(string) ///
        EXOG(string) ///
        CI_method(string) ///
        Reps(integer 500) ///
        Level(cilevel) ///
        Panel(string) ///
        SAVing(string) ///
        Seed(integer 0) ]

    if `steps' < 1 {
        di as err "option {cmd:steps()} must be a positive integer"
        exit 198
    }

    /* Ensure Mata engine is loaded */
    capture mata: mata which ardlflex_forecast_engine()
    if _rc != 0 {
        capture findfile ardlflex_mata.mata
        if _rc == 0 quietly do "`r(fn)'"
    }

    if `seed' != 0 {
        set seed `seed'
    }

    /* Parse ci_method */
    if "`ci_method'" == "" local ci_method "analytic"
    local ci_method = lower(strtrim("`ci_method'"))
    if !inlist("`ci_method'", "analytic", "bootstrap", "conformal") {
        di as err "option {cmd:ci_method()} must be {cmd:analytic}, {cmd:bootstrap}, or {cmd:conformal}"
        exit 198
    }

    /* Parse exog() mode */
    if "`exog'" == "" local exog "hold"
    local exog_trim = strtrim("`exog'")
    local exog_low  = lower("`exog_trim'")
    local exog_mode ""
    local exog_arg  ""

    if inlist("`exog_low'", "hold", "drift", "ar") {
        local exog_mode "`exog_low'"
    }
    else if regexm("`exog_trim'", "^[fF][rR][aA][mM][eE]\((.*)\)$") {
        local exog_mode "frame"
        local exog_arg  = strtrim(regexs(1))
        capture frame `exog_arg': describe, short
        if _rc != 0 {
            di as err "scenario frame {cmd:`exog_arg'} not found"
            exit 111
        }
    }
    else if regexm("`exog_trim'", "^[vV][aA][rR]\((.*)\)$") {
        local exog_mode "var"
        local exog_arg  = strtrim(regexs(1))
    }
    else {
        di as err "invalid {cmd:exog(`exog')} specification; use {cmd:hold}, {cmd:drift}, {cmd:ar}, {cmd:frame(name)}, or {cmd:var(spec)}"
        exit 198
    }

    /* Parse optional origin() */
    local origin_val = .
    if "`origin'" != "" {
        capture confirm number `origin'
        if _rc == 0 {
            local origin_val = `origin'
        }
        else if regexm("`origin'", "^[0-9]+[qQ][1-4]$") {
            local origin_val = tq(`origin')
        }
        else if regexm("`origin'", "^[0-9]+[mM][0-9]+$") {
            local origin_val = tm(`origin')
        }
        else if regexm("`origin'", "^[0-9]+[wW][0-9]+$") {
            local origin_val = tw(`origin')
        }
        else {
            capture local origin_val = td(`origin')
        }
        if missing(`origin_val') {
            di as err "cannot parse forecast origin {cmd:`origin'}"
            exit 198
        }
    }

    /* Parse optional panel() filter */
    local panel_filter = .
    if "`panel'" != "" {
        if "`e(panelvar)'" == "" {
            di as err "option {cmd:panel()} is only valid after panel {cmd:ardlflex} estimation"
            exit 198
        }
        confirm number `panel'
        local panel_filter = `panel'
    }

    /* Parse saving() */
    local save_file ""
    local save_replace ""
    if `"`saving'"' != "" {
        local comma_pos = strpos(`"`saving'"', ",")
        if `comma_pos' > 0 {
            local save_file    = strtrim(substr(`"`saving'"', 1, `comma_pos' - 1))
            local save_opt     = lower(strtrim(substr(`"`saving'"', `comma_pos' + 1, .)))
            if "`save_opt'" == "replace" local save_replace "replace"
        }
        else {
            local save_file = strtrim(`"`saving'"')
        }
    }

    local z_crit = invnormal(1 - (1 - `level'/100)/2)
    local panelvar "`e(panelvar)'"
    local timevar  "`e(timevar)'"
    if "`panelvar'" != "" {
        sort `panelvar' `timevar'
    }
    else {
        sort `timevar'
    }

    /* If scenario frame is used, copy its data into a temporary Mata matrix */
    capture matrix drop _ardlflex_fcast_out
    capture matrix drop _ardlflex_scen_X
    capture matrix drop _ardlflex_scen_t
    capture matrix drop _ardlflex_scen_id

    if "`exog_mode'" == "frame" {
        local all_xvars "`e(all_xvars)'"
        frame `exog_arg' {
            mata: st_matrix("_ardlflex_scen_X", st_data(., tokens("`all_xvars'")))
            mata: st_matrix("_ardlflex_scen_t", st_data(., "`timevar'"))
            if "`panelvar'" != "" {
                mata: st_matrix("_ardlflex_scen_id", st_data(., "`panelvar'"))
            }
        }
    }

    /* Run Mata dynamic forecast driver */
    mata: _ardlflex_fcast_driver( ///
        `steps', ///
        `origin_val', ///
        "`exog_mode'", ///
        "`ci_method'", ///
        `reps', ///
        `z_crit', ///
        `panel_filter' ///
    )

    /* Display formatted forecast table */
    tempname F
    matrix `F' = _ardlflex_fcast_out
    local nrows = rowsof(`F')
    local tsfmt "`e(tsfmt)'"
    if "`tsfmt'" == "" local tsfmt "%9.0g"

    di as txt ""
    di as txt "{hline 78}"
    di as txt "ardlflex_fcast: Dynamic Multi-Step Forecast (" as res "`e(depvar)'" as txt ")"
    di as txt "Model    : " as res "`e(model_type)'" ///
       _col(26) as txt "Steps: " as res `steps' ///
       _col(44) as txt "Exog rule: " as res "`exog'"
    di as txt "CI method: " as res "`ci_method'" _continue
    if "`ci_method'" == "bootstrap" {
        di as txt " (reps=" as res `reps' as txt ")" _continue
    }
    di _col(44) as txt "Level    : " as res "`level'%"
    di as txt "{hline 78}"

    if "`panelvar'" != "" {
        di as txt %8s "Panel" %12s "`timevar'" %6s "Step" " {c |}" %12s "Forecast" %11s "Std. Err." %24s "[`level'% Forecast Int.]"
        di as txt "{hline 27}{c +}{hline 50}"
        local max_show = min(`nrows', 30)
        forvalues r = 1/`max_show' {
            local pid = `F'[`r', 1]
            local tv  = `F'[`r', 2]
            local h   = `F'[`r', 3]
            local yh  = `F'[`r', 4]
            local se  = `F'[`r', 5]
            local lo  = `F'[`r', 6]
            local hi  = `F'[`r', 7]
            di as res %8.0g `pid' %12s string(`tv', "`tsfmt'") %6.0f `h' as txt " {c |}" ///
               as res %12.4f `yh' %11.4f `se' %12.4f `lo' %12.4f `hi'
        }
        if `nrows' > 30 {
            di as txt "... (`nrows' total panel-step forecast rows; use {cmd:saving()} to export all)"
        }
    }
    else {
        di as txt %14s "`timevar'" %8s "Step" " {c |}" %13s "Forecast" %12s "Std. Err." %26s "[`level'% Forecast Int.]"
        di as txt "{hline 23}{c +}{hline 54}"
        forvalues r = 1/`nrows' {
            local tv  = `F'[`r', 2]
            local h   = `F'[`r', 3]
            local yh  = `F'[`r', 4]
            local se  = `F'[`r', 5]
            local lo  = `F'[`r', 6]
            local hi  = `F'[`r', 7]
            di as res %14s string(`tv', "`tsfmt'") %8.0f `h' as txt " {c |}" ///
               as res %13.4f `yh' %12.4f `se' %13.4f `lo' %13.4f `hi'
        }
    }
    di as txt "{hline 78}"

    /* Optionally save forecast dataset */
    if `"`save_file'"' != "" {
        preserve
        clear
        quietly set obs `nrows'
        quietly gen double panel_id = .
        quietly gen double `timevar' = .
        quietly gen int    step     = .
        quietly gen double forecast = .
        quietly gen double se       = .
        quietly gen double ci_lo    = .
        quietly gen double ci_hi    = .
        mata: st_store(., ("panel_id", "`timevar'", "step", "forecast", "se", "ci_lo", "ci_hi"), st_matrix("_ardlflex_fcast_out"))
        format `timevar' `tsfmt'
        if "`panelvar'" == "" {
            drop panel_id
        }
        else {
            rename panel_id `panelvar'
        }
        label var forecast "Dynamic forecast of `e(depvar)'"
        label var se       "Forecast standard error (`ci_method')"
        label var ci_lo    "Lower `level'% forecast interval"
        label var ci_hi    "Upper `level'% forecast interval"
        quietly save `"`save_file'"', `save_replace'
        di as txt "(forecast dataset saved to " as res `"`save_file'"' as txt ")"
        restore
    }

    /* Return r() results */
    matrix colnames `F' = panel_id time step forecast se ci_lo ci_hi
    return matrix forecast = `F'
    return scalar steps     = `steps'
    return scalar level     = `level'
    return local  exog      "`exog'"
    return local  ci_method "`ci_method'"

    capture matrix drop _ardlflex_fcast_out
    capture matrix drop _ardlflex_scen_X
    capture matrix drop _ardlflex_scen_t
    capture matrix drop _ardlflex_scen_id
end

/* ============================================================================
   MATA FORECAST DRIVER
   ============================================================================ */

mata:
mata set matastrict on

void _ardlflex_fcast_driver(
    real scalar   steps,
    real scalar   origin_val,
    string scalar exog_mode,
    string scalar ci_method,
    real scalar   reps,
    real scalar   z_crit,
    real scalar   panel_filter)
{
    string scalar yname, idvar, tvar, model_type
    string rowvector xnames
    real colvector Y_raw, id_raw, t_raw, b, resid_pool, uniq_ids, y_u, t_u, y_hist, t_fut
    real colvector idx_u, idx_le, idx_gt, dx_u, scen_t, scen_id, xk_y, xk_l, b_ar
    real matrix X_raw, X_u, X_hist, X_fut, fe_mat, res_u, out_all, scen_X, panel_out, Xk_ar
    real rowvector q_lags, breaks
    real scalar N, K, p_lag, max_q, delta_t, breakslope, rmse, G, g, uid, orig_t
    real scalar n_u, n_hist_x, const_val, k, h, drift_k, rho_k, c_k, m_rows, r_match

    yname      = st_global("e(depvar)")
    xnames     = tokens(st_global("e(all_xvars)"))
    idvar      = st_global("e(panelvar)")
    tvar       = st_global("e(timevar)")
    model_type = st_global("e(model_type)")
    delta_t    = st_numscalar("e(tdelta)")
    p_lag      = st_numscalar("e(lags)")
    breakslope = st_numscalar("e(breakslope)")
    rmse       = st_numscalar("e(rmse)")
    b          = st_matrix("e(b)")'
    resid_pool = st_matrix("e(resid_pool)")
    resid_pool = select(resid_pool, resid_pool :< .)
    if (rows(resid_pool) == 0) resid_pool = J(1, 1, 0)

    Y_raw  = st_data(., yname)
    N      = rows(Y_raw)
    K      = cols(xnames)
    X_raw  = (K > 0 ? st_data(., xnames) : J(N, 0, .))
    id_raw = (idvar != "" ? st_data(., idvar) : J(N, 1, 1))
    t_raw  = st_data(., tvar)

    q_lags = (K > 0 ? st_matrix("e(q_lags)") : J(1, 0, .))
    max_q  = (K > 0 ? max(q_lags) : 0)
    breaks = (st_global("e(breaks)") != "" ? st_matrix("e(breaks_mat)") : J(1, 0, .))

    if (model_type == "dfe" | model_type == "pmg") {
        fe_mat = st_matrix("e(fe)")
    }
    else {
        fe_mat = J(0, 2, .)
    }

    if (exog_mode == "frame") {
        scen_X = st_matrix("_ardlflex_scen_X")
        scen_t = st_matrix("_ardlflex_scen_t")
        scen_id = (idvar != "" ? st_matrix("_ardlflex_scen_id") : J(rows(scen_t), 1, 1))
    }

    uniq_ids = uniqrows(id_raw)
    if (!missing(panel_filter)) {
        uniq_ids = select(uniq_ids, uniq_ids :== panel_filter)
    }
    G = rows(uniq_ids)
    out_all = J(0, 7, .)

    for (g = 1; g <= G; g++) {
        uid   = uniq_ids[g]
        idx_u = selectindex(id_raw :== uid)
        if (rows(idx_u) < max((p_lag, max_q + 1))) continue

        y_u = Y_raw[idx_u]
        t_u = t_raw[idx_u]
        X_u = (K > 0 ? X_raw[idx_u, .] : J(rows(idx_u), 0, .))

        /* Determine forecast origin for this unit */
        if (missing(origin_val)) {
            idx_le = selectindex(y_u :< .)
            if (rows(idx_le) == 0) continue
            orig_t = t_u[idx_le[rows(idx_le)]]
        }
        else {
            orig_t = origin_val
        }

        idx_le = selectindex(t_u :<= orig_t :& y_u :< .)
        n_u = rows(idx_le)
        if (n_u < max((p_lag, max_q + 1))) continue

        /* Extract y_hist (length p_lag, oldest -> newest) */
        y_hist = y_u[idx_le[(n_u - p_lag + 1)::n_u]]

        /* Extract X_hist (length max_q + 1, oldest -> newest) */
        n_hist_x = max_q + 1
        if (K > 0) {
            X_hist = X_u[idx_le[(n_u - n_hist_x + 1)::n_u], .]
        }
        else {
            X_hist = J(n_hist_x, 0, .)
        }

        /* Future time grid */
        t_fut = orig_t :+ (1::steps) :* delta_t

        /* Construct X_fut (steps x K) according to exog_mode */
        X_fut = J(steps, K, 0)
        if (K > 0) {
            if (exog_mode == "hold") {
                for (h = 1; h <= steps; h++) {
                    X_fut[h, .] = X_hist[n_hist_x, .]
                }
            }
            else if (exog_mode == "drift") {
                for (k = 1; k <= K; k++) {
                    m_rows = min((n_u, 9))
                    dx_u = X_u[idx_le[(n_u - m_rows + 2)::n_u], k] - X_u[idx_le[(n_u - m_rows + 1)::(n_u - 1)], k]
                    drift_k = mean(dx_u)
                    if (missing(drift_k)) drift_k = 0
                    for (h = 1; h <= steps; h++) {
                        X_fut[h, k] = X_hist[n_hist_x, k] + h * drift_k
                    }
                }
            }
            else if (exog_mode == "ar") {
                for (k = 1; k <= K; k++) {
                    if (n_u >= 5) {
                        xk_y  = X_u[idx_le[2::n_u], k]
                        xk_l  = X_u[idx_le[1::(n_u - 1)], k]
                        Xk_ar = (J(rows(xk_y), 1, 1), xk_l)
                        b_ar  = invsym(quadcross(Xk_ar, Xk_ar)) * quadcross(Xk_ar, xk_y)
                        c_k   = b_ar[1]
                        rho_k = max((-0.99, min((0.99, b_ar[2]))))
                    }
                    else {
                        c_k   = 0
                        rho_k = 1
                    }
                    for (h = 1; h <= steps; h++) {
                        if (h == 1) X_fut[h, k] = c_k + rho_k * X_hist[n_hist_x, k]
                        else        X_fut[h, k] = c_k + rho_k * X_fut[h - 1, k]
                    }
                }
            }
            else if (exog_mode == "frame") {
                for (h = 1; h <= steps; h++) {
                    idx_gt = selectindex(scen_id :== uid :& abs(scen_t :- t_fut[h]) :< 1e-8)
                    if (rows(idx_gt) > 0) {
                        X_fut[h, .] = scen_X[idx_gt[1], .]
                    }
                    else {
                        X_fut[h, .] = (h == 1 ? X_hist[n_hist_x, .] : X_fut[h - 1, .])
                    }
                }
            }
            else if (exog_mode == "var") {
                for (h = 1; h <= steps; h++) {
                    idx_gt = selectindex(abs(t_u :- t_fut[h]) :< 1e-8)
                    if (rows(idx_gt) > 0) {
                        if (rowmissing(X_u[idx_gt[1], .]) == 0) {
                            X_fut[h, .] = X_u[idx_gt[1], .]
                            continue
                        }
                    }
                    X_fut[h, .] = (h == 1 ? X_hist[n_hist_x, .] : X_fut[h - 1, .])
                }
            }
        }

        /* Intercept / fixed effect */
        if (model_type == "ts") {
            const_val = b[rows(b)]
        }
        else {
            const_val = 0
            for (r_match = 1; r_match <= rows(fe_mat); r_match++) {
                if (fe_mat[r_match, 1] == uid) {
                    const_val = fe_mat[r_match, 2]
                    break
                }
            }
        }

        res_u = ardlflex_forecast_engine(y_hist, X_hist, X_fut, t_fut, b, p_lag, q_lags,
                                         breaks, breakslope, const_val, resid_pool,
                                         rmse, ci_method, reps, z_crit)

        panel_out = (J(steps, 1, uid), t_fut, (1::steps), res_u)
        out_all   = (out_all \ panel_out)
    }

    if (rows(out_all) == 0) {
        errprintf("ardlflex_fcast: no valid forecast paths could be generated.\n")
        exit(2000)
    }

    st_matrix("_ardlflex_fcast_out", out_all)
}

end
