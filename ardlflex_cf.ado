*! ardlflex_cf.ado -- Counterfactual Policy & Structural-Break Simulation Engine for ardlflex
*! Supports: Permanent/Transitory Level & % Policy Shocks, No-Break Historical Counterfactuals,
*!           Dynamic Treatment Effects, Cumulative Impact & Parametric Monte Carlo Confidence Bands
*! Version 1.0.0

program define ardlflex_cf, rclass sortpreserve
    version 16.0

    if "`e(cmd)'" != "ardlflex" {
        di as err "last estimates not found or not from {cmd:ardlflex}"
        exit 301
    }

    syntax [, ///
        SHock(string) ///
        PCT ///
        DURation(integer 0) ///
        NOBReak ///
        Start(string) ///
        Horizon(integer 8) ///
        EXOG(string) ///
        Reps(integer 300) ///
        Level(cilevel) ///
        Panel(string) ///
        SAVing(string) ///
        Seed(integer 0) ]

    if "`shock'" == "" & "`nobreak'" == "" {
        di as err "must specify at least one of {cmd:shock(varname = #)} or {cmd:nobreak}"
        exit 198
    }
    if `horizon' < 1 {
        di as err "option {cmd:horizon()} must be a positive integer"
        exit 198
    }
    if `duration' < 0 {
        di as err "option {cmd:duration()} must be nonnegative (0 = permanent)"
        exit 198
    }

    /* Ensure Mata engine is loaded */
    capture mata: mata which ardlflex_counterfactual_engine()
    if _rc != 0 {
        capture findfile ardlflex_mata.mata
        if _rc == 0 quietly do "`r(fn)'"
    }

    if `seed' != 0 {
        set seed `seed'
    }

    /* Parse shock(varname = #) */
    local shock_k   = 0
    local shock_val = 0
    local shock_var ""
    local all_xvars "`e(all_xvars)'"

    if "`shock'" != "" {
        local eq_pos = strpos("`shock'", "=")
        if `eq_pos' == 0 {
            di as err "option {cmd:shock()} must have syntax {cmd:shock(varname = #)}"
            exit 198
        }
        local shock_var = strtrim(substr("`shock'", 1, `eq_pos' - 1))
        local shock_str = strtrim(substr("`shock'", `eq_pos' + 1, .))
        confirm number `shock_str'
        local shock_val = `shock_str'

        local shock_k : list posof "`shock_var'" in all_xvars
        if `shock_k' == 0 {
            di as err "shock variable {cmd:`shock_var'} not found in model regressors ({cmd:`all_xvars'})"
            exit 111
        }
    }

    /* Validate nobreak */
    local nobreak_flag = ("`nobreak'" != "")
    if `nobreak_flag' == 1 & "`e(breaks)'" == "" {
        di as err "option {cmd:nobreak} requires a model estimated with {cmd:breaks()}"
        exit 198
    }

    local pct_flag = ("`pct'" != "")
    if "`exog'" == "" local exog "hold"
    local exog = lower(strtrim("`exog'"))
    if !inlist("`exog'", "hold", "drift") {
        di as err "option {cmd:exog()} in {cmd:ardlflex_cf} must be {cmd:hold} or {cmd:drift}"
        exit 198
    }

    /* Parse start() time */
    local start_val = .
    if "`start'" != "" {
        capture confirm number `start'
        if _rc == 0 {
            local start_val = `start'
        }
        else if regexm("`start'", "^[0-9]+[qQ][1-4]$") {
            local start_val = tq(`start')
        }
        else if regexm("`start'", "^[0-9]+[mM][0-9]+$") {
            local start_val = tm(`start')
        }
        else if regexm("`start'", "^[0-9]+[wW][0-9]+$") {
            local start_val = tw(`start')
        }
        else {
            capture local start_val = td(`start')
        }
        if missing(`start_val') {
            di as err "cannot parse start period {cmd:`start'}"
            exit 198
        }
    }
    else if `nobreak_flag' == 1 {
        /* Default start for nobreak counterfactual is the first structural break date */
        local first_brk : word 1 of `e(breaks)'
        local start_val = `first_brk'
    }

    /* Parse panel() filter */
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
            local save_file = strtrim(substr(`"`saving'"', 1, `comma_pos' - 1))
            local save_opt  = lower(strtrim(substr(`"`saving'"', `comma_pos' + 1, .)))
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

    capture matrix drop _ardlflex_cf_out
    mata: _ardlflex_cf_driver( ///
        `shock_k', ///
        `shock_val', ///
        `pct_flag', ///
        `duration', ///
        `nobreak_flag', ///
        `start_val', ///
        `horizon', ///
        "`exog'", ///
        `reps', ///
        `z_crit', ///
        `panel_filter' ///
    )

    /* Display Counterfactual Results Table */
    tempname CF
    matrix `CF' = _ardlflex_cf_out
    local nrows = rowsof(`CF')
    local tsfmt "`e(tsfmt)'"
    if "`tsfmt'" == "" local tsfmt "%9.0g"

    di as txt ""
    di as txt "{hline 86}"
    di as txt "ardlflex_cf: Dynamic Counterfactual Simulation (" as res "`e(depvar)'" as txt ")"
    if "`shock'" != "" {
        local dur_lbl = cond(`duration' == 0, "permanent", "`duration'-period transitory")
        local typ_lbl = cond(`pct_flag' == 1, "%", "level")
        di as txt "Policy shock : " as res "`shock_var' `shock_val' (`typ_lbl', `dur_lbl')"
    }
    if `nobreak_flag' == 1 {
        di as txt "Break removal: " as res "Counterfactual removes structural break(s): `e(breaks)'"
    }
    di as txt "Horizon      : " as res "`horizon' periods" ///
       _col(36) as txt "MC Reps: " as res `reps' ///
       _col(58) as txt "Level: " as res "`level'%"
    di as txt "{hline 86}"

    di as txt %11s "`timevar'" %5s "h" " {c |}" %11s "Baseline" %11s "Counterf." %11s "Effect" %11s "Cum. Eff." %21s "[`level'% Effect CI]"
    di as txt "{hline 17}{c +}{hline 68}"

    local max_show = min(`nrows', 30)
    forvalues r = 1/`max_show' {
        local tv   = `CF'[`r', 2]
        local h    = `CF'[`r', 3]
        local yb   = `CF'[`r', 4]
        local yc   = `CF'[`r', 5]
        local eff  = `CF'[`r', 6]
        local ceff = `CF'[`r', 7]
        local lo   = `CF'[`r', 9]
        local hi   = `CF'[`r', 10]
        di as res %11s string(`tv', "`tsfmt'") %5.0f `h' as txt " {c |}" ///
           as res %11.4f `yb' %11.4f `yc' %11.4f `eff' %11.4f `ceff' ///
           %11.4f `lo' %10.4f `hi'
    }
    if `nrows' > 30 {
        di as txt "... (`nrows' total panel-horizon rows; use {cmd:saving()} to export all)"
    }
    di as txt "{hline 86}"

    /* Optionally save counterfactual dataset */
    if `"`save_file'"' != "" {
        preserve
        clear
        quietly set obs `nrows'
        quietly gen double panel_id   = .
        quietly gen double `timevar'  = .
        quietly gen int    horizon    = .
        quietly gen double y_base     = .
        quietly gen double y_cf       = .
        quietly gen double effect     = .
        quietly gen double cum_effect = .
        quietly gen double effect_se  = .
        quietly gen double effect_lo  = .
        quietly gen double effect_hi  = .
        mata: st_store(., ("panel_id", "`timevar'", "horizon", "y_base", "y_cf", "effect", "cum_effect", "effect_se", "effect_lo", "effect_hi"), st_matrix("_ardlflex_cf_out"))
        format `timevar' `tsfmt'
        if "`panelvar'" == "" {
            drop panel_id
        }
        else {
            rename panel_id `panelvar'
        }
        label var y_base     "Baseline dynamic path of `e(depvar)'"
        label var y_cf       "Counterfactual dynamic path of `e(depvar)'"
        label var effect     "Counterfactual treatment effect (y_cf - y_base)"
        label var cum_effect "Cumulative counterfactual impact"
        label var effect_se  "Monte Carlo SE of counterfactual effect"
        label var effect_lo  "Lower `level'% CI for effect"
        label var effect_hi  "Upper `level'% CI for effect"
        quietly save `"`save_file'"', `save_replace'
        di as txt "(counterfactual dataset saved to " as res `"`save_file'"' as txt ")"
        restore
    }

    matrix colnames `CF' = panel_id time horizon y_base y_cf effect cum_effect effect_se effect_lo effect_hi
    return matrix cf = `CF'
    return scalar horizon = `horizon'
    return scalar reps    = `reps'
    return scalar level   = `level'
    return local  shock   "`shock'"
    return local  nobreak "`nobreak'"

    capture matrix drop _ardlflex_cf_out
end

/* ============================================================================
   MATA COUNTERFACTUAL DRIVER
   ============================================================================ */

mata:
mata set matastrict on

void _ardlflex_cf_driver(
    real scalar   shock_k,
    real scalar   shock_val,
    real scalar   pct_flag,
    real scalar   duration,
    real scalar   nobreak_flag,
    real scalar   start_val,
    real scalar   horizon,
    string scalar exog_mode,
    real scalar   reps,
    real scalar   z_crit,
    real scalar   panel_filter)
{
    string scalar yname, idvar, tvar, model_type
    string rowvector xnames
    real colvector Y_raw, id_raw, t_raw, b, uniq_ids, y_u, t_u, y_hist, t_sim
    real colvector idx_u, idx_pre, idx_match, dx_u
    real matrix V, X_raw, X_u, X_hist, X_base, X_cf, fe_mat, res_u, out_all, panel_out
    real rowvector q_lags, breaks_base, breaks_cf
    real scalar N, K, p_lag, max_q, delta_t, breakslope, G, g, uid, orig_t
    real scalar n_pre, n_hist_x, const_val, k, h, drift_k, m_rows, r_match

    yname      = st_global("e(depvar)")
    xnames     = tokens(st_global("e(all_xvars)"))
    idvar      = st_global("e(panelvar)")
    tvar       = st_global("e(timevar)")
    model_type = st_global("e(model_type)")
    delta_t    = st_numscalar("e(tdelta)")
    p_lag      = st_numscalar("e(lags)")
    breakslope = st_numscalar("e(breakslope)")
    b          = st_matrix("e(b)")'
    V          = st_matrix("e(V)")

    Y_raw  = st_data(., yname)
    N      = rows(Y_raw)
    K      = cols(xnames)
    X_raw  = (K > 0 ? st_data(., xnames) : J(N, 0, .))
    id_raw = (idvar != "" ? st_data(., idvar) : J(N, 1, 1))
    t_raw  = st_data(., tvar)

    q_lags = (K > 0 ? st_matrix("e(q_lags)") : J(1, 0, .))
    max_q  = (K > 0 ? max(q_lags) : 0)
    breaks_base = (st_global("e(breaks)") != "" ? st_matrix("e(breaks_mat)") : J(1, 0, .))

    /* In nobreak mode, push counterfactual break dates far beyond horizon so break dummies stay 0 */
    if (nobreak_flag == 1 & cols(breaks_base) > 0) {
        breaks_cf = J(1, cols(breaks_base), max(t_raw) + (horizon + 100) * delta_t)
    }
    else {
        breaks_cf = breaks_base
    }

    if (model_type == "dfe" | model_type == "pmg") {
        fe_mat = st_matrix("e(fe)")
    }
    else {
        fe_mat = J(0, 2, .)
    }

    uniq_ids = uniqrows(id_raw)
    if (!missing(panel_filter)) {
        uniq_ids = select(uniq_ids, uniq_ids :== panel_filter)
    }
    G = rows(uniq_ids)
    out_all = J(0, 10, .)

    for (g = 1; g <= G; g++) {
        uid   = uniq_ids[g]
        idx_u = selectindex(id_raw :== uid)
        if (rows(idx_u) < max((p_lag, max_q + 1))) continue

        y_u = Y_raw[idx_u]
        t_u = t_raw[idx_u]
        X_u = (K > 0 ? X_raw[idx_u, .] : J(rows(idx_u), 0, .))

        /* Origin is one step before start_val (or last non-missing y_u if start_val missing) */
        if (missing(start_val)) {
            idx_pre = selectindex(y_u :< .)
            if (rows(idx_pre) == 0) continue
            orig_t = t_u[idx_pre[rows(idx_pre)]]
        }
        else {
            orig_t = start_val - delta_t
        }

        idx_pre = selectindex(t_u :<= orig_t :& y_u :< .)
        n_pre   = rows(idx_pre)
        if (n_pre < max((p_lag, max_q + 1))) continue

        y_hist   = y_u[idx_pre[(n_pre - p_lag + 1)::n_pre]]
        n_hist_x = max_q + 1
        X_hist   = (K > 0 ? X_u[idx_pre[(n_pre - n_hist_x + 1)::n_pre], .] : J(n_hist_x, 0, .))

        /* Simulation time grid */
        t_sim = orig_t :+ (1::horizon) :* delta_t

        /* Build baseline X_base: use actual observed X_u if period exists in-sample, else exog_mode */
        X_base = J(horizon, K, 0)
        if (K > 0) {
            for (h = 1; h <= horizon; h++) {
                idx_match = selectindex(abs(t_u :- t_sim[h]) :< 1e-8)
                if (rows(idx_match) > 0) {
                    if (rowmissing(X_u[idx_match[1], .]) == 0) {
                        X_base[h, .] = X_u[idx_match[1], .]
                        continue
                    }
                }
                if (exog_mode == "drift") {
                    for (k = 1; k <= K; k++) {
                        m_rows  = min((n_pre, 9))
                        dx_u    = X_u[idx_pre[(n_pre - m_rows + 2)::n_pre], k] - X_u[idx_pre[(n_pre - m_rows + 1)::(n_pre - 1)], k]
                        drift_k = mean(dx_u)
                        if (missing(drift_k)) drift_k = 0
                        X_base[h, k] = (h == 1 ? X_hist[n_hist_x, k] : X_base[h - 1, k]) + drift_k
                    }
                }
                else {
                    X_base[h, .] = (h == 1 ? X_hist[n_hist_x, .] : X_base[h - 1, .])
                }
            }
        }

        /* Build counterfactual X_cf by applying policy shock if specified */
        X_cf = X_base
        if (shock_k > 0 & K > 0) {
            for (h = 1; h <= horizon; h++) {
                if (duration == 0 | h <= duration) {
                    if (pct_flag == 1) {
                        X_cf[h, shock_k] = X_base[h, shock_k] * (1 + shock_val / 100)
                    }
                    else {
                        X_cf[h, shock_k] = X_base[h, shock_k] + shock_val
                    }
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

        res_u = ardlflex_counterfactual_engine(y_hist, X_hist, X_base, X_cf, t_sim, b, V,
                                               p_lag, q_lags, breaks_base, breaks_cf,
                                               breakslope, const_val, reps, z_crit)

        panel_out = (J(horizon, 1, uid), t_sim, (1::horizon), res_u)
        out_all   = (out_all \ panel_out)
    }

    if (rows(out_all) == 0) {
        errprintf("ardlflex_cf: no valid counterfactual paths could be generated.\n")
        exit(2000)
    }

    st_matrix("_ardlflex_cf_out", out_all)
}

end
