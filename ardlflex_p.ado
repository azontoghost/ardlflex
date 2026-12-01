*! ardlflex_p.ado -- Post-estimation predict handler for ardlflex
*! Supports: xb, residuals, lr_eq, cum_mult (with horizon() & var())
*! Version 1.0.0

program define ardlflex_p, sortpreserve
    version 16.0

    if "`e(cmd)'" != "ardlflex" {
        di as err "last estimates not found or not from {cmd:ardlflex}"
        exit 301
    }

    syntax newvarname [if] [in] [, ///
        XB ///
        RESiduals ///
        LR_eq ///
        CUM_mult ///
        HORizon(integer 12) ///
        Var(varname numeric) ]

    /* Validate mutually exclusive prediction statistics */
    local nstat = ("`xb'" != "") + ("`residuals'" != "") + ("`lr_eq'" != "") + ("`cum_mult'" != "")
    if `nstat' > 1 {
        di as err "specify only one of {cmd:xb}, {cmd:residuals}, {cmd:lr_eq}, or {cmd:cum_mult}"
        exit 198
    }
    if `nstat' == 0 {
        local xb "xb"
        di as txt "(option {cmd:xb} assumed; fitted values)"
    }

    /* Ensure Mata engine is available */
    capture mata: mata which ardlflex_build_design()
    if _rc != 0 {
        capture findfile ardlflex_mata.mata
        if _rc == 0 quietly do "`r(fn)'"
    }

    marksample touse, novarlist
    local depvar     "`e(depvar)'"
    local all_xvars  "`e(all_xvars)'"
    local timevar    "`e(timevar)'"
    local panelvar   "`e(panelvar)'"
    local model_type "`e(model_type)'"
    local gapmode    "`e(gapmode)'"
    local tdelta     = e(tdelta)
    local p_lag      = e(lags)
    local breakslope = e(breakslope)
    local is_panel   = ("`panelvar'" != "")

    if `is_panel' {
        sort `panelvar' `timevar'
    }
    else {
        sort `timevar'
    }

    /* ------------------------------------------------------------------------
       Option 1: cum_mult -- Cumulative Dynamic Multiplier Path
       ------------------------------------------------------------------------ */
    if "`cum_mult'" != "" {
        local k_eff : word count `all_xvars'
        if `k_eff' == 0 {
            di as err "option {cmd:cum_mult} requires at least one independent variable"
            exit 198
        }
        local k_idx = 1
        if "`var'" != "" {
            local k_idx : list posof "`var'" in all_xvars
            if `k_idx' == 0 {
                di as err "variable `var' not found in {cmd:e(all_xvars)}"
                exit 111
            }
        }
        else {
            local var : word 1 of `all_xvars'
            di as txt "(computing cumulative multiplier path for `var' over horizons 0..`horizon')"
        }

        quietly gen `typlist' `varlist' = .
        mata: _ardlflex_p_cummult("`varlist'", `k_idx', `horizon')
        label var `varlist' "Cumulative dynamic multiplier for `var' (h=0..`horizon')"
        exit
    }

    /* ------------------------------------------------------------------------
       Option 2: lr_eq -- Long-Run Disequilibrium Term: y_{t-1} - theta' * x_{t-1}
       ------------------------------------------------------------------------ */
    if "`lr_eq'" != "" {
        capture confirm matrix e(theta)
        if _rc != 0 {
            di as err "long-run multipliers {cmd:e(theta)} not available"
            exit 301
        }
        quietly gen `typlist' `varlist' = .
        mata: _ardlflex_p_lreq("`varlist'", "`touse'")
        label var `varlist' "Long-run disequilibrium term (ECT)"
        exit
    }

    /* ------------------------------------------------------------------------
       Option 3 & 4: xb (fitted values) and residuals (y - xb)
       ------------------------------------------------------------------------ */
    quietly gen `typlist' `varlist' = .
    local is_resid = ("`residuals'" != "")
    mata: _ardlflex_p_xb("`varlist'", "`touse'", `is_resid')

    if `is_resid' {
        label var `varlist' "ardlflex residuals"
    }
    else {
        label var `varlist' "ardlflex fitted values"
    }
end

/* ============================================================================
   MATA HELPERS FOR ardlflex_p
   ============================================================================ */

mata:
mata set matastrict on

void _ardlflex_p_cummult(string scalar newvar, real scalar k_idx, real scalar H)
{
    real colvector b
    real rowvector q_lags
    real scalar p_lag, n_rows, n_fill
    real matrix M

    b      = st_matrix("e(b)")'
    p_lag  = st_numscalar("e(lags)")
    q_lags = st_matrix("e(q_lags)")
    M      = ardlflex_cum_mult(b, p_lag, q_lags, k_idx, H)

    n_rows = st_nobs()
    n_fill = min((n_rows, rows(M)))
    if (n_fill > 0) {
        st_store((1::n_fill), newvar, M[1::n_fill, 2])
    }
}

void _ardlflex_p_lreq(string scalar newvar, string scalar tousevar)
{
    real colvector Y_raw, id_raw, t_raw, touse_raw, ect_out
    real matrix X_raw
    real rowvector theta
    real scalar N, K, i, delta_t
    string scalar yname, idvar, tvar
    string rowvector xnames

    yname   = st_global("e(depvar)")
    xnames  = tokens(st_global("e(all_xvars)"))
    idvar   = st_global("e(panelvar)")
    tvar    = st_global("e(timevar)")
    delta_t = st_numscalar("e(tdelta)")
    theta   = st_matrix("e(theta)")

    Y_raw     = st_data(., yname)
    N         = rows(Y_raw)
    K         = cols(xnames)
    X_raw     = st_data(., xnames)
    id_raw    = (idvar != "" ? st_data(., idvar) : J(N, 1, 1))
    t_raw     = st_data(., tvar)
    touse_raw = st_data(., tousevar)

    ect_out = J(N, 1, .)
    for (i = 2; i <= N; i++) {
        if (touse_raw[i] == 0) continue
        if (id_raw[i] != id_raw[i-1]) continue
        if (abs((t_raw[i] - t_raw[i-1]) - delta_t) > 1e-8) continue
        if (missing(Y_raw[i-1]) | rowmissing(X_raw[i-1, .]) > 0) continue
        ect_out[i] = Y_raw[i-1] - X_raw[i-1, .] * theta'
    }
    st_store(., newvar, ect_out)
}

void _ardlflex_p_xb(string scalar newvar, string scalar tousevar, real scalar is_resid)
{
    real colvector Y_raw, id_raw, t_raw, touse_raw, b, xb, out_vec
    real matrix X_raw, fe_mat
    real rowvector q_lags, breaks
    real scalar N, K, p_lag, delta_t, breakslope, add_const, i, g, n_fe, k_min
    string scalar yname, idvar, tvar, gapmode, model_type
    string rowvector xnames
    struct ardlflex_design scalar D

    yname      = st_global("e(depvar)")
    xnames     = tokens(st_global("e(all_xvars)"))
    idvar      = st_global("e(panelvar)")
    tvar       = st_global("e(timevar)")
    gapmode    = st_global("e(gapmode)")
    model_type = st_global("e(model_type)")
    delta_t    = st_numscalar("e(tdelta)")
    p_lag      = st_numscalar("e(lags)")
    breakslope = st_numscalar("e(breakslope)")
    b          = st_matrix("e(b)")'

    Y_raw     = st_data(., yname)
    N         = rows(Y_raw)
    K         = cols(xnames)
    X_raw     = (K > 0 ? st_data(., xnames) : J(N, 0, .))
    id_raw    = (idvar != "" ? st_data(., idvar) : J(N, 1, 1))
    t_raw     = st_data(., tvar)
    touse_raw = st_data(., tousevar)

    q_lags    = (K > 0 ? st_matrix("e(q_lags)") : J(1, 0, .))
    breaks    = (st_global("e(breaks)") != "" ? st_matrix("e(breaks_mat)") : J(1, 0, .))
    add_const = (model_type == "ts" ? 1 : 0)

    D = ardlflex_build_design(Y_raw, X_raw, id_raw, t_raw, J(N, 1, 1), delta_t,
                              p_lag, q_lags, breaks, breakslope, gapmode,
                              add_const, 0, xnames, yname)

    if (D.n_obs == 0) return

    /* Handle potential mismatch if gapmode=="regime" had gaps in est sample but not pred sample */
    if (cols(D.X) == rows(b)) {
        xb = D.X * b
    }
    else {
        k_min = min((cols(D.X), rows(b)))
        xb = D.X[., 1::k_min] * b[1::k_min]
    }

    /* Add panel unit fixed effects alpha_i for DFE and PMG */
    if (model_type == "dfe" | model_type == "pmg") {
        fe_mat = st_matrix("e(fe)")
        n_fe   = rows(fe_mat)
        for (i = 1; i <= D.n_obs; i++) {
            for (g = 1; g <= n_fe; g++) {
                if (D.panel_id[i] == fe_mat[g, 1]) {
                    xb[i] = xb[i] + fe_mat[g, 2]
                    break
                }
            }
        }
    }

    if (is_resid == 1) {
        out_vec = D.y - xb
    }
    else {
        out_vec = xb
    }

    for (i = 1; i <= D.n_obs; i++) {
        if (touse_raw[D.touse_idx[i]] == 0) out_vec[i] = .
    }
    st_store(D.touse_idx, newvar, out_vec)
}

end
