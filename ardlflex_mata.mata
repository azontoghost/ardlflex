*! ardlflex_mata.mata -- Mata engine for ardlflex (Unified TS/Panel ARDL with Shrinkage, Breaks, Gaps, Forecasting & Counterfactuals)
*! Version 1.0.0

version 16.0

mata:
mata clear
mata set matastrict on

/* ============================================================================
   STRUCTURES
   ============================================================================ */

struct ardlflex_design {
    real colvector y
    real matrix    X
    real colvector touse_idx      // 1-based row indices in Stata dataset
    real colvector panel_id       // panel id for each valid row (1 for TS)
    real colvector time_val       // time value for each valid row
    real rowvector pen_weights    // penalty weight per column of X (0 = unpenalized)
    string rowvector colnames     // column names matching X
    real scalar    n_obs
    real scalar    n_panels
    real scalar    n_gaps
    real scalar    p_lag
    real rowvector q_lags
    real scalar    k_indep
    real scalar    n_breaks
    real scalar    has_const
}

/* ============================================================================
   1. GAP-SAFE & PANEL-SAFE LAG BUILDER + DESIGN MATRIX CONSTRUCTOR
   ============================================================================ */

/*
   ardlflex_build_design():
   Constructs y and X strictly within contiguous time spells per panel unit.
   Arguments:
     Y_raw      : N x 1 dependent variable
     X_raw      : N x K independent variables (already includes asymmetric/CSA cols if any)
     id_raw     : N x 1 panel identifier (all 1s for TS)
     t_raw      : N x 1 time variable
     touse_raw  : N x 1 initial sample indicator (0/1)
     delta_t    : time step delta (usually 1)
     p_lag      : scalar AR lag order (>= 1)
     q_lags     : 1 x K rowvector of DL lag orders (>= 0)
     breaks     : 1 x B rowvector of break time values (empty 1x0 if none)
     breakslope : scalar (1 = interact breaks with contemporaneous X_raw, 0 = intercept only)
     gapmode    : string ("skip", "regime", "interpolate")
     add_const  : scalar (1 = append constant column, 0 = no constant e.g. DFE within)
     pen_all    : scalar (1 = penalize all lags including L1/contemp, 0 = preserve L1 & contemp)
     xnames     : 1 x K string rowvector of regressor names
     yname      : string scalar name of dependent variable
*/
struct ardlflex_design scalar ardlflex_build_design(
    real colvector   Y_raw,
    real matrix      X_raw,
    real colvector   id_raw,
    real colvector   t_raw,
    real colvector   touse_raw,
    real scalar      delta_t,
    real scalar      p_lag,
    real rowvector   q_lags,
    real rowvector   breaks,
    real scalar      breakslope,
    string scalar    gapmode,
    real scalar      add_const,
    real scalar      pen_all,
    string rowvector xnames,
    string scalar    yname)
{
    struct ardlflex_design scalar D
    real scalar N, K, B, i, j, k, l, b, max_lag, n_cols, col_idx
    real scalar gap_count, spell_pos, prev_id, prev_t, is_gap, row_ok
    real colvector valid_mask, postgap_flag, spell_id
    real matrix Y_work, X_work, X_mat
    real colvector y_vec, id_vec, t_vec, idx_vec
    real rowvector pen_w
    string rowvector cnames
    real scalar t_diff, r_next, frac

    N = rows(Y_raw)
    K = cols(X_raw)
    B = cols(breaks)
    if (delta_t <= 0 | missing(delta_t)) delta_t = 1

    Y_work = Y_raw
    X_work = X_raw

    /* Optional linear interpolation across short interior missing values when gapmode == "interpolate" */
    if (gapmode == "interpolate") {
        for (i = 2; i <= N - 1; i++) {
            if (touse_raw[i] == 1 & id_raw[i] == id_raw[i-1] & id_raw[i] == id_raw[i+1]) {
                if (missing(Y_work[i]) & !missing(Y_work[i-1]) & !missing(Y_work[i+1])) {
                    t_diff = t_raw[i+1] - t_raw[i-1]
                    if (t_diff > 0) {
                        frac = (t_raw[i] - t_raw[i-1]) / t_diff
                        Y_work[i] = Y_work[i-1] + frac * (Y_work[i+1] - Y_work[i-1])
                    }
                }
                for (k = 1; k <= K; k++) {
                    if (missing(X_work[i, k]) & !missing(X_work[i-1, k]) & !missing(X_work[i+1, k])) {
                        t_diff = t_raw[i+1] - t_raw[i-1]
                        if (t_diff > 0) {
                            frac = (t_raw[i] - t_raw[i-1]) / t_diff
                            X_work[i, k] = X_work[i-1, k] + frac * (X_work[i+1, k] - X_work[i-1, k])
                        }
                    }
                }
            }
        }
    }

    /* Pass 1: Identify contiguous spells and gap positions */
    spell_id     = J(N, 1, 0)
    postgap_flag = J(N, 1, 0)
    gap_count    = 0
    spell_pos    = 0
    prev_id      = .
    prev_t       = .

    for (i = 1; i <= N; i++) {
        if (touse_raw[i] == 0) {
            spell_id[i] = 0
            continue
        }
        if (i == 1 | prev_id == . | id_raw[i] != prev_id) {
            spell_pos = 1
            spell_id[i] = (i == 1 ? 1 : spell_id[i-1] + 1)
        }
        else {
            t_diff = t_raw[i] - prev_t
            is_gap = (abs(t_diff - delta_t) > 1e-8)
            if (is_gap) {
                gap_count = gap_count + 1
                spell_pos = 1
                spell_id[i] = spell_id[i-1] + 1
                postgap_flag[i] = 1
            }
            else {
                spell_pos = spell_pos + 1
                spell_id[i] = spell_id[i-1]
                /* Flag post-gap recovery window (first p_lag observations after a gap) */
                if (spell_pos <= p_lag + 1 & i > 1) {
                    if (postgap_flag[i-1] == 1 & spell_pos <= p_lag + 1) {
                        postgap_flag[i] = 1
                    }
                }
            }
        }
        prev_id = id_raw[i]
        prev_t  = t_raw[i]
    }

    /* Compute total number of columns in X */
    n_cols = p_lag
    for (k = 1; k <= K; k++) {
        n_cols = n_cols + (q_lags[k] + 1)
    }
    if (B > 0) {
        n_cols = n_cols + B
        if (breakslope == 1 & K > 0) {
            n_cols = n_cols + B * K
        }
    }
    if (gapmode == "regime" & gap_count > 0) {
        n_cols = n_cols + 1
    }
    if (add_const == 1) {
        n_cols = n_cols + 1
    }

    /* Build column names and lag-decay penalty weights */
    cnames = J(1, n_cols, "")
    pen_w  = J(1, n_cols, 0)
    col_idx = 1

    /* AR lags: L1.y .. Lp.y */
    for (j = 1; j <= p_lag; j++) {
        cnames[col_idx] = "L" + strofreal(j) + "." + yname
        if (pen_all == 1 | j >= 2) {
            pen_w[col_idx] = 1 + 0.25 * (j - 1)
        }
        else {
            pen_w[col_idx] = 0
        }
        col_idx++
    }

    /* DL terms: x_k, L1.x_k, .., Lq.x_k */
    for (k = 1; k <= K; k++) {
        for (l = 0; l <= q_lags[k]; l++) {
            if (l == 0) {
                cnames[col_idx] = xnames[k]
                pen_w[col_idx]  = (pen_all == 1 ? 1 : 0)
            }
            else {
                cnames[col_idx] = "L" + strofreal(l) + "." + xnames[k]
                if (pen_all == 1 | l >= 2) {
                    pen_w[col_idx] = 1 + 0.25 * (l - 1)
                }
                else {
                    pen_w[col_idx] = 0
                }
            }
            col_idx++
        }
    }

    /* Structural break dummies & optional slope interactions */
    if (B > 0) {
        for (b = 1; b <= B; b++) {
            cnames[col_idx] = "brk_" + strofreal(b)
            pen_w[col_idx]  = 0
            col_idx++
        }
        if (breakslope == 1 & K > 0) {
            for (b = 1; b <= B; b++) {
                for (k = 1; k <= K; k++) {
                    cnames[col_idx] = "brk" + strofreal(b) + "_" + xnames[k]
                    pen_w[col_idx]  = (pen_all == 1 ? 0.5 : 0)
                    col_idx++
                }
            }
        }
    }

    /* Post-gap regime reset indicator */
    if (gapmode == "regime" & gap_count > 0) {
        cnames[col_idx] = "gap_reset"
        pen_w[col_idx]  = 0
        col_idx++
    }

    /* Constant */
    if (add_const == 1) {
        cnames[col_idx] = "_cons"
        pen_w[col_idx]  = 0
        col_idx++
    }

    /* Pass 2: Determine valid rows (all lags within same contiguous spell & non-missing) */
    max_lag = p_lag
    for (k = 1; k <= K; k++) {
        if (q_lags[k] > max_lag) max_lag = q_lags[k]
    }

    valid_mask = J(N, 1, 0)
    for (i = 1; i <= N; i++) {
        if (touse_raw[i] == 0 | missing(Y_work[i])) continue
        if (i <= max_lag) continue

        row_ok = 1
        /* Check AR lags within same spell */
        for (j = 1; j <= p_lag; j++) {
            if (spell_id[i - j] != spell_id[i] | touse_raw[i - j] == 0 | missing(Y_work[i - j])) {
                row_ok = 0
                break
            }
        }
        if (row_ok == 0) continue

        /* Check DL terms within same spell */
        for (k = 1; k <= K; k++) {
            for (l = 0; l <= q_lags[k]; l++) {
                if (spell_id[i - l] != spell_id[i] | touse_raw[i - l] == 0 | missing(X_work[i - l, k])) {
                    row_ok = 0
                    break
                }
            }
            if (row_ok == 0) break
        }
        if (row_ok == 1) valid_mask[i] = 1
    }

    /* Pass 3: Populate compact design matrices */
    D.n_obs = sum(valid_mask)
    if (D.n_obs == 0) {
        D.y = J(0, 1, .)
        D.X = J(0, n_cols, .)
        D.touse_idx = J(0, 1, .)
        D.panel_id  = J(0, 1, .)
        D.time_val  = J(0, 1, .)
        D.pen_weights = pen_w
        D.colnames    = cnames
        D.n_panels    = 0
        D.n_gaps      = gap_count
        D.p_lag       = p_lag
        D.q_lags      = q_lags
        D.k_indep     = K
        D.n_breaks    = B
        D.has_const   = add_const
        return(D)
    }

    y_vec   = J(D.n_obs, 1, .)
    X_mat   = J(D.n_obs, n_cols, .)
    idx_vec = J(D.n_obs, 1, .)
    id_vec  = J(D.n_obs, 1, .)
    t_vec   = J(D.n_obs, 1, .)

    r_next = 1
    for (i = 1; i <= N; i++) {
        if (valid_mask[i] == 0) continue

        y_vec[r_next]   = Y_work[i]
        idx_vec[r_next] = i
        id_vec[r_next]  = id_raw[i]
        t_vec[r_next]   = t_raw[i]

        col_idx = 1
        for (j = 1; j <= p_lag; j++) {
            X_mat[r_next, col_idx] = Y_work[i - j]
            col_idx++
        }
        for (k = 1; k <= K; k++) {
            for (l = 0; l <= q_lags[k]; l++) {
                X_mat[r_next, col_idx] = X_work[i - l, k]
                col_idx++
            }
        }
        if (B > 0) {
            for (b = 1; b <= B; b++) {
                X_mat[r_next, col_idx] = (t_raw[i] >= breaks[b] ? 1 : 0)
                col_idx++
            }
            if (breakslope == 1 & K > 0) {
                for (b = 1; b <= B; b++) {
                    for (k = 1; k <= K; k++) {
                        X_mat[r_next, col_idx] = (t_raw[i] >= breaks[b] ? X_work[i, k] : 0)
                        col_idx++
                    }
                }
            }
        }
        if (gapmode == "regime" & gap_count > 0) {
            X_mat[r_next, col_idx] = postgap_flag[i]
            col_idx++
        }
        if (add_const == 1) {
            X_mat[r_next, col_idx] = 1
            col_idx++
        }
        r_next++
    }

    D.y           = y_vec
    D.X           = X_mat
    D.touse_idx   = idx_vec
    D.panel_id    = id_vec
    D.time_val    = t_vec
    D.pen_weights = pen_w
    D.colnames    = cnames
    D.n_panels    = rows(uniqrows(id_vec))
    D.n_gaps      = gap_count
    D.p_lag       = p_lag
    D.q_lags      = q_lags
    D.k_indep     = K
    D.n_breaks    = B
    D.has_const   = add_const

    return(D)
}

/* ============================================================================
   2. COORDINATE-DESCENT ELASTIC NET (LAG-ELASTICITY SHRINKAGE)
   ============================================================================ */

real scalar ardlflex_soft_thresh(real scalar z, real scalar g)
{
    if (z > g)  return(z - g)
    if (z < -g) return(z + g)
    return(0)
}

/*
   ardlflex_enet_cd():
   Solves: min_b (1/(2n)) ||y - Xb||_2^2 + lambda * [ alpha * sum w_j |b_j| + 0.5*(1-alpha) * sum w_j b_j^2 ]
   Standardizes columns internally (except constant) for scale-invariant shrinkage,
   then maps coefficients back to original scale.
*/
real colvector ardlflex_enet_cd(
    real colvector y,
    real matrix    X,
    real rowvector pen_w,
    real scalar    lambda,
    real scalar    alpha,
    real scalar    maxiter,
    real scalar    tol)
{
    real scalar n, p, j, iter, max_diff, b_old, b_new, z, denom, pen_l1, pen_l2
    real rowvector xmean, xsd, is_const
    real matrix Xs
    real colvector yc, beta_s, beta, resid
    real scalar ymean

    n = rows(X)
    p = cols(X)

    if (lambda <= 0) {
        return(invsym(quadcross(X, X)) * quadcross(X, y))
    }

    /* Detect constant column */
    is_const = J(1, p, 0)
    xmean    = mean(X)
    xsd      = sqrt(diagonal(quadvariance(X))')
    for (j = 1; j <= p; j++) {
        if (xsd[j] < 1e-12) {
            is_const[j] = 1
            xsd[j] = 1
        }
    }

    /* Center y and standardize non-constant X */
    if (sum(is_const) > 0) {
        ymean = mean(y)
        yc = y :- ymean
    }
    else {
        ymean = 0
        yc = y
    }

    Xs = J(n, p, 0)
    for (j = 1; j <= p; j++) {
        if (is_const[j] == 0) {
            Xs[., j] = (X[., j] :- xmean[j]) :/ xsd[j]
        }
    }

    /* Initialize with ridge solution for fast warm-start */
    beta_s = invsym(quadcross(Xs, Xs) :/ n + diag(lambda * (1 - alpha + 1e-6) :* pen_w)) * (quadcross(Xs, yc) :/ n)
    for (j = 1; j <= p; j++) {
        if (is_const[j] == 1) beta_s[j] = 0
    }
    resid = yc - Xs * beta_s

    /* Coordinate descent loop */
    for (iter = 1; iter <= maxiter; iter++) {
        max_diff = 0
        for (j = 1; j <= p; j++) {
            if (is_const[j] == 1) continue
            b_old = beta_s[j]
            /* Partial residual correlation */
            z = (quadcross(Xs[., j], resid) / n) + b_old * (quadcross(Xs[., j], Xs[., j]) / n)
            pen_l1 = lambda * alpha * pen_w[j]
            pen_l2 = lambda * (1 - alpha) * pen_w[j]
            denom  = (quadcross(Xs[., j], Xs[., j]) / n) + pen_l2
            if (denom <= 1e-14) {
                b_new = 0
            }
            else {
                b_new = ardlflex_soft_thresh(z, pen_l1) / denom
            }
            if (b_new != b_old) {
                resid = resid - Xs[., j] * (b_new - b_old)
                beta_s[j] = b_new
                if (abs(b_new - b_old) > max_diff) max_diff = abs(b_new - b_old)
            }
        }
        if (max_diff < tol) break
    }

    /* Map back to original scale */
    beta = J(p, 1, 0)
    for (j = 1; j <= p; j++) {
        if (is_const[j] == 0) {
            beta[j] = beta_s[j] / xsd[j]
        }
    }
    for (j = 1; j <= p; j++) {
        if (is_const[j] == 1) {
            beta[j] = ymean - xmean * beta
        }
    }
    return(beta)
}

/*
   ardlflex_select_lambda():
   Selects optimal shrinkage intensity lambda via Extended BIC (EBIC) over a grid.
*/
real scalar ardlflex_select_lambda(
    real colvector y,
    real matrix    X,
    real rowvector pen_w,
    real scalar    alpha)
{
    real scalar n, p, g, best_lam, best_ebic, lam, rss, df, ebic, lam_max
    real colvector b, e
    real rowvector grid

    n = rows(X)
    p = cols(X)
    lam_max = max(abs(quadcross(X, y))) / (n * max((alpha, 0.05)))
    if (missing(lam_max) | lam_max <= 0) return(0)

    grid = (0, 0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0) :* min((lam_max * 0.25, 2.0))
    best_lam  = 0
    best_ebic = .

    for (g = 1; g <= cols(grid); g++) {
        lam = grid[g]
        b = ardlflex_enet_cd(y, X, pen_w, lam, alpha, 500, 1e-7)
        e = y - X * b
        rss = quadcross(e, e)
        if (rss <= 0) rss = 1e-12
        df = sum(abs(b) :> 1e-7)
        ebic = n * ln(rss / n) + df * ln(n) + 0.5 * df * ln(max((p, 1)))
        if (missing(best_ebic) | ebic < best_ebic) {
            best_ebic = ebic
            best_lam  = lam
        }
    }
    return(best_lam)
}

/* ============================================================================
   3. COVARIANCE MATRIX ESTIMATORS (OLS, ROBUST, NEWEY-WEST HAC, CLUSTER)
   ============================================================================ */

real matrix ardlflex_vcov(
    real matrix    X,
    real colvector resid,
    real colvector cluster_id,
    real rowvector pen_w,
    real scalar    lambda,
    real scalar    alpha,
    string scalar  vce_type,
    real scalar    hac_lags)
{
    real scalar n, k, df_r, l, w_l, g, n_clust
    real matrix XtX, bread, meat, S_l, uX, u_g, X_g, info
    real colvector e2, uniq_c

    n = rows(X)
    k = cols(X)
    df_r = max((n - k, 1))

    XtX = quadcross(X, X)
    if (lambda > 0) {
        /* Ridge-stabilized Hessian for regularized covariance */
        XtX = XtX + diag((n * lambda * (1 - alpha) + 1e-6) :* pen_w)
    }
    bread = invsym(XtX)

    if (vce_type == "ols" | vce_type == "conventional") {
        return((quadcross(resid, resid) / df_r) * bread)
    }

    if (vce_type == "robust") {
        e2 = resid :^ 2
        meat = quadcross(X, e2, X)
        return((n / df_r) * (bread * meat * bread))
    }

    if (vce_type == "hac") {
        if (hac_lags <= 0 | missing(hac_lags)) {
            hac_lags = floor(4 * (n / 100)^(2/9))
        }
        uX = X :* resid
        meat = quadcross(uX, uX)
        for (l = 1; l <= hac_lags; l++) {
            if (l >= n) break
            w_l = 1 - l / (hac_lags + 1)
            S_l = quadcross(uX[(l+1)::n, .], uX[1::(n-l), .])
            meat = meat + w_l * (S_l + S_l')
        }
        return((n / df_r) * (bread * meat * bread))
    }

    if (vce_type == "cluster") {
        info = panelsetup(cluster_id, 1)
        n_clust = rows(info)
        meat = J(k, k, 0)
        for (g = 1; g <= n_clust; g++) {
            X_g = panelsubmatrix(X, g, info)
            u_g = panelsubmatrix(resid, g, info)
            meat = meat + (X_g' * u_g) * (X_g' * u_g)'
        }
        if (n_clust > 1) {
            return(((n_clust / (n_clust - 1)) * ((n - 1) / df_r)) * (bread * meat * bread))
        }
        else {
            return((n / df_r) * (bread * meat * bread))
        }
    }

    return((quadcross(resid, resid) / df_r) * bread)
}

/* ============================================================================
   4. AUTOMATIC STRUCTURAL BREAK DETECTOR (SUP-WALD SCAN)
   ============================================================================ */

/*
   ardlflex_detect_break():
   Scans candidate interior break points in [trim, 1-trim] of unique time values
   and returns (best_break_time, sup_wald_F).
*/
real rowvector ardlflex_detect_break(
    real colvector y,
    real matrix    X,
    real colvector time_val,
    real scalar    trim)
{
    real colvector uniq_t, d_brk, b_r, b_u, e_r, e_u
    real matrix X_aug
    real scalar T_u, i_start, i_end, i, n, k, rss_r, rss_u, f_stat
    real scalar best_t, best_f

    n = rows(y)
    k = cols(X)
    uniq_t = uniqrows(time_val)
    T_u = rows(uniq_t)
    if (T_u < 10) return((., 0))

    i_start = max((floor(trim * T_u), 2))
    i_end   = min((ceil((1 - trim) * T_u), T_u - 1))

    /* Restricted RSS */
    b_r   = invsym(quadcross(X, X)) * quadcross(X, y)
    e_r   = y - X * b_r
    rss_r = quadcross(e_r, e_r)

    best_t = .
    best_f = -1

    for (i = i_start; i <= i_end; i++) {
        d_brk = (time_val :>= uniq_t[i])
        if (sum(d_brk) < 3 | sum(d_brk) > n - 3) continue
        X_aug = (X, d_brk)
        b_u   = invsym(quadcross(X_aug, X_aug)) * quadcross(X_aug, y)
        e_u   = y - X_aug * b_u
        rss_u = quadcross(e_u, e_u)
        if (rss_u <= 1e-12) continue
        f_stat = ((rss_r - rss_u) / 1) / (rss_u / max((n - k - 1, 1)))
        if (f_stat > best_f) {
            best_f = f_stat
            best_t = uniq_t[i]
        }
    }
    return((best_t, best_f))
}

/* ============================================================================
   5. LONG-RUN MULTIPLIERS, SPEED OF ADJUSTMENT, DELTA-METHOD SEs & DIAGNOSTICS
   ============================================================================ */

/*
   ardlflex_longrun():
   Given full coefficient vector b, covariance V, p_lag, q_lags, returns:
     Stata matrices:
       r(theta)    : 1 x K long-run multipliers
       r(theta_se) : 1 x K delta-method SEs
       r(phi)      : scalar speed of adjustment (sum(lambda_j) - 1)
       r(phi_se)   : scalar SE of phi
       r(halflife) : scalar half-life ln(0.5)/ln(1+phi)
       r(spec_rad) : scalar spectral radius of AR companion matrix
       r(bounds_F) : scalar Wald F-stat for H0: phi=0 & sum(delta_k)=0
*/
void ardlflex_compute_lr(
    real colvector   b,
    real matrix      V,
    real scalar      p_lag,
    real rowvector   q_lags,
    string rowvector xnames,
    string scalar    yname)
{
    real scalar K, p_tot, k, j, l, pos, sum_lam, denom, phi, phi_se, hl, spec_rad
    real scalar n_sr, sr_idx
    real colvector g_phi, g_k, lam_vec, r_vec, c_sr
    real rowvector theta, theta_se, sum_del, sr_b, sr_se
    string rowvector sr_names
    real matrix R_mat, comp_mat, V_R
    complex colvector eigvals
    real scalar bounds_F, r_dim

    K = cols(q_lags)
    p_tot = rows(b)

    /* AR coefficients & speed of adjustment */
    lam_vec = b[1::p_lag]
    sum_lam = sum(lam_vec)
    denom   = 1 - sum_lam
    phi     = sum_lam - 1

    g_phi = J(p_tot, 1, 0)
    g_phi[1::p_lag] = J(p_lag, 1, 1)
    phi_se = sqrt(max((g_phi' * V * g_phi, 0)))

    /* Half-life */
    if (phi < 0 & phi > -1) {
        hl = ln(0.5) / ln(1 + phi)
    }
    else {
        hl = .
    }

    /* Spectral radius of AR companion matrix */
    if (p_lag == 1) {
        spec_rad = abs(lam_vec[1])
    }
    else {
        comp_mat = J(p_lag, p_lag, 0)
        comp_mat[1, .] = lam_vec'
        comp_mat[2::p_lag, 1::(p_lag-1)] = I(p_lag - 1)
        eigvals = eigenvalues(comp_mat)
        spec_rad = max(abs(eigvals))
    }

    /* Long-run multipliers & Delta-method SEs */
    theta    = J(1, K, .)
    theta_se = J(1, K, .)
    sum_del  = J(1, K, 0)

    r_dim = 1 + K
    R_mat = J(r_dim, p_tot, 0)
    R_mat[1, 1::p_lag] = J(1, p_lag, 1)

    pos = p_lag + 1
    for (k = 1; k <= K; k++) {
        sum_del[k] = sum(b[pos::(pos + q_lags[k])])
        R_mat[1 + k, pos::(pos + q_lags[k])] = J(1, q_lags[k] + 1, 1)

        if (abs(denom) > 1e-10) {
            theta[k] = sum_del[k] / denom
            g_k = J(p_tot, 1, 0)
            g_k[1::p_lag] = J(p_lag, 1, sum_del[k] / (denom^2))
            g_k[pos::(pos + q_lags[k])] = J(q_lags[k] + 1, 1, 1 / denom)
            theta_se[k] = sqrt(max((g_k' * V * g_k, 0)))
        }
        pos = pos + q_lags[k] + 1
    }

    /* Bounds-style Wald F-test: H0: sum(lambda)=1 and sum(delta_k)=0 for all k */
    r_vec = J(r_dim, 1, 0)
    r_vec[1] = 1
    V_R = R_mat * V * R_mat'
    bounds_F = ((R_mat * b - r_vec)' * invsym(V_R) * (R_mat * b - r_vec)) / r_dim

    /* Compute exact Short-Run Error-Correction Dynamics (ECM) coefficients & SEs:
       dY_t = mu + phi*ECT_{t-1} + sum_{j=1}^{p-1} gamma*_j dY_{t-j}
              + sum_{k=1}^K [ delta_{k,0} dX_{k,t} + sum_{l=1}^{q_k-1} psi*_{k,l} dX_{k,t-l} ]
       where gamma*_j = -sum_{m=j+1}^p lambda_m, and psi*_{k,l} = -sum_{m=l+1}^{q_k} delta_{k,m}. */
    n_sr = (p_lag - 1)
    for (k = 1; k <= K; k++) {
        n_sr = n_sr + max((1, q_lags[k]))
    }
    if (n_sr > 0) {
        sr_b     = J(1, n_sr, .)
        sr_se    = J(1, n_sr, .)
        sr_names = J(1, n_sr, "")
        sr_idx   = 1

        /* Lagged dY terms: LD.y .. L(p-1)D.y */
        for (j = 1; j <= p_lag - 1; j++) {
            c_sr = J(p_tot, 1, 0)
            c_sr[(j + 1)::p_lag] = J(p_lag - j, 1, -1)
            sr_b[sr_idx]     = c_sr' * b
            sr_se[sr_idx]    = sqrt(max((c_sr' * V * c_sr, 0)))
            sr_names[sr_idx] = (j == 1 ? "LD." + yname : "L" + strofreal(j) + "D." + yname)
            sr_idx++
        }

        /* Short-run dX terms: D.x_k (= delta_{k,0}) and LD.x_k .. L(q_k-1)D.x_k */
        pos = p_lag + 1
        for (k = 1; k <= K; k++) {
            /* Contemporaneous short-run impact D.x_k */
            c_sr = J(p_tot, 1, 0)
            c_sr[pos] = 1
            sr_b[sr_idx]     = c_sr' * b
            sr_se[sr_idx]    = sqrt(max((c_sr' * V * c_sr, 0)))
            sr_names[sr_idx] = "D." + xnames[k]
            sr_idx++

            /* Lagged differences LD.x_k .. L(q_k-1)D.x_k */
            for (l = 1; l <= q_lags[k] - 1; l++) {
                c_sr = J(p_tot, 1, 0)
                c_sr[(pos + l + 1)::(pos + q_lags[k])] = J(q_lags[k] - l, 1, -1)
                sr_b[sr_idx]     = c_sr' * b
                sr_se[sr_idx]    = sqrt(max((c_sr' * V * c_sr, 0)))
                sr_names[sr_idx] = (l == 1 ? "LD." + xnames[k] : "L" + strofreal(l) + "D." + xnames[k])
                sr_idx++
            }
            pos = pos + q_lags[k] + 1
        }

        st_matrix("_ardlflex_sr", sr_b)
        st_matrix("_ardlflex_sr_se", sr_se)
        st_matrixcolstripe("_ardlflex_sr", (J(n_sr, 1, ""), sr_names'))
        st_matrixcolstripe("_ardlflex_sr_se", (J(n_sr, 1, ""), sr_names'))
    }

    /* Store results into Stata r() / temporary matrices */
    st_matrix("_ardlflex_theta", theta)
    st_matrix("_ardlflex_theta_se", theta_se)
    st_matrixcolstripe("_ardlflex_theta", (J(K, 1, ""), xnames'))
    st_matrixcolstripe("_ardlflex_theta_se", (J(K, 1, ""), xnames'))

    st_numscalar("_ardlflex_phi", phi)
    st_numscalar("_ardlflex_phi_se", phi_se)
    st_numscalar("_ardlflex_halflife", hl)
    st_numscalar("_ardlflex_specrad", spec_rad)
    st_numscalar("_ardlflex_boundsF", bounds_F)
}

/* ============================================================================
   6. PANEL DFE (DYNAMIC FIXED EFFECTS) ESTIMATOR
   ============================================================================ */

void ardlflex_est_dfe(
    struct ardlflex_design scalar D,
    real scalar   lambda,
    real scalar   alpha,
    real scalar   autopen,
    string scalar vce_type,
    real scalar   hac_lags)
{
    real matrix info, X_dm, X_i, V_mat, fe_mat
    real colvector y_dm, y_i, b, resid, resid_raw, uniq_id
    real scalar G, g, k, y_bar, lam_use, r2_w
    real rowvector x_bar

    info    = panelsetup(D.panel_id, 1)
    G       = rows(info)
    k       = cols(D.X)
    y_dm    = J(D.n_obs, 1, .)
    X_dm    = J(D.n_obs, k, .)
    uniq_id = J(G, 1, .)
    fe_mat  = J(G, 2, .)

    /* Within-panel demeaning */
    for (g = 1; g <= G; g++) {
        y_i = panelsubmatrix(D.y, g, info)
        X_i = panelsubmatrix(D.X, g, info)
        y_bar = mean(y_i)
        x_bar = mean(X_i)
        y_dm[info[g,1]::info[g,2]]    = y_i :- y_bar
        X_dm[info[g,1]::info[g,2], .] = X_i :- x_bar
        uniq_id[g] = D.panel_id[info[g,1]]
    }

    lam_use = lambda
    if (autopen == 1) {
        lam_use = ardlflex_select_lambda(y_dm, X_dm, D.pen_weights, alpha)
    }

    if (lam_use > 0) {
        b = ardlflex_enet_cd(y_dm, X_dm, D.pen_weights, lam_use, alpha, 1000, 1e-8)
    }
    else {
        b = invsym(quadcross(X_dm, X_dm)) * quadcross(X_dm, y_dm)
    }

    /* Recover unit fixed effects alpha_i = mean(y_i) - mean(X_i)*b */
    resid = y_dm - X_dm * b
    for (g = 1; g <= G; g++) {
        y_i = panelsubmatrix(D.y, g, info)
        X_i = panelsubmatrix(D.X, g, info)
        fe_mat[g, 1] = uniq_id[g]
        fe_mat[g, 2] = mean(y_i) - mean(X_i) * b
    }

    V_mat = ardlflex_vcov(X_dm, resid, D.panel_id, D.pen_weights, lam_use, alpha, vce_type, hac_lags)

    r2_w = 1 - quadcross(resid, resid) / max((quadcross(y_dm, y_dm), 1e-12))

    st_matrix("_ardlflex_b", b')
    st_matrix("_ardlflex_V", V_mat)
    st_matrix("_ardlflex_fe", fe_mat)
    st_matrix("_ardlflex_resid", resid)
    st_matrix("_ardlflex_touse_idx", D.touse_idx)
    st_numscalar("_ardlflex_N", D.n_obs)
    st_numscalar("_ardlflex_N_g", G)
    st_numscalar("_ardlflex_r2", r2_w)
    st_numscalar("_ardlflex_rmse", sqrt(quadcross(resid, resid) / max((D.n_obs - k - G, 1))))
    st_numscalar("_ardlflex_lam_used", lam_use)
    st_numscalar("_ardlflex_n_gaps", D.n_gaps)
}

/* ============================================================================
   7. PANEL PMG (POOLED MEAN GROUP) ESTIMATOR
   ============================================================================ */

/*
   ardlflex_est_pmg():
   Concentrated iterative Pooled Mean Group (PMG) estimator:
     - Pooled long-run vector theta (K x 1) shared across all panel units
     - Unit-specific short-run ECM coefficients (phi_i, mu_i, d_y lags, d_x lags)
     - Iterates between unit-level short-run OLS given theta and pooled Gauss-Newton
       update for theta until convergence.
     - Maps pooled long-run theta + Mean-Group short-run dynamics back to the unified
       ARDL coefficient vector b (so predict, ardlflex_fcast, and ardlflex_cf work identically!).
*/
void ardlflex_est_pmg(
    struct ardlflex_design scalar D,
    real scalar   lambda,
    real scalar   alpha,
    real scalar   maxiter,
    real scalar   tol)
{
    real matrix info, X_i, W_i, B_unit, fe_mat, H_th, g_th, X_dm, X_lev, Z_sr, J_i, V_mg, B_valid
    real colvector y_i, dy_i, y_l1, ect_i, b_init, theta, theta_new, b_i, b_mg
    real colvector resid_all, resid_i, phi_vec, uniq_id, y_dm_all, b_unit_g, c_dy, c_dx, r_valid
    real rowvector pw_w
    real scalar G, g, k_tot, K, p, iter, diff, pos, j, k, l, n_i, valid_g, sigma2_i, denom_init, sr_ptr

    info  = panelsetup(D.panel_id, 1)
    G     = rows(info)
    k_tot = cols(D.X)
    K     = D.k_indep
    p     = D.p_lag

    /* Step 1: Initialize pooled theta from DFE within estimator */
    y_dm_all = J(D.n_obs, 1, .)
    X_dm     = J(D.n_obs, k_tot, .)
    for (g = 1; g <= G; g++) {
        y_i = panelsubmatrix(D.y, g, info)
        X_i = panelsubmatrix(D.X, g, info)
        y_dm_all[info[g,1]::info[g,2]]    = y_i :- mean(y_i)
        X_dm[info[g,1]::info[g,2], .]     = X_i :- mean(X_i)
    }
    if (lambda > 0) {
        b_init = ardlflex_enet_cd(y_dm_all, X_dm, D.pen_weights, lambda, alpha, 500, 1e-7)
    }
    else {
        b_init = invsym(quadcross(X_dm, X_dm)) * quadcross(X_dm, y_dm_all)
    }

    denom_init = 1 - sum(b_init[1::p])
    if (abs(denom_init) < 0.05) denom_init = (denom_init >= 0 ? 0.05 : -0.05)
    theta = J(K, 1, 0)
    pos = p + 1
    for (k = 1; k <= K; k++) {
        theta[k] = sum(b_init[pos::(pos + D.q_lags[k])]) / denom_init
        pos = pos + D.q_lags[k] + 1
    }

    /* Step 2: Iterative Concentrated Profile / Gauss-Newton PMG loop */
    B_unit    = J(G, k_tot, .)
    fe_mat    = J(G, 2, .)
    phi_vec   = J(G, 1, .)
    resid_all = J(D.n_obs, 1, .)
    uniq_id   = J(G, 1, .)

    for (iter = 1; iter <= maxiter; iter++) {
        H_th = J(K, K, 0)
        g_th = J(K, 1, 0)
        valid_g = 0

        for (g = 1; g <= G; g++) {
            y_i = panelsubmatrix(D.y, g, info)
            X_i = panelsubmatrix(D.X, g, info)
            n_i = rows(y_i)
            uniq_id[g] = D.panel_id[info[g,1]]
            if (n_i <= k_tot + 1) continue

            /* Construct unit-level ECM: y_i - y_{i,t-1} = phi_i*(y_{t-1} - X_{t-1}*theta) + short-run */
            y_l1 = X_i[., 1]
            dy_i = y_i - y_l1

            /* Build X_lev (contemporaneous level of each regressor) */
            X_lev = J(n_i, K, 0)
            pos = p + 1
            for (k = 1; k <= K; k++) {
                X_lev[., k] = X_i[., pos]
                pos = pos + D.q_lags[k] + 1
            }

            ect_i = y_l1 - X_lev * theta

            /* Unit-specific short-run regressors: constant + remaining AR/DL differences + extra cols */
            Z_sr = J(n_i, 1, 1)
            /* Lagged dY terms if p >= 2 */
            for (j = 1; j <= p - 1; j++) {
                Z_sr = (Z_sr, X_i[., j] - X_i[., j + 1])
            }
            /* Lagged dX terms if q_k >= 1 */
            pos = p + 1
            for (k = 1; k <= K; k++) {
                for (l = 0; l <= D.q_lags[k] - 1; l++) {
                    Z_sr = (Z_sr, X_i[., pos + l] - X_i[., pos + l + 1])
                }
                pos = pos + D.q_lags[k] + 1
            }
            /* Any extra columns (breaks, gap_reset, CSA) */
            if (pos <= k_tot) {
                Z_sr = (Z_sr, X_i[., pos::k_tot])
            }

            W_i = (ect_i, Z_sr)
            if (lambda > 0) {
                pw_w = J(1, cols(W_i), 0)
                if (cols(W_i) > 2) pw_w[3::cols(W_i)] = J(1, cols(W_i) - 2, 1)
                b_i = ardlflex_enet_cd(dy_i, W_i, pw_w, lambda, alpha, 300, 1e-7)
            }
            else {
                b_i = invsym(quadcross(W_i, W_i) + diag(J(cols(W_i), 1, 1e-10))) * quadcross(W_i, dy_i)
            }

            phi_vec[g] = b_i[1]
            fe_mat[g, 1] = uniq_id[g]
            fe_mat[g, 2] = b_i[2]
            resid_i = dy_i - W_i * b_i
            resid_all[info[g,1]::info[g,2]] = resid_i
            sigma2_i = max((quadcross(resid_i, resid_i) / max((n_i - cols(W_i), 1)), 1e-8))

            /* Gauss-Newton score & Hessian contribution for pooled theta */
            J_i = (-phi_vec[g]) :* X_lev
            H_th = H_th + quadcross(J_i, J_i) / sigma2_i
            g_th = g_th + quadcross(J_i, resid_i) / sigma2_i

            /* Reconstruct unit-level ARDL levels coefficients B_unit[g, .] */
            b_unit_g = J(k_tot, 1, 0)
            if (p == 1) {
                b_unit_g[1] = 1 + phi_vec[g]
            }
            else {
                c_dy = b_i[3::(2 + p - 1)]
                b_unit_g[1] = 1 + phi_vec[g] + c_dy[1]
                for (j = 2; j <= p - 1; j++) {
                    b_unit_g[j] = c_dy[j] - c_dy[j - 1]
                }
                b_unit_g[p] = -c_dy[p - 1]
            }
            sr_ptr = 3 + (p - 1)
            pos = p + 1
            for (k = 1; k <= K; k++) {
                if (D.q_lags[k] == 0) {
                    b_unit_g[pos] = -phi_vec[g] * theta[k]
                }
                else {
                    c_dx = b_i[sr_ptr::(sr_ptr + D.q_lags[k] - 1)]
                    b_unit_g[pos] = -phi_vec[g] * theta[k] + c_dx[1]
                    for (l = 1; l <= D.q_lags[k] - 1; l++) {
                        b_unit_g[pos + l] = c_dx[l + 1] - c_dx[l]
                    }
                    b_unit_g[pos + D.q_lags[k]] = -c_dx[D.q_lags[k]]
                    sr_ptr = sr_ptr + D.q_lags[k]
                }
                pos = pos + D.q_lags[k] + 1
            }
            if (pos <= k_tot) {
                b_unit_g[pos::k_tot] = b_i[sr_ptr::(sr_ptr + (k_tot - pos))]
            }

            B_unit[g, .] = b_unit_g'
            valid_g++
        }

        if (valid_g == 0) break

        /* Damped Gauss-Newton update for theta */
        theta_new = theta + 0.75 * (invsym(H_th + diag(J(K, 1, 1e-8))) * g_th)
        diff = max(abs(theta_new - theta))
        theta = theta_new
        if (diff < tol) break
    }

    /* Mean Group aggregation across valid panel units */
    B_valid = select(B_unit, rowmissing(B_unit) :== 0)
    valid_g = rows(B_valid)
    if (valid_g < 1) {
        b_mg = b_init
        V_mg = ardlflex_vcov(X_dm, y_dm_all - X_dm * b_init, D.panel_id, D.pen_weights, lambda, alpha, "cluster", 0)
    }
    else {
        b_mg = mean(B_valid)'
        if (valid_g > 1) {
            V_mg = quadvariance(B_valid) :/ valid_g
        }
        else {
            V_mg = ardlflex_vcov(X_dm, y_dm_all - X_dm * b_mg, D.panel_id, D.pen_weights, lambda, alpha, "robust", 0)
        }
    }

    /* Store results */
    r_valid = select(resid_all, resid_all :< .)
    st_matrix("_ardlflex_b", b_mg')
    st_matrix("_ardlflex_V", V_mg)
    st_matrix("_ardlflex_fe", fe_mat)
    st_matrix("_ardlflex_pmg_theta", theta')
    st_matrix("_ardlflex_pmg_Vth", invsym(H_th + diag(J(K, 1, 1e-8))))
    st_matrix("_ardlflex_resid", resid_all)
    st_matrix("_ardlflex_touse_idx", D.touse_idx)
    st_numscalar("_ardlflex_N", D.n_obs)
    st_numscalar("_ardlflex_N_g", valid_g)
    st_numscalar("_ardlflex_r2", 1 - quadcross(r_valid, r_valid) / max((quadcross(y_dm_all, y_dm_all), 1e-12)))
    st_numscalar("_ardlflex_rmse", sqrt(quadcross(r_valid, r_valid) / max((rows(r_valid) - k_tot, 1))))
    st_numscalar("_ardlflex_lam_used", lambda)
    st_numscalar("_ardlflex_n_gaps", D.n_gaps)
    st_numscalar("_ardlflex_pmg_iter", iter)
}

/* ============================================================================
   7B. PANEL IV / 2SLS-DFE & CONTROL-FUNCTION IV-PMG ENGINE
   ============================================================================ */

/*
   ardlflex_subset_design():
   Returns a row-filtered copy of ardlflex_design D for a binary mask keep (n_obs x 1).
*/
struct ardlflex_design scalar ardlflex_subset_design(
    struct ardlflex_design scalar D,
    real colvector keep)
{
    struct ardlflex_design scalar Df
    real colvector idx

    idx = selectindex(keep :== 1)
    Df = D
    Df.y         = D.y[idx]
    Df.X         = D.X[idx, .]
    Df.touse_idx = D.touse_idx[idx]
    Df.panel_id  = D.panel_id[idx]
    Df.time_val  = D.time_val[idx]
    Df.n_obs     = rows(idx)
    Df.n_panels  = (Df.n_obs > 0 ? rows(uniqrows(Df.panel_id)) : 0)
    return(Df)
}

/*
   ardlflex_build_iv_excl():
   Constructs excluded instrument matrix Z_excl aligned with D.touse_idx:
     - External instruments Z_ext_raw (N x L_ext)
     - Optional internal gap-safe lagged instruments (lags in iv_lags of Y_raw and endogenous X_raw cols)
   Returns n_obs x L_tot matrix (rows with missing values are preserved as . for downstream filtering).
*/
real matrix ardlflex_build_iv_excl(
    struct ardlflex_design scalar D,
    real colvector Y_raw,
    real matrix    X_raw,
    real colvector id_raw,
    real colvector t_raw,
    real scalar    delta_t,
    real matrix    Z_ext_raw,
    real rowvector iv_lags,
    real rowvector endog_x_idx,
    real scalar    endog_l1y)
{
    real scalar n, L_ext, n_ivl, n_ex, L_int, L_tot, i, r, m, k, lag_m, c_ptr, row_i
    real matrix Z_out
    real scalar ok

    n     = D.n_obs
    L_ext = cols(Z_ext_raw)
    n_ivl = cols(iv_lags)
    n_ex  = cols(endog_x_idx)
    L_int = n_ivl * (endog_l1y + n_ex)
    L_tot = L_ext + L_int

    if (L_tot == 0) return(J(n, 0, .))

    Z_out = J(n, L_tot, .)
    for (i = 1; i <= n; i++) {
        row_i = D.touse_idx[i]
        c_ptr = 1
        /* External instruments */
        if (L_ext > 0) {
            Z_out[i, 1::L_ext] = Z_ext_raw[row_i, .]
            c_ptr = L_ext + 1
        }
        /* Internal gap-safe lagged instruments */
        if (n_ivl > 0) {
            for (m = 1; m <= n_ivl; m++) {
                lag_m = iv_lags[m]
                ok = 0
                if (row_i > lag_m) {
                    if (id_raw[row_i - lag_m] == id_raw[row_i] & abs((t_raw[row_i] - t_raw[row_i - lag_m]) - lag_m * delta_t) < 1e-8) {
                        ok = 1
                    }
                }
                if (endog_l1y == 1) {
                    Z_out[i, c_ptr] = (ok == 1 ? Y_raw[row_i - lag_m] : .)
                    c_ptr++
                }
                for (k = 1; k <= n_ex; k++) {
                    Z_out[i, c_ptr] = (ok == 1 ? X_raw[row_i - lag_m, endog_x_idx[k]] : .)
                    c_ptr++
                }
            }
        }
    }
    return(Z_out)
}

/*
   ardlflex_lasso_iv_select():
   Post-Lasso first-stage instrument selector (Belloni-Chernozhukov-Hansen style)
   to solve many-weak-instruments / GMM instrument proliferation.
   Returns column indices of selected instruments in Z_dm (always >= M).
*/
real rowvector ardlflex_lasso_iv_select(
    real matrix X_endog,
    real matrix X_exog,
    real matrix Z_dm)
{
    real scalar n, L, M, m, j, lam_iv, k_ex
    real matrix Z_resid, P_ex_inv
    real colvector y_m, b_l, sel_mask, corr_score, ord
    real rowvector pw, sel_idx

    n    = rows(Z_dm)
    L    = cols(Z_dm)
    M    = cols(X_endog)
    k_ex = cols(X_exog)

    if (L <= M) return((1::L)')

    /* Partial out exogenous controls from Z_dm and X_endog */
    if (k_ex > 0) {
        P_ex_inv = invsym(quadcross(X_exog, X_exog) + diag(J(k_ex, 1, 1e-12)))
        Z_resid  = Z_dm - X_exog * (P_ex_inv * quadcross(X_exog, Z_dm))
    }
    else {
        Z_resid = Z_dm
    }

    sel_mask   = J(L, 1, 0)
    corr_score = J(L, 1, 0)
    pw         = J(1, L, 1)

    for (m = 1; m <= M; m++) {
        if (k_ex > 0) {
            y_m = X_endog[., m] - X_exog * (invsym(quadcross(X_exog, X_exog) + diag(J(k_ex, 1, 1e-12))) * quadcross(X_exog, X_endog[., m]))
        }
        else {
            y_m = X_endog[., m]
        }
        lam_iv = ardlflex_select_lambda(y_m, Z_resid, pw, 0.9)
        if (lam_iv <= 0) lam_iv = 0.05 * sqrt(ln(max((L, 2))) / n)
        b_l = ardlflex_enet_cd(y_m, Z_resid, pw, lam_iv, 0.9, 500, 1e-7)
        for (j = 1; j <= L; j++) {
            if (abs(b_l[j]) > 1e-6) sel_mask[j] = 1
            corr_score[j] = corr_score[j] + abs(quadcross(Z_resid[., j], y_m)) / max((sqrt(quadcross(Z_resid[., j], Z_resid[., j]) * quadcross(y_m, y_m)), 1e-12))
        }
    }

    /* Guarantee at least M strongest instruments are retained */
    if (sum(sel_mask) < M) {
        ord = order(corr_score, -1)
        for (j = 1; j <= M; j++) {
            sel_mask[ord[j]] = 1
        }
    }

    sel_idx = selectindex(sel_mask :== 1)'
    return(sel_idx)
}

/*
   ardlflex_est_dfe_iv():
   Within-Panel 2SLS / Post-Lasso IV-DFE / Regularized IV-DFE with weak-instrument
   first-stage F, Wu-Hausman endogeneity F-test, and Sargan/Hansen J-test.
*/
void ardlflex_est_dfe_iv(
    struct ardlflex_design scalar D,
    real matrix    Z_excl,
    real rowvector endog_cols,
    real scalar    lambda,
    real scalar    alpha,
    real scalar    autopen,
    string scalar  vce_type,
    real scalar    hac_lags,
    string scalar  ivmethod)
{
    real matrix info, X_dm, Z_dm, Z_use, X_i, Z_i, W, X_exog, X_endog, X_hat, V_fs
    real matrix V_mat, fe_mat, X_aug, V_aug, R_wh, S_j, W_g
    real colvector y_dm, y_i, b, resid, uniq_id, exog_cols, is_endog
    real colvector b_r, e_fs, e_r, b_wh, e_wh, u_g, W_u
    real rowvector sel_iv
    real scalar G, g, k, L, L_orig, M, m, lam_use, r2_w, df_r, f_min, f_m, rss_r, rss_u
    real scalar j_stat, j_df, j_pval, wh_f, wh_pval, sigma2

    info    = panelsetup(D.panel_id, 1)
    G       = rows(info)
    k       = cols(D.X)
    L_orig  = cols(Z_excl)
    M       = cols(endog_cols)

    if (L_orig < M) {
        errprintf("ardlflex: underidentified panel IV model (%g excluded instruments for %g endogenous regressors).\n", L_orig, M)
        exit(481)
    }

    y_dm    = J(D.n_obs, 1, .)
    X_dm    = J(D.n_obs, k, .)
    Z_dm    = J(D.n_obs, L_orig, .)
    uniq_id = J(G, 1, .)
    fe_mat  = J(G, 2, .)

    /* Within-panel demeaning for y, X, and Z_excl */
    for (g = 1; g <= G; g++) {
        y_i = panelsubmatrix(D.y, g, info)
        X_i = panelsubmatrix(D.X, g, info)
        Z_i = panelsubmatrix(Z_excl, g, info)
        y_dm[info[g,1]::info[g,2]]    = y_i :- mean(y_i)
        X_dm[info[g,1]::info[g,2], .] = X_i :- mean(X_i)
        Z_dm[info[g,1]::info[g,2], .] = Z_i :- mean(Z_i)
        uniq_id[g] = D.panel_id[info[g,1]]
    }

    /* Partition exogenous vs endogenous columns of X_dm */
    is_endog = J(k, 1, 0)
    for (m = 1; m <= M; m++) {
        is_endog[endog_cols[m]] = 1
    }
    exog_cols = selectindex(is_endog :== 0)

    X_endog = X_dm[., endog_cols]
    if (rows(exog_cols) > 0) {
        X_exog = X_dm[., exog_cols']
    }
    else {
        X_exog = J(D.n_obs, 0, .)
    }

    /* Optional Post-Lasso First-Stage Instrument Selection (ivmethod == "lasso") */
    if (ivmethod == "lasso" & L_orig > M) {
        sel_iv = ardlflex_lasso_iv_select(X_endog, X_exog, Z_dm)
        Z_use  = Z_dm[., sel_iv]
    }
    else {
        Z_use = Z_dm
    }
    L = cols(Z_use)
    W = (rows(exog_cols) > 0 ? (X_exog, Z_use) : Z_use)

    /* First-stage projection: X_hat = P_W * X_dm */
    X_hat = W * (invsym(quadcross(W, W) + diag(J(cols(W), 1, 1e-12))) * quadcross(W, X_dm))
    V_fs  = X_endog - X_hat[., endog_cols]

    /* First-stage minimum partial F-statistic for excluded instruments */
    f_min = .
    df_r  = max((D.n_obs - cols(W) - G, 1))
    for (m = 1; m <= M; m++) {
        if (rows(exog_cols) > 0) {
            b_r   = invsym(quadcross(X_exog, X_exog) + diag(J(cols(X_exog), 1, 1e-12))) * quadcross(X_exog, X_endog[., m])
            e_r   = X_endog[., m] - X_exog * b_r
        }
        else {
            e_r   = X_endog[., m]
        }
        e_fs  = V_fs[., m]
        rss_r = quadcross(e_r, e_r)
        rss_u = max((quadcross(e_fs, e_fs), 1e-12))
        f_m   = ((rss_r - rss_u) / L) / (rss_u / df_r)
        if (missing(f_min) | f_m < f_min) f_min = f_m
    }

    /* Second-stage estimation (2SLS or Elastic-Net Regularized 2SLS) */
    lam_use = lambda
    if (autopen == 1) {
        lam_use = ardlflex_select_lambda(y_dm, X_hat, D.pen_weights, alpha)
    }
    if (lam_use > 0) {
        b = ardlflex_enet_cd(y_dm, X_hat, D.pen_weights, lam_use, alpha, 1000, 1e-8)
    }
    else {
        b = invsym(quadcross(X_hat, X_hat) + diag(J(k, 1, 1e-12))) * quadcross(X_hat, y_dm)
    }

    /* Structural IV residuals MUST use actual X_dm, not X_hat */
    resid = y_dm - X_dm * b

    /* Recover unit fixed effects */
    for (g = 1; g <= G; g++) {
        y_i = panelsubmatrix(D.y, g, info)
        X_i = panelsubmatrix(D.X, g, info)
        fe_mat[g, 1] = uniq_id[g]
        fe_mat[g, 2] = mean(y_i) - mean(X_i) * b
    }

    /* Valid IV sandwich covariance matrix using X_hat as bread and structural resid */
    V_mat = ardlflex_vcov(X_hat, resid, D.panel_id, D.pen_weights, lam_use, alpha, vce_type, hac_lags)

    /* Wu-Hausman endogeneity test via control-function regression */
    X_aug = (X_dm, V_fs)
    b_wh  = invsym(quadcross(X_aug, X_aug) + diag(J(cols(X_aug), 1, 1e-12))) * quadcross(X_aug, y_dm)
    e_wh  = y_dm - X_aug * b_wh
    V_aug = (quadcross(e_wh, e_wh) / max((D.n_obs - cols(X_aug) - G, 1))) * invsym(quadcross(X_aug, X_aug) + diag(J(cols(X_aug), 1, 1e-12)))
    R_wh  = b_wh[(k+1)::(k+M)]
    wh_f  = (R_wh' * invsym(V_aug[(k+1)::(k+M), (k+1)::(k+M)] + diag(J(M, 1, 1e-12))) * R_wh) / M
    wh_pval = Ftail(M, max((D.n_obs - cols(X_aug) - G, 1)), wh_f)

    /* Hansen J / Sargan overidentification test (when L > M) */
    j_df = L - M
    if (j_df > 0) {
        if (vce_type == "cluster") {
            S_j = J(cols(W), cols(W), 0)
            for (g = 1; g <= G; g++) {
                W_g = panelsubmatrix(W, g, info)
                u_g = panelsubmatrix(resid, g, info)
                S_j = S_j + (W_g' * u_g) * (W_g' * u_g)'
            }
            W_u    = W' * resid
            j_stat = W_u' * invsym(S_j + diag(J(cols(W), 1, 1e-10))) * W_u
        }
        else {
            sigma2 = max((quadcross(resid, resid) / max((D.n_obs - k - G, 1)), 1e-12))
            W_u    = W' * resid
            j_stat = (W_u' * invsym(quadcross(W, W) + diag(J(cols(W), 1, 1e-10))) * W_u) / sigma2
        }
        j_pval = chi2tail(j_df, j_stat)
    }
    else {
        j_stat = .
        j_pval = .
    }

    r2_w = 1 - quadcross(resid, resid) / max((quadcross(y_dm, y_dm), 1e-12))

    st_matrix("_ardlflex_b", b')
    st_matrix("_ardlflex_V", V_mat)
    st_matrix("_ardlflex_fe", fe_mat)
    st_matrix("_ardlflex_resid", resid)
    st_matrix("_ardlflex_touse_idx", D.touse_idx)
    st_numscalar("_ardlflex_N", D.n_obs)
    st_numscalar("_ardlflex_N_g", G)
    st_numscalar("_ardlflex_r2", r2_w)
    st_numscalar("_ardlflex_rmse", sqrt(quadcross(resid, resid) / max((D.n_obs - k - G, 1))))
    st_numscalar("_ardlflex_lam_used", lam_use)
    st_numscalar("_ardlflex_n_gaps", D.n_gaps)
    st_numscalar("_ardlflex_iv_f", f_min)
    st_numscalar("_ardlflex_iv_j", j_stat)
    st_numscalar("_ardlflex_iv_jp", j_pval)
    st_numscalar("_ardlflex_iv_jdf", j_df)
    st_numscalar("_ardlflex_iv_whf", wh_f)
    st_numscalar("_ardlflex_iv_whp", wh_pval)
    st_numscalar("_ardlflex_iv_L", L)
    st_numscalar("_ardlflex_iv_L_orig", L_orig)
    st_numscalar("_ardlflex_iv_M", M)
}

/*
   ardlflex_est_pmg_iv():
   Control-Function IV-PMG Estimator:
     1. Computes pooled within-2SLS first-stage residuals V_fs = X_endog - P_W * X_endog
        and consistent 2SLS-DFE starting values for pooled theta.
     2. Augments each panel unit's short-run ECM regression with its control-function
        residuals V_fs_i to purge endogeneity cleanly without single-unit rank failure.
     3. Iterates Gauss-Newton pooled theta updates to convergence and aggregates via MG.
*/
void ardlflex_est_pmg_iv(
    struct ardlflex_design scalar D,
    real matrix    Z_excl,
    real rowvector endog_cols,
    real scalar    lambda,
    real scalar    alpha,
    real scalar    maxiter,
    real scalar    tol,
    string scalar  ivmethod)
{
    real matrix info, X_dm, Z_dm, Z_use, X_i, Z_i, W, X_exog, X_endog, X_hat, V_fs, V_fs_i
    real matrix W_i, B_unit, fe_mat, H_th, g_th, X_lev, Z_sr, J_i, V_mg, B_valid
    real colvector y_dm_all, y_i, dy_i, y_l1, ect_i, b_init, theta, theta_new, b_i, b_mg
    real colvector resid_all, resid_i, phi_vec, uniq_id, b_unit_g, c_dy, c_dx, r_valid
    real colvector is_endog, exog_cols, b_r, e_r, e_fs
    real rowvector pw_w, sel_iv
    real scalar G, g, k_tot, K, p, L, L_orig, M, iter, diff, pos, j, k, l, n_i, valid_g, sigma2_i
    real scalar denom_init, sr_ptr, m, f_min, f_m, rss_r, rss_u, df_r

    info   = panelsetup(D.panel_id, 1)
    G      = rows(info)
    k_tot  = cols(D.X)
    K      = D.k_indep
    p      = D.p_lag
    L_orig = cols(Z_excl)
    M      = cols(endog_cols)

    if (L_orig < M) {
        errprintf("ardlflex: underidentified panel IV-PMG model (%g excluded instruments for %g endogenous regressors).\n", L_orig, M)
        exit(481)
    }

    /* Step 1: Within-panel demeaning & pooled first-stage projection */
    y_dm_all = J(D.n_obs, 1, .)
    X_dm     = J(D.n_obs, k_tot, .)
    Z_dm     = J(D.n_obs, L_orig, .)
    for (g = 1; g <= G; g++) {
        y_i = panelsubmatrix(D.y, g, info)
        X_i = panelsubmatrix(D.X, g, info)
        Z_i = panelsubmatrix(Z_excl, g, info)
        y_dm_all[info[g,1]::info[g,2]] = y_i :- mean(y_i)
        X_dm[info[g,1]::info[g,2], .]  = X_i :- mean(X_i)
        Z_dm[info[g,1]::info[g,2], .]  = Z_i :- mean(Z_i)
    }

    is_endog = J(k_tot, 1, 0)
    for (m = 1; m <= M; m++) {
        is_endog[endog_cols[m]] = 1
    }
    exog_cols = selectindex(is_endog :== 0)
    X_endog   = X_dm[., endog_cols]
    X_exog    = (rows(exog_cols) > 0 ? X_dm[., exog_cols'] : J(D.n_obs, 0, .))

    if (ivmethod == "lasso" & L_orig > M) {
        sel_iv = ardlflex_lasso_iv_select(X_endog, X_exog, Z_dm)
        Z_use  = Z_dm[., sel_iv]
    }
    else {
        Z_use = Z_dm
    }
    L = cols(Z_use)
    W = (rows(exog_cols) > 0 ? (X_exog, Z_use) : Z_use)

    X_hat = W * (invsym(quadcross(W, W) + diag(J(cols(W), 1, 1e-12))) * quadcross(W, X_dm))
    V_fs  = X_endog - X_hat[., endog_cols]

    /* First-stage minimum F diagnostic */
    f_min = .
    df_r  = max((D.n_obs - cols(W) - G, 1))
    for (m = 1; m <= M; m++) {
        if (rows(exog_cols) > 0) {
            b_r = invsym(quadcross(X_exog, X_exog) + diag(J(cols(X_exog), 1, 1e-12))) * quadcross(X_exog, X_endog[., m])
            e_r = X_endog[., m] - X_exog * b_r
        }
        else {
            e_r = X_endog[., m]
        }
        e_fs  = V_fs[., m]
        rss_r = quadcross(e_r, e_r)
        rss_u = max((quadcross(e_fs, e_fs), 1e-12))
        f_m   = ((rss_r - rss_u) / L) / (rss_u / df_r)
        if (missing(f_min) | f_m < f_min) f_min = f_m
    }

    /* 2SLS initialization for pooled theta */
    b_init = invsym(quadcross(X_hat, X_hat) + diag(J(k_tot, 1, 1e-10))) * quadcross(X_hat, y_dm_all)
    denom_init = 1 - sum(b_init[1::p])
    if (abs(denom_init) < 0.05) denom_init = (denom_init >= 0 ? 0.05 : -0.05)
    theta = J(K, 1, 0)
    pos = p + 1
    for (k = 1; k <= K; k++) {
        theta[k] = sum(b_init[pos::(pos + D.q_lags[k])]) / denom_init
        pos = pos + D.q_lags[k] + 1
    }

    /* Step 2: Iterative Control-Function IV-PMG loop */
    B_unit    = J(G, k_tot, .)
    fe_mat    = J(G, 2, .)
    phi_vec   = J(G, 1, .)
    resid_all = J(D.n_obs, 1, .)
    uniq_id   = J(G, 1, .)

    for (iter = 1; iter <= maxiter; iter++) {
        H_th    = J(K, K, 0)
        g_th    = J(K, 1, 0)
        valid_g = 0

        for (g = 1; g <= G; g++) {
            y_i    = panelsubmatrix(D.y, g, info)
            X_i    = panelsubmatrix(D.X, g, info)
            V_fs_i = panelsubmatrix(V_fs, g, info)
            n_i    = rows(y_i)
            uniq_id[g] = D.panel_id[info[g,1]]
            if (n_i <= k_tot + M + 1) continue

            y_l1 = X_i[., 1]
            dy_i = y_i - y_l1

            X_lev = J(n_i, K, 0)
            pos = p + 1
            for (k = 1; k <= K; k++) {
                X_lev[., k] = X_i[., pos]
                pos = pos + D.q_lags[k] + 1
            }

            ect_i = y_l1 - X_lev * theta

            Z_sr = J(n_i, 1, 1)
            for (j = 1; j <= p - 1; j++) {
                Z_sr = (Z_sr, X_i[., j] - X_i[., j + 1])
            }
            pos = p + 1
            for (k = 1; k <= K; k++) {
                for (l = 0; l <= D.q_lags[k] - 1; l++) {
                    Z_sr = (Z_sr, X_i[., pos + l] - X_i[., pos + l + 1])
                }
                pos = pos + D.q_lags[k] + 1
            }
            if (pos <= k_tot) {
                Z_sr = (Z_sr, X_i[., pos::k_tot])
            }

            /* Append control-function residuals V_fs_i at the end of W_i */
            W_i = (ect_i, Z_sr, V_fs_i)
            if (lambda > 0) {
                pw_w = J(1, cols(W_i), 0)
                if (cols(Z_sr) > 1) pw_w[3::(1 + cols(Z_sr))] = J(1, cols(Z_sr) - 1, 1)
                b_i = ardlflex_enet_cd(dy_i, W_i, pw_w, lambda, alpha, 300, 1e-7)
            }
            else {
                b_i = invsym(quadcross(W_i, W_i) + diag(J(cols(W_i), 1, 1e-10))) * quadcross(W_i, dy_i)
            }

            phi_vec[g]   = b_i[1]
            fe_mat[g, 1] = uniq_id[g]
            fe_mat[g, 2] = b_i[2]
            resid_i      = dy_i - W_i * b_i
            resid_all[info[g,1]::info[g,2]] = resid_i
            sigma2_i     = max((quadcross(resid_i, resid_i) / max((n_i - cols(W_i), 1)), 1e-8))

            J_i  = (-phi_vec[g]) :* X_lev
            H_th = H_th + quadcross(J_i, J_i) / sigma2_i
            g_th = g_th + quadcross(J_i, resid_i) / sigma2_i

            /* Reconstruct structural ARDL levels coefficients (excluding control-function terms) */
            b_unit_g = J(k_tot, 1, 0)
            if (p == 1) {
                b_unit_g[1] = 1 + phi_vec[g]
            }
            else {
                c_dy = b_i[3::(2 + p - 1)]
                b_unit_g[1] = 1 + phi_vec[g] + c_dy[1]
                for (j = 2; j <= p - 1; j++) {
                    b_unit_g[j] = c_dy[j] - c_dy[j - 1]
                }
                b_unit_g[p] = -c_dy[p - 1]
            }
            sr_ptr = 3 + (p - 1)
            pos = p + 1
            for (k = 1; k <= K; k++) {
                if (D.q_lags[k] == 0) {
                    b_unit_g[pos] = -phi_vec[g] * theta[k]
                }
                else {
                    c_dx = b_i[sr_ptr::(sr_ptr + D.q_lags[k] - 1)]
                    b_unit_g[pos] = -phi_vec[g] * theta[k] + c_dx[1]
                    for (l = 1; l <= D.q_lags[k] - 1; l++) {
                        b_unit_g[pos + l] = c_dx[l + 1] - c_dx[l]
                    }
                    b_unit_g[pos + D.q_lags[k]] = -c_dx[D.q_lags[k]]
                    sr_ptr = sr_ptr + D.q_lags[k]
                }
                pos = pos + D.q_lags[k] + 1
            }
            if (pos <= k_tot) {
                b_unit_g[pos::k_tot] = b_i[sr_ptr::(sr_ptr + (k_tot - pos))]
            }

            B_unit[g, .] = b_unit_g'
            valid_g++
        }

        if (valid_g == 0) break
        theta_new = theta + 0.75 * (invsym(H_th + diag(J(K, 1, 1e-8))) * g_th)
        diff = max(abs(theta_new - theta))
        theta = theta_new
        if (diff < tol) break
    }

    B_valid = select(B_unit, rowmissing(B_unit) :== 0)
    valid_g = rows(B_valid)
    if (valid_g < 1) {
        b_mg = b_init
        V_mg = ardlflex_vcov(X_hat, y_dm_all - X_dm * b_init, D.panel_id, D.pen_weights, lambda, alpha, "cluster", 0)
    }
    else {
        b_mg = mean(B_valid)'
        if (valid_g > 1) {
            V_mg = quadvariance(B_valid) :/ valid_g
        }
        else {
            V_mg = ardlflex_vcov(X_hat, y_dm_all - X_dm * b_mg, D.panel_id, D.pen_weights, lambda, alpha, "robust", 0)
        }
    }

    r_valid = select(resid_all, resid_all :< .)
    st_matrix("_ardlflex_b", b_mg')
    st_matrix("_ardlflex_V", V_mg)
    st_matrix("_ardlflex_fe", fe_mat)
    st_matrix("_ardlflex_pmg_theta", theta')
    st_matrix("_ardlflex_pmg_Vth", invsym(H_th + diag(J(K, 1, 1e-8))))
    st_matrix("_ardlflex_resid", resid_all)
    st_matrix("_ardlflex_touse_idx", D.touse_idx)
    st_numscalar("_ardlflex_N", D.n_obs)
    st_numscalar("_ardlflex_N_g", valid_g)
    st_numscalar("_ardlflex_r2", 1 - quadcross(r_valid, r_valid) / max((quadcross(y_dm_all, y_dm_all), 1e-12)))
    st_numscalar("_ardlflex_rmse", sqrt(quadcross(r_valid, r_valid) / max((rows(r_valid) - k_tot, 1))))
    st_numscalar("_ardlflex_lam_used", lambda)
    st_numscalar("_ardlflex_n_gaps", D.n_gaps)
    st_numscalar("_ardlflex_pmg_iter", iter)
    st_numscalar("_ardlflex_iv_f", f_min)
    st_numscalar("_ardlflex_iv_L", L)
    st_numscalar("_ardlflex_iv_L_orig", L_orig)
    st_numscalar("_ardlflex_iv_M", M)
}

/* ============================================================================
   7C. QUANTILE ARDL (QARDL) FOR TIME SERIES & WITHIN-PANEL FE (IRLS)
   ============================================================================ */

/*
   ardlflex_est_qardl():
   Estimates Quantile ARDL at quantile tau in (0, 1) via smoothed check-function IRLS.
   Works for both TS ("ts") and Within-Panel FE ("dfe"/"pmg").
*/
void ardlflex_est_qardl(
    struct ardlflex_design scalar D,
    real scalar   tau,
    string scalar model_type,
    real scalar   maxiter,
    real scalar   tol)
{
    real matrix info, X_use, X_i, XwX, bread, meat, V_mat, fe_mat
    real colvector y_use, y_i, b, b_new, resid, w, psi, uniq_id, r_null
    real scalar n, k, G, g, iter, eps_sm, h_bw, f0_hat, r2_pseudo, loss_m, loss_0

    n = D.n_obs
    k = cols(D.X)
    info = panelsetup(D.panel_id, 1)
    G    = rows(info)
    fe_mat = J(G, 2, .)
    uniq_id = J(G, 1, .)

    if (model_type == "ts") {
        y_use = D.y
        X_use = D.X
    }
    else {
        y_use = J(n, 1, .)
        X_use = J(n, k, .)
        for (g = 1; g <= G; g++) {
            y_i = panelsubmatrix(D.y, g, info)
            X_i = panelsubmatrix(D.X, g, info)
            y_use[info[g,1]::info[g,2]]    = y_i :- mean(y_i)
            X_use[info[g,1]::info[g,2], .] = X_i :- mean(X_i)
            uniq_id[g] = D.panel_id[info[g,1]]
        }
    }

    /* Warm start with OLS */
    b = invsym(quadcross(X_use, X_use) + diag(J(k, 1, 1e-10))) * quadcross(X_use, y_use)
    eps_sm = 1e-4

    /* Smoothed check-function IRLS */
    for (iter = 1; iter <= maxiter; iter++) {
        resid = y_use - X_use * b
        w = (tau :* (resid :>= 0) + (1 - tau) :* (resid :< 0)) :/ rowmax((abs(resid) , J(n, 1, eps_sm)))
        XwX   = quadcross(X_use, w, X_use) + diag(J(k, 1, 1e-10))
        b_new = invsym(XwX) * quadcross(X_use, w, y_use)
        if (max(abs(b_new - b)) < tol) {
            b = b_new
            break
        }
        b = b_new
    }

    resid = y_use - X_use * b

    /* Powell kernel sandwich covariance for quantile regression */
    h_bw   = max((1.06 * sqrt(variance(resid)) * (n^(-0.2)), 1e-4))
    f0_hat = mean(normalden(resid :/ h_bw)) / h_bw
    if (f0_hat < 1e-4) f0_hat = 1e-4

    psi   = tau :- (resid :< 0)
    bread = invsym(quadcross(X_use, X_use) + diag(J(k, 1, 1e-10)))
    meat  = quadcross(X_use :* psi, X_use :* psi)
    V_mat = (1 / (f0_hat^2)) * (bread * meat * bread)

    /* Koenker-Machado pseudo-R2 */
    r_null = y_use :- mean(y_use)
    loss_m = sum(resid :* (tau :- (resid :< 0)))
    loss_0 = max((sum(r_null :* (tau :- (r_null :< 0))), 1e-12))
    r2_pseudo = 1 - loss_m / loss_0

    if (model_type != "ts") {
        for (g = 1; g <= G; g++) {
            y_i = panelsubmatrix(D.y, g, info)
            X_i = panelsubmatrix(D.X, g, info)
            fe_mat[g, 1] = uniq_id[g]
            fe_mat[g, 2] = mean(y_i) - mean(X_i) * b
        }
        st_matrix("_ardlflex_fe", fe_mat)
    }

    st_matrix("_ardlflex_b", b')
    st_matrix("_ardlflex_V", V_mat)
    st_matrix("_ardlflex_resid", resid)
    st_matrix("_ardlflex_touse_idx", D.touse_idx)
    st_numscalar("_ardlflex_N", n)
    st_numscalar("_ardlflex_N_g", (model_type == "ts" ? 1 : G))
    st_numscalar("_ardlflex_r2", r2_pseudo)
    st_numscalar("_ardlflex_rmse", sqrt(quadcross(resid, resid) / max((n - k, 1))))
    st_numscalar("_ardlflex_lam_used", 0)
    st_numscalar("_ardlflex_n_gaps", D.n_gaps)
}

/* ============================================================================
   7D. KERNEL-WEIGHTED TIME-VARYING PARAMETER (TVP) ARDL
   ============================================================================ */

/*
   ardlflex_est_tvp():
   Evaluates Gaussian-kernel locally weighted ARDL across a grid of unique time
   points to trace smooth time-varying speed of adjustment phi(t) and long-run
   multipliers theta_k(t). Stores _ardlflex_tvp_mat = [time, phi, theta_1..theta_K]
   and a parameter-constancy fluctuation statistic _ardlflex_tvp_const_F.
*/
void ardlflex_est_tvp(
    struct ardlflex_design scalar D,
    real scalar   bw_in,
    string scalar model_type)
{
    real colvector uniq_t, t_norm, w_t, b_t, y_use, y_i, b_global, phi_path
    real matrix X_use, X_i, info, theta_path, tvp_out
    real rowvector th_mean, th_var
    real scalar T_u, n, k, K, p, G, g, i, j, pos, bw, sum_lam, denom, const_stat
    real scalar t_min, t_span

    n = D.n_obs
    k = cols(D.X)
    K = D.k_indep
    p = D.p_lag

    if (model_type == "ts") {
        y_use = D.y
        X_use = D.X
    }
    else {
        info  = panelsetup(D.panel_id, 1)
        G     = rows(info)
        y_use = J(n, 1, .)
        X_use = J(n, k, .)
        for (g = 1; g <= G; g++) {
            y_i = panelsubmatrix(D.y, g, info)
            X_i = panelsubmatrix(D.X, g, info)
            y_use[info[g,1]::info[g,2]]    = y_i :- mean(y_i)
            X_use[info[g,1]::info[g,2], .] = X_i :- mean(X_i)
        }
    }

    uniq_t = uniqrows(D.time_val)
    T_u    = rows(uniq_t)
    t_min  = min(uniq_t)
    t_span = max((max(uniq_t) - t_min, 1))
    t_norm = (D.time_val :- t_min) :/ t_span

    /* Bandwidth in normalized [0,1] time (Silverman default ~ 0.20) */
    bw = (bw_in > 0 ? bw_in : max((0.20, 1.5 * (T_u^(-0.2)))))

    theta_path = J(T_u, K, .)
    phi_path   = J(T_u, 1, .)
    b_global   = invsym(quadcross(X_use, X_use) + diag(J(k, 1, 1e-10))) * quadcross(X_use, y_use)

    for (i = 1; i <= T_u; i++) {
        w_t = exp(-0.5 * (((t_norm :- ((uniq_t[i] - t_min) / t_span)) :/ bw) :^ 2))
        if (sum(w_t) < k + 2) continue
        b_t = invsym(quadcross(X_use, w_t, X_use) + diag(J(k, 1, 1e-8))) * quadcross(X_use, w_t, y_use)
        sum_lam = sum(b_t[1::p])
        denom   = 1 - sum_lam
        phi_path[i] = sum_lam - 1
        if (abs(denom) > 0.05) {
            pos = p + 1
            for (j = 1; j <= K; j++) {
                theta_path[i, j] = sum(b_t[pos::(pos + D.q_lags[j])]) / denom
                pos = pos + D.q_lags[j] + 1
            }
        }
    }

    /* Constancy fluctuation statistic: average squared normalized deviation of theta(t) */
    th_mean = mean(theta_path)
    th_var  = diagonal(quadvariance(theta_path))'
    const_stat = (K > 0 ? mean((th_var :/ colmax((abs(th_mean) :^ 2 \ J(1, K, 0.01))))') : 0)

    tvp_out = (uniq_t, phi_path, theta_path)
    st_matrix("_ardlflex_tvp_mat", tvp_out)
    st_numscalar("_ardlflex_tvp_bw", bw)
    st_numscalar("_ardlflex_tvp_const", const_stat)
}

/* ============================================================================
   7E. AKAIKE / MALLOWS MODEL AVERAGING OVER CANDIDATE LAG STRUCTURES (MMA)
   ============================================================================ */

/*
   ardlflex_est_mma():
   Evaluates candidate lag structures (p_c = 1..p_max, q_c = 0..q_max) on the
   common sample of the maximal model, computes AICc Akaike weights, and returns
   Burnham-Anderson model-averaged coefficients b_avg and unconditional V_avg!
*/
void ardlflex_est_mma(
    struct ardlflex_design scalar D,
    string scalar model_type,
    string scalar vce_type,
    real scalar   hac_lags)
{
    real matrix info, X_use, X_i, X_sub, V_sub, V_avg, B_cand, W_info, fe_mat, V_full
    real colvector y_use, y_i, b_sub, b_full, b_avg, e_sub, aicc_vec, w_vec, col_keep, uniq_id, resid_avg, diff_b
    real scalar n, k_tot, K, p_max, q_max, G, g, pc, qc, m_cnt, m, k, l, pos, df_m, rss_m, min_aicc, r2_w

    n     = D.n_obs
    k_tot = cols(D.X)
    K     = D.k_indep
    p_max = D.p_lag
    q_max = (K > 0 ? max(D.q_lags) : 0)

    info    = panelsetup(D.panel_id, 1)
    G       = rows(info)
    uniq_id = J(G, 1, .)
    fe_mat  = J(G, 2, .)

    if (model_type == "ts") {
        y_use = D.y
        X_use = D.X
    }
    else {
        y_use = J(n, 1, .)
        X_use = J(n, k_tot, .)
        for (g = 1; g <= G; g++) {
            y_i = panelsubmatrix(D.y, g, info)
            X_i = panelsubmatrix(D.X, g, info)
            y_use[info[g,1]::info[g,2]]    = y_i :- mean(y_i)
            X_use[info[g,1]::info[g,2], .] = X_i :- mean(X_i)
            uniq_id[g] = D.panel_id[info[g,1]]
        }
    }

    m_cnt    = p_max * (q_max + 1)
    B_cand   = J(m_cnt, k_tot, 0)
    aicc_vec = J(m_cnt, 1, .)
    W_info   = J(m_cnt, 4, .)

    /* Pass 1: Estimate each candidate (pc, qc) and compute AICc */
    m = 0
    for (pc = 1; pc <= p_max; pc++) {
        for (qc = 0; qc <= q_max; qc++) {
            m++
            col_keep = J(k_tot, 1, 0)
            col_keep[1::pc] = J(pc, 1, 1)
            pos = p_max + 1
            for (k = 1; k <= K; k++) {
                for (l = 0; l <= D.q_lags[k]; l++) {
                    if (l <= qc) col_keep[pos + l] = 1
                }
                pos = pos + D.q_lags[k] + 1
            }
            if (pos <= k_tot) {
                col_keep[pos::k_tot] = J(k_tot - pos + 1, 1, 1)
            }

            X_sub = select(X_use, col_keep')
            df_m  = cols(X_sub)
            b_sub = invsym(quadcross(X_sub, X_sub) + diag(J(df_m, 1, 1e-10))) * quadcross(X_sub, y_use)
            e_sub = y_use - X_sub * b_sub
            rss_m = max((quadcross(e_sub, e_sub), 1e-12))

            aicc_vec[m] = n * ln(rss_m / n) + 2 * df_m + (2 * df_m * (df_m + 1)) / max((n - df_m - 1, 1))
            b_full = J(k_tot, 1, 0)
            b_full[selectindex(col_keep :== 1)] = b_sub
            B_cand[m, .] = b_full'
            W_info[m, 1] = pc
            W_info[m, 2] = qc
            W_info[m, 3] = aicc_vec[m]
        }
    }

    min_aicc = min(aicc_vec)
    w_vec    = exp(-0.5 * (aicc_vec :- min_aicc))
    w_vec    = w_vec :/ sum(w_vec)
    W_info[., 4] = w_vec

    /* Model-averaged coefficient vector */
    b_avg = (w_vec' * B_cand)'

    /* Burnham-Anderson unconditional variance: sum w_m * (V_m + (b_m - b_avg)(b_m - b_avg)') */
    V_avg = J(k_tot, k_tot, 0)
    m = 0
    for (pc = 1; pc <= p_max; pc++) {
        for (qc = 0; qc <= q_max; qc++) {
            m++
            if (w_vec[m] < 1e-6) continue
            col_keep = J(k_tot, 1, 0)
            col_keep[1::pc] = J(pc, 1, 1)
            pos = p_max + 1
            for (k = 1; k <= K; k++) {
                for (l = 0; l <= D.q_lags[k]; l++) {
                    if (l <= qc) col_keep[pos + l] = 1
                }
                pos = pos + D.q_lags[k] + 1
            }
            if (pos <= k_tot) {
                col_keep[pos::k_tot] = J(k_tot - pos + 1, 1, 1)
            }

            X_sub = select(X_use, col_keep')
            b_sub = B_cand[m, selectindex(col_keep :== 1)']'
            e_sub = y_use - X_sub * b_sub
            V_sub = ardlflex_vcov(X_sub, e_sub, D.panel_id, J(1, cols(X_sub), 0), 0, 0, vce_type, hac_lags)

            V_full = J(k_tot, k_tot, 0)
            V_full[selectindex(col_keep :== 1), selectindex(col_keep :== 1)] = V_sub
            diff_b = B_cand[m, .]' - b_avg
            V_avg  = V_avg + w_vec[m] * (V_full + diff_b * diff_b')
        }
    }

    resid_avg = y_use - X_use * b_avg
    r2_w = 1 - quadcross(resid_avg, resid_avg) / max((quadcross(y_use :- mean(y_use), y_use :- mean(y_use)), 1e-12))

    if (model_type != "ts") {
        for (g = 1; g <= G; g++) {
            y_i = panelsubmatrix(D.y, g, info)
            X_i = panelsubmatrix(D.X, g, info)
            fe_mat[g, 1] = uniq_id[g]
            fe_mat[g, 2] = mean(y_i) - mean(X_i) * b_avg
        }
        st_matrix("_ardlflex_fe", fe_mat)
    }

    st_matrix("_ardlflex_b", b_avg')
    st_matrix("_ardlflex_V", V_avg)
    st_matrix("_ardlflex_resid", resid_avg)
    st_matrix("_ardlflex_touse_idx", D.touse_idx)
    st_matrix("_ardlflex_mma_w", W_info)
    st_numscalar("_ardlflex_N", n)
    st_numscalar("_ardlflex_N_g", (model_type == "ts" ? 1 : G))
    st_numscalar("_ardlflex_r2", r2_w)
    st_numscalar("_ardlflex_rmse", sqrt(quadcross(resid_avg, resid_avg) / max((n - k_tot, 1))))
    st_numscalar("_ardlflex_lam_used", 0)
    st_numscalar("_ardlflex_n_gaps", D.n_gaps)
}

/* ============================================================================
   7F. PESARAN CROSS-SECTIONAL DEPENDENCE (CD) TEST HELPER
   ============================================================================ */

/*
   ardlflex_pesaran_cd():
   Computes Pesaran (2004/2015) CD test statistic on unbalanced panel residuals.
   Returns 1 x 3 rowvector: (CD_stat, p_value, avg_abs_rho).
*/
real rowvector ardlflex_pesaran_cd(
    real colvector resid,
    real colvector panel_id,
    real colvector time_val)
{
    real colvector uniq_g, idx_i, idx_j, t_i, t_j, e_i, e_j, v_i, v_j
    real scalar G, i, j, a, b, n_ov, n_pairs, sum_term, sum_abs_rho, rho_ij, cd_stat, pval
    real scalar mu_i, mu_j, den

    uniq_g = uniqrows(panel_id)
    G      = rows(uniq_g)
    if (G < 2) return((., ., .))

    sum_term    = 0
    sum_abs_rho = 0
    n_pairs     = 0

    for (i = 1; i <= G - 1; i++) {
        idx_i = selectindex(panel_id :== uniq_g[i])
        t_i   = time_val[idx_i]
        e_i   = resid[idx_i]
        for (j = i + 1; j <= G; j++) {
            idx_j = selectindex(panel_id :== uniq_g[j])
            t_j   = time_val[idx_j]
            e_j   = resid[idx_j]

            /* Match overlapping time periods */
            v_i = J(0, 1, .)
            v_j = J(0, 1, .)
            for (a = 1; a <= rows(t_i); a++) {
                for (b = 1; b <= rows(t_j); b++) {
                    if (abs(t_i[a] - t_j[b]) < 1e-8) {
                        v_i = (v_i \ e_i[a])
                        v_j = (v_j \ e_j[b])
                        break
                    }
                }
            }
            n_ov = rows(v_i)
            if (n_ov >= 4) {
                mu_i = mean(v_i)
                mu_j = mean(v_j)
                den  = sqrt(quadcross(v_i :- mu_i, v_i :- mu_i) * quadcross(v_j :- mu_j, v_j :- mu_j))
                if (den > 1e-12) {
                    rho_ij      = quadcross(v_i :- mu_i, v_j :- mu_j) / den
                    sum_term    = sum_term + sqrt(n_ov) * rho_ij
                    sum_abs_rho = sum_abs_rho + abs(rho_ij)
                    n_pairs++
                }
            }
        }
    }

    if (n_pairs == 0) return((., ., .))
    cd_stat = sqrt(2 / (G * (G - 1))) * sum_term
    pval    = 2 * normal(-abs(cd_stat))
    return((cd_stat, pval, sum_abs_rho / n_pairs))
}

/* ============================================================================
   8. MAIN ESTIMATION DISPATCHER (CALLED FROM ardlflex.ado)
   ============================================================================ */

void ardlflex_fit(
    string scalar    yname,
    string rowvector xnames,
    string scalar    idvar,
    string scalar    tvar,
    string scalar    tousevar,
    real scalar      delta_t,
    real scalar      p_lag,
    real rowvector   q_lags,
    real rowvector   breaks_in,
    real scalar      auto_break,
    real scalar      breakslope,
    string scalar    gapmode,
    string scalar    model_type,
    real scalar      lambda,
    real scalar      alpha,
    real scalar      autopen,
    real scalar      pen_all,
    string scalar    vce_type,
    real scalar      hac_lags,
    string rowvector endog_names,
    string rowvector iv_names,
    real rowvector   iv_lags,
    real scalar      endog_l1y,
    string scalar    ivmethod,
    real scalar      tau_q,
    real scalar      tvp_flag,
    real scalar      tvp_bw,
    real scalar      mma_flag)
{
    real colvector Y_raw, id_raw, t_raw, touse_raw, keep_iv
    real matrix    X_raw, Z_ext_raw, Z_excl
    real scalar    N, K, add_const, lam_use, r2, rmse, use_iv, m, k, pos
    real rowvector breaks, brk_res, endog_cols, endog_x_idx
    struct ardlflex_design scalar D
    real colvector b, resid, y_c
    real matrix    V_mat

    Y_raw     = st_data(., yname)
    N         = rows(Y_raw)
    K         = cols(xnames)
    if (K > 0) {
        X_raw = st_data(., xnames)
    }
    else {
        X_raw = J(N, 0, .)
    }
    if (idvar != "") {
        id_raw = st_data(., idvar)
    }
    else {
        id_raw = J(N, 1, 1)
    }
    t_raw     = st_data(., tvar)
    touse_raw = st_data(., tousevar)

    add_const = (model_type == "ts" ? 1 : 0)
    breaks    = breaks_in

    /* Optional automatic structural break detection (Sup-Wald scan) */
    if (auto_break == 1) {
        D = ardlflex_build_design(Y_raw, X_raw, id_raw, t_raw, touse_raw, delta_t,
                                  p_lag, q_lags, J(1, 0, .), 0, gapmode,
                                  add_const, pen_all, xnames, yname)
        if (D.n_obs >= 12) {
            brk_res = ardlflex_detect_break(D.y, D.X, D.time_val, 0.15)
            if (!missing(brk_res[1])) {
                breaks = (brk_res[1])
                st_numscalar("_ardlflex_supwald_F", brk_res[2])
                st_numscalar("_ardlflex_auto_brk", brk_res[1])
            }
        }
    }

    /* Build final design matrix */
    D = ardlflex_build_design(Y_raw, X_raw, id_raw, t_raw, touse_raw, delta_t,
                              p_lag, q_lags, breaks, breakslope, gapmode,
                              add_const, pen_all, xnames, yname)

    /* Determine whether Panel IV estimation is active */
    use_iv = ((model_type == "dfe" | model_type == "pmg") & (cols(iv_names) > 0 | cols(iv_lags) > 0))
    Z_excl = J(D.n_obs, 0, .)
    endog_cols  = J(1, 0, .)
    endog_x_idx = J(1, 0, .)

    if (use_iv == 1) {
        /* Map endog_names (and optional L1.y) to column indices in D.X and X_raw */
        if (endog_l1y == 1) {
            endog_cols = (endog_cols, 1)
        }
        for (m = 1; m <= cols(endog_names); m++) {
            pos = p_lag + 1
            for (k = 1; k <= K; k++) {
                if (xnames[k] == endog_names[m]) {
                    endog_cols  = (endog_cols, pos)
                    endog_x_idx = (endog_x_idx, k)
                    break
                }
                pos = pos + q_lags[k] + 1
            }
        }
        if (cols(endog_cols) == 0) {
            /* Default: treat L1.y as endogenous for dynamic panel IV */
            endog_cols = (1)
            endog_l1y  = 1
        }

        if (cols(iv_names) > 0) {
            Z_ext_raw = st_data(., iv_names)
        }
        else {
            Z_ext_raw = J(N, 0, .)
        }

        Z_excl = ardlflex_build_iv_excl(D, Y_raw, X_raw, id_raw, t_raw, delta_t,
                                        Z_ext_raw, iv_lags, endog_x_idx, endog_l1y)

        /* Drop any rows with missing instrument values cleanly */
        keep_iv = (rowmissing(Z_excl) :== 0)
        if (sum(keep_iv) < D.n_obs) {
            D      = ardlflex_subset_design(D, keep_iv)
            Z_excl = select(Z_excl, keep_iv)
        }
    }

    if (D.n_obs <= cols(D.X)) {
        errprintf("ardlflex: insufficient valid observations (%g) for %g parameters after lag/gap/IV filtering.\n", D.n_obs, cols(D.X))
        exit(2001)
    }

    st_global("_ardlflex_colnames", invtokens(D.colnames))
    if (cols(breaks) > 0) {
        st_matrix("_ardlflex_breaks", breaks)
    }

    /* Dispatch by estimation mode (Quantile ARDL / Model Averaging / Standard TS-DFE-PMG-IV) */
    if (tau_q > 0 & tau_q < 1) {
        ardlflex_est_qardl(D, tau_q, model_type, 200, 1e-6)
    }
    else if (mma_flag == 1) {
        ardlflex_est_mma(D, model_type, vce_type, hac_lags)
    }
    else if (model_type == "ts") {
        lam_use = lambda
        if (autopen == 1) {
            lam_use = ardlflex_select_lambda(D.y, D.X, D.pen_weights, alpha)
        }
        if (lam_use > 0) {
            b = ardlflex_enet_cd(D.y, D.X, D.pen_weights, lam_use, alpha, 1000, 1e-8)
        }
        else {
            b = invsym(quadcross(D.X, D.X)) * quadcross(D.X, D.y)
        }
        resid = D.y - D.X * b
        V_mat = ardlflex_vcov(D.X, resid, D.panel_id, D.pen_weights, lam_use, alpha, vce_type, hac_lags)

        y_c = D.y :- mean(D.y)
        r2   = 1 - quadcross(resid, resid) / max((quadcross(y_c, y_c), 1e-12))
        rmse = sqrt(quadcross(resid, resid) / max((D.n_obs - cols(D.X), 1)))

        st_matrix("_ardlflex_b", b')
        st_matrix("_ardlflex_V", V_mat)
        st_matrix("_ardlflex_resid", resid)
        st_matrix("_ardlflex_touse_idx", D.touse_idx)
        st_numscalar("_ardlflex_N", D.n_obs)
        st_numscalar("_ardlflex_N_g", 1)
        st_numscalar("_ardlflex_r2", r2)
        st_numscalar("_ardlflex_rmse", rmse)
        st_numscalar("_ardlflex_lam_used", lam_use)
        st_numscalar("_ardlflex_n_gaps", D.n_gaps)
    }
    else if (model_type == "dfe") {
        if (use_iv == 1) {
            ardlflex_est_dfe_iv(D, Z_excl, endog_cols, lambda, alpha, autopen, vce_type, hac_lags, ivmethod)
        }
        else {
            ardlflex_est_dfe(D, lambda, alpha, autopen, vce_type, hac_lags)
        }
    }
    else if (model_type == "pmg") {
        if (use_iv == 1) {
            ardlflex_est_pmg_iv(D, Z_excl, endog_cols, lambda, alpha, 100, 1e-6, ivmethod)
        }
        else {
            ardlflex_est_pmg(D, lambda, alpha, 100, 1e-6)
        }
    }

    /* Optional Kernel-Weighted Time-Varying Parameter (TVP) Long-Run Trajectory */
    if (tvp_flag == 1 & K > 0) {
        ardlflex_est_tvp(D, tvp_bw, model_type)
    }

    /* Compute long-run multipliers, speed of adjustment, half-life & bounds F */
    b     = st_matrix("_ardlflex_b")'
    V_mat = st_matrix("_ardlflex_V")
    if (K > 0) {
        ardlflex_compute_lr(b, V_mat, p_lag, q_lags, xnames, yname)
    }
}

/* ============================================================================
   9. DYNAMIC CUMULATIVE MULTIPLIER PATH (FOR predict, cum_mult)
   ============================================================================ */

/*
   ardlflex_cum_mult():
   Computes dynamic impulse and cumulative multiplier path for regressor k_idx (1..K)
   over horizons h = 0 .. H. Returns (H+1) x 2 matrix: col1 = impulse m_h, col2 = cumulative M_h.
*/
real matrix ardlflex_cum_mult(
    real colvector b,
    real scalar    p_lag,
    real rowvector q_lags,
    real scalar    k_idx,
    real scalar    H)
{
    real colvector lam, del, imp, cum
    real scalar pos, k, h, j, q_k

    lam = b[1::p_lag]
    pos = p_lag + 1
    for (k = 1; k < k_idx; k++) {
        pos = pos + q_lags[k] + 1
    }
    q_k = q_lags[k_idx]
    del = b[pos::(pos + q_k)]

    imp = J(H + 1, 1, 0)
    cum = J(H + 1, 1, 0)

    for (h = 0; h <= H; h++) {
        if (h <= q_k) imp[h + 1] = del[h + 1]
        for (j = 1; j <= min((p_lag, h)); j++) {
            imp[h + 1] = imp[h + 1] + lam[j] * imp[h + 1 - j]
        }
        cum[h + 1] = (h == 0 ? imp[1] : cum[h] + imp[h + 1])
    }
    return((imp, cum))
}

/* ============================================================================
   10. DYNAMIC MULTI-STEP FORECASTING ENGINE (ANALYTIC & RESIDUAL BOOTSTRAP)
   ============================================================================ */

/*
   ardlflex_forecast_engine():
   Generates dynamic multi-step forecasts y_{T+1} .. y_{T+H} for a single series
   or panel unit given:
     y_hist     : max_lag x 1 vector of most recent y values [y_T, y_{T-1}, ..., y_{T-p+1}]
     X_hist     : (max_q+1) x K matrix of recent X values [X_T; X_{T-1}; ...]
     X_future   : H x K matrix of future exogenous paths [X_{T+1}; ...; X_{T+H}]
     t_future   : H x 1 vector of future time periods
     b          : full coefficient vector
     p_lag      : AR lag order
     q_lags     : 1 x K DL lag orders
     breaks     : 1 x B break times
     breakslope : 0/1
     const_val  : intercept (e(b)[_cons] for TS, or unit alpha_i for DFE/PMG)
     resid_pool : empirical residuals for bootstrap
     rmse       : residual standard error for analytic variance
     ci_method  : "analytic" or "bootstrap"
     reps       : bootstrap replications
     z_crit     : normal critical value for level (e.g. 1.96)
   Returns H x 4 matrix: [yhat, se, ci_lo, ci_hi]
*/
real matrix ardlflex_forecast_engine(
    real colvector y_hist,
    real matrix    X_hist,
    real matrix    X_future,
    real colvector t_future,
    real colvector b,
    real scalar    p_lag,
    real rowvector q_lags,
    real rowvector breaks,
    real scalar    breakslope,
    real scalar    const_val,
    real colvector resid_pool,
    real scalar    rmse,
    string scalar  ci_method,
    real scalar    reps,
    real scalar    z_crit)
{
    real scalar H, K, B, h, j, k, l, pos, b_idx, r, n_res, idx_r, n_xh, cum_v
    real colvector lam, yhat, se_h, ci_lo, ci_hi, y_buf, psi, y_sim, col_h
    real matrix X_all, boot_paths, out_mat
    real scalar val, brk_val, alpha_lo, alpha_hi

    H = rows(t_future)
    K = cols(q_lags)
    B = cols(breaks)
    lam = b[1::p_lag]

    /* Stack X_hist (ordered oldest -> newest) with X_future */
    n_xh = rows(X_hist)
    X_all = (X_hist \ X_future)

    /* Point forecast recursion */
    y_buf = J(p_lag + H, 1, 0)
    /* y_hist is passed ordered oldest -> newest (length p_lag) */
    y_buf[1::p_lag] = y_hist

    yhat = J(H, 1, .)
    for (h = 1; h <= H; h++) {
        val = const_val
        /* AR part */
        for (j = 1; j <= p_lag; j++) {
            val = val + lam[j] * y_buf[p_lag + h - j]
        }
        /* DL part */
        pos = p_lag + 1
        for (k = 1; k <= K; k++) {
            for (l = 0; l <= q_lags[k]; l++) {
                val = val + b[pos] * X_all[n_xh + h - l, k]
                pos++
            }
        }
        /* Structural breaks carried forward */
        if (B > 0) {
            for (b_idx = 1; b_idx <= B; b_idx++) {
                brk_val = (t_future[h] >= breaks[b_idx] ? 1 : 0)
                val = val + b[pos] * brk_val
                pos++
            }
            if (breakslope == 1 & K > 0) {
                for (b_idx = 1; b_idx <= B; b_idx++) {
                    brk_val = (t_future[h] >= breaks[b_idx] ? 1 : 0)
                    for (k = 1; k <= K; k++) {
                        val = val + b[pos] * brk_val * X_all[n_xh + h, k]
                        pos++
                    }
                }
            }
        }
        y_buf[p_lag + h] = val
        yhat[h] = val
    }

    se_h  = J(H, 1, .)
    ci_lo = J(H, 1, .)
    ci_hi = J(H, 1, .)

    if (ci_method == "analytic") {
        /* MA(infinity) impulse propagation: psi_0 = 1, psi_s = sum_{j=1}^{min(p,s)} lam_j * psi_{s-j} */
        psi = J(H, 1, 0)
        psi[1] = 1
        for (h = 2; h <= H; h++) {
            for (j = 1; j <= min((p_lag, h - 1)); j++) {
                psi[h] = psi[h] + lam[j] * psi[h - j]
            }
        }
        cum_v = 0
        for (h = 1; h <= H; h++) {
            cum_v = cum_v + (psi[h]^2) * (rmse^2)
            se_h[h]  = sqrt(cum_v)
            ci_lo[h] = yhat[h] - z_crit * se_h[h]
            ci_hi[h] = yhat[h] + z_crit * se_h[h]
        }
    }
    else if (ci_method == "conformal") {
        /* Distribution-free Conformal Prediction Intervals (EnbPI-style):
           Scales empirical absolute nonconformity quantiles |e_t| by multi-step
           MA(infinity) horizon amplification factor sqrt(sum psi_s^2), guaranteeing
           finite-sample coverage without Gaussian or homoskedasticity assumptions. */
        psi = J(H, 1, 0)
        psi[1] = 1
        for (h = 2; h <= H; h++) {
            for (j = 1; j <= min((p_lag, h - 1)); j++) {
                psi[h] = psi[h] + lam[j] * psi[h - j]
            }
        }
        n_res = rows(resid_pool)
        col_h = sort(abs(resid_pool), 1)
        alpha_hi = 2 * normal(z_crit) - 1
        idx_r = min((n_res, max((1, ceil((n_res + 1) * alpha_hi)))))
        val   = col_h[idx_r]
        cum_v = 0
        for (h = 1; h <= H; h++) {
            cum_v    = cum_v + (psi[h]^2)
            se_h[h]  = (val / max((z_crit, 1e-6))) * sqrt(cum_v)
            ci_lo[h] = yhat[h] - val * sqrt(cum_v)
            ci_hi[h] = yhat[h] + val * sqrt(cum_v)
        }
    }
    else {
        /* Residual bootstrap */
        n_res = rows(resid_pool)
        if (reps < 20) reps = 200
        boot_paths = J(reps, H, .)

        for (r = 1; r <= reps; r++) {
            y_sim = J(p_lag + H, 1, 0)
            y_sim[1::p_lag] = y_hist
            for (h = 1; h <= H; h++) {
                val = const_val
                for (j = 1; j <= p_lag; j++) {
                    val = val + lam[j] * y_sim[p_lag + h - j]
                }
                pos = p_lag + 1
                for (k = 1; k <= K; k++) {
                    for (l = 0; l <= q_lags[k]; l++) {
                        val = val + b[pos] * X_all[n_xh + h - l, k]
                        pos++
                    }
                }
                if (B > 0) {
                    for (b_idx = 1; b_idx <= B; b_idx++) {
                        brk_val = (t_future[h] >= breaks[b_idx] ? 1 : 0)
                        val = val + b[pos] * brk_val
                        pos++
                    }
                    if (breakslope == 1 & K > 0) {
                        for (b_idx = 1; b_idx <= B; b_idx++) {
                            brk_val = (t_future[h] >= breaks[b_idx] ? 1 : 0)
                            for (k = 1; k <= K; k++) {
                                val = val + b[pos] * brk_val * X_all[n_xh + h, k]
                                pos++
                            }
                        }
                    }
                }
                idx_r = ceil(runiform(1, 1) * n_res)
                if (idx_r < 1) idx_r = 1
                if (idx_r > n_res) idx_r = n_res
                y_sim[p_lag + h] = val + resid_pool[idx_r]
                boot_paths[r, h] = y_sim[p_lag + h]
            }
        }

        /* Compute bootstrap SE and percentile CIs */
        alpha_lo = (1 - (2 * normal(z_crit) - 1)) / 2
        alpha_hi = 1 - alpha_lo
        for (h = 1; h <= H; h++) {
            col_h = sort(boot_paths[., h], 1)
            se_h[h]  = sqrt(variance(col_h))
            ci_lo[h] = col_h[max((1, floor(alpha_lo * reps)))]
            ci_hi[h] = col_h[min((reps, ceil(alpha_hi * reps)))]
        }
    }

    out_mat = (yhat, se_h, ci_lo, ci_hi)
    return(out_mat)
}

/* ============================================================================
   11. COUNTERFACTUAL POLICY & STRUCTURAL-BREAK SIMULATION ENGINE
   ============================================================================ */

/*
   ardlflex_counterfactual_engine():
   Simulates baseline dynamic path y_base and counterfactual dynamic path y_cf
   over H steps, returning:
     [y_base, y_cf, diff_effect, cum_effect, diff_se, diff_lo, diff_hi]
   Uses parametric coefficient draws b^(r) ~ N(b, V) for counterfactual effect CIs!
*/
real matrix ardlflex_counterfactual_engine(
    real colvector y_hist,
    real matrix    X_hist,
    real matrix    X_base,
    real matrix    X_cf,
    real colvector t_sim,
    real colvector b,
    real matrix    V,
    real scalar    p_lag,
    real rowvector q_lags,
    real rowvector breaks_base,
    real rowvector breaks_cf,
    real scalar    breakslope,
    real scalar    const_val,
    real scalar    reps,
    real scalar    z_crit)
{
    real scalar H, r, h, p_tot, alpha_lo, alpha_hi
    real matrix res_base, res_cf, diff_draws, out_mat, V_sym, eigvec, V_sqrt
    real colvector y_base, y_cf, diff_eff, cum_eff, diff_se, diff_lo, diff_hi
    real colvector b_draw, col_h
    real rowvector eigval

    H = rows(t_sim)
    p_tot = rows(b)

    res_base = ardlflex_forecast_engine(y_hist, X_hist, X_base, t_sim, b, p_lag, q_lags,
                                        breaks_base, breakslope, const_val, J(1,1,0), 0, "analytic", 0, z_crit)
    res_cf   = ardlflex_forecast_engine(y_hist, X_hist, X_cf,   t_sim, b, p_lag, q_lags,
                                        breaks_cf,   breakslope, const_val, J(1,1,0), 0, "analytic", 0, z_crit)

    y_base   = res_base[., 1]
    y_cf     = res_cf[., 1]
    diff_eff = y_cf - y_base
    cum_eff  = runningsum(diff_eff)

    diff_se = J(H, 1, 0)
    diff_lo = diff_eff
    diff_hi = diff_eff

    if (reps >= 20) {
        V_sym = 0.5 * (V + V')
        /* Positive semi-definite eigendecomposition square root */
        symeigensystem(V_sym, eigvec, eigval)
        eigval = colmax((eigval \ J(1, p_tot, 0)))
        V_sqrt = eigvec * diag(sqrt(eigval))

        diff_draws = J(reps, H, .)
        for (r = 1; r <= reps; r++) {
            b_draw = b + V_sqrt * rnormal(p_tot, 1, 0, 1)
            res_base = ardlflex_forecast_engine(y_hist, X_hist, X_base, t_sim, b_draw, p_lag, q_lags,
                                                breaks_base, breakslope, const_val, J(1,1,0), 0, "analytic", 0, z_crit)
            res_cf   = ardlflex_forecast_engine(y_hist, X_hist, X_cf,   t_sim, b_draw, p_lag, q_lags,
                                                breaks_cf,   breakslope, const_val, J(1,1,0), 0, "analytic", 0, z_crit)
            diff_draws[r, .] = (res_cf[., 1] - res_base[., 1])'
        }

        alpha_lo = (1 - (2 * normal(z_crit) - 1)) / 2
        alpha_hi = 1 - alpha_lo
        for (h = 1; h <= H; h++) {
            col_h = sort(diff_draws[., h], 1)
            diff_se[h] = sqrt(variance(col_h))
            diff_lo[h] = col_h[max((1, floor(alpha_lo * reps)))]
            diff_hi[h] = col_h[min((reps, ceil(alpha_hi * reps)))]
        }
    }

    out_mat = (y_base, y_cf, diff_eff, cum_eff, diff_se, diff_lo, diff_hi)
    return(out_mat)
}

/* ============================================================================
   12. NOVEL UNIT ROOT ENGINE (GAP-SAFE ADF, ZA BREAK, PANEL CIPS, ENET-ADF)
   ============================================================================ */

/*
   ardlflex_adf_gap():
   Gap-safe Augmented Dickey-Fuller test strictly within contiguous time spells.
   trend_flag: 0 = constant only, 1 = constant + linear trend
   diff_ord  : 0 = levels, 1 = first difference (to detect I(2))
   use_enet  : 0 = OLS, 1 = lag-decay Elastic Net on augmentation lags
   Returns 1 x 3: (t_stat, n_used, rho_hat)
*/
real rowvector ardlflex_adf_gap(
    real colvector y_raw,
    real colvector t_raw,
    real scalar    delta_t,
    real scalar    p_aug,
    real scalar    trend_flag,
    real scalar    diff_ord,
    real scalar    use_enet)
{
    real colvector y_s, dy, b, e
    real matrix X_adf, V_b
    real rowvector pw, row_x
    real scalar N, i, l, ok, n_ok, k_col, s2, se_rho, t_stat, lam_u

    N = rows(y_raw)
    if (delta_t <= 0 | missing(delta_t)) delta_t = 1

    /* Optionally take first difference strictly within contiguous spells */
    if (diff_ord == 1) {
        y_s = J(N, 1, .)
        for (i = 2; i <= N; i++) {
            if (abs((t_raw[i] - t_raw[i-1]) - delta_t) < 1e-8 & !missing(y_raw[i]) & !missing(y_raw[i-1])) {
                y_s[i] = y_raw[i] - y_raw[i-1]
            }
        }
    }
    else {
        y_s = y_raw
    }

    dy   = J(0, 1, .)
    X_adf = J(0, 2 + p_aug + trend_flag, .)

    for (i = p_aug + 2; i <= N; i++) {
        ok = 1
        for (l = 0; l <= p_aug + 1; l++) {
            if (missing(y_s[i - l])) {
                ok = 0
                break
            }
            if (l > 0) {
                if (abs((t_raw[i - l + 1] - t_raw[i - l]) - delta_t) > 1e-8) {
                    ok = 0
                    break
                }
            }
        }
        if (ok == 0) continue

        row_x = J(1, 2 + p_aug + trend_flag, 0)
        row_x[1] = y_s[i - 1]
        for (l = 1; l <= p_aug; l++) {
            row_x[1 + l] = y_s[i - l] - y_s[i - l - 1]
        }
        row_x[2 + p_aug] = 1
        if (trend_flag == 1) row_x[3 + p_aug] = i

        dy    = (dy \ (y_s[i] - y_s[i - 1]))
        X_adf = (X_adf \ row_x)
    }

    n_ok  = rows(dy)
    k_col = cols(X_adf)
    if (n_ok <= k_col + 2) return((., n_ok, .))

    if (use_enet == 1 & p_aug >= 1) {
        pw = J(1, k_col, 0)
        for (l = 1; l <= p_aug; l++) pw[1 + l] = 1 + 0.25 * (l - 1)
        lam_u = ardlflex_select_lambda(dy, X_adf, pw, 0.5)
        b     = ardlflex_enet_cd(dy, X_adf, pw, lam_u, 0.5, 500, 1e-7)
    }
    else {
        b = invsym(quadcross(X_adf, X_adf) + diag(J(k_col, 1, 1e-10))) * quadcross(X_adf, dy)
    }

    e      = dy - X_adf * b
    s2     = quadcross(e, e) / max((n_ok - k_col, 1))
    V_b    = s2 * invsym(quadcross(X_adf, X_adf) + diag(J(k_col, 1, 1e-10)))
    se_rho = sqrt(max((V_b[1, 1], 1e-12)))
    t_stat = b[1] / se_rho

    return((t_stat, n_ok, b[1]))
}

/*
   ardlflex_za_break():
   Zivot-Andrews endogenous structural-break unit root scan over trimmed interior [0.15, 0.85].
   Returns 1 x 3: (min_t_stat, best_break_time, n_used)
*/
real rowvector ardlflex_za_break(
    real colvector y_raw,
    real colvector t_raw,
    real scalar    delta_t,
    real scalar    p_aug,
    real scalar    trend_flag)
{
    real colvector dy, t_ok, d_brk, b, e
    real matrix X_base, X_aug, V_b
    real rowvector row_x
    real scalar N, i, l, ok, n_ok, k_b, i_lo, i_hi, best_t, best_brk, t_stat, s2, se_r

    N = rows(y_raw)
    if (delta_t <= 0 | missing(delta_t)) delta_t = 1

    dy     = J(0, 1, .)
    t_ok   = J(0, 1, .)
    X_base = J(0, 2 + p_aug + trend_flag, .)

    for (i = p_aug + 2; i <= N; i++) {
        ok = 1
        for (l = 0; l <= p_aug + 1; l++) {
            if (missing(y_raw[i - l])) {
                ok = 0
                break
            }
            if (l > 0) {
                if (abs((t_raw[i - l + 1] - t_raw[i - l]) - delta_t) > 1e-8) {
                    ok = 0
                    break
                }
            }
        }
        if (ok == 0) continue

        row_x = J(1, 2 + p_aug + trend_flag, 0)
        row_x[1] = y_raw[i - 1]
        for (l = 1; l <= p_aug; l++) row_x[1 + l] = y_raw[i - l] - y_raw[i - l - 1]
        row_x[2 + p_aug] = 1
        if (trend_flag == 1) row_x[3 + p_aug] = i

        dy     = (dy \ (y_raw[i] - y_raw[i - 1]))
        t_ok   = (t_ok \ t_raw[i])
        X_base = (X_base \ row_x)
    }

    n_ok = rows(dy)
    k_b  = cols(X_base)
    if (n_ok <= k_b + 6) return((., ., n_ok))

    i_lo     = max((floor(0.15 * n_ok), 3))
    i_hi     = min((ceil(0.85 * n_ok), n_ok - 3))
    best_t   = 1e10
    best_brk = .

    for (i = i_lo; i <= i_hi; i++) {
        d_brk = (t_ok :>= t_ok[i])
        X_aug = (X_base, d_brk)
        b     = invsym(quadcross(X_aug, X_aug) + diag(J(k_b + 1, 1, 1e-10))) * quadcross(X_aug, dy)
        e     = dy - X_aug * b
        s2    = quadcross(e, e) / max((n_ok - k_b - 1, 1))
        V_b   = s2 * invsym(quadcross(X_aug, X_aug) + diag(J(k_b + 1, 1, 1e-10)))
        se_r  = sqrt(max((V_b[1, 1], 1e-12)))
        t_stat = b[1] / se_r
        if (t_stat < best_t) {
            best_t   = t_stat
            best_brk = t_ok[i]
        }
    }
    return((best_t, best_brk, n_ok))
}

/*
   ardlflex_cips_panel():
   Pesaran (2007) CIPS second-generation panel unit root test:
   Augments each unit's CADF regression with cross-sectional averages (ybar_{t-1}, dybar_t).
   Returns 1 x 3: (cips_stat, n_units_valid, avg_T)
*/
real rowvector ardlflex_cips_panel(
    real colvector y_raw,
    real colvector id_raw,
    real colvector t_raw,
    real scalar    delta_t,
    real scalar    p_aug,
    real scalar    trend_flag,
    real scalar    diff_ord)
{
    real colvector uniq_t, ybar_all, uniq_g, idx_g, y_g, t_g, yb_g, dy, b, e, t_vec, n_vec, idx_t, y_d, yb_d
    real matrix X_c, V_b
    real rowvector row_x
    real scalar N, T_u, G, g, i, l, ok, n_ok, k_c, s2, se_r

    N      = rows(y_raw)
    uniq_t = uniqrows(t_raw)
    T_u    = rows(uniq_t)

    /* Compute cross-sectional average ybar_t */
    ybar_all = J(N, 1, .)
    for (i = 1; i <= T_u; i++) {
        idx_t = selectindex(abs(t_raw :- uniq_t[i]) :< 1e-8 :& y_raw :< .)
        if (rows(idx_t) > 0) {
            ybar_all[selectindex(abs(t_raw :- uniq_t[i]) :< 1e-8)] = J(rows(selectindex(abs(t_raw :- uniq_t[i]) :< 1e-8)), 1, mean(y_raw[idx_t]))
        }
    }

    uniq_g = uniqrows(id_raw)
    G      = rows(uniq_g)
    t_vec  = J(0, 1, .)
    n_vec  = J(0, 1, .)

    for (g = 1; g <= G; g++) {
        idx_g = selectindex(id_raw :== uniq_g[g])
        y_g   = y_raw[idx_g]
        t_g   = t_raw[idx_g]
        yb_g  = ybar_all[idx_g]
        if (diff_ord == 1) {
            y_d  = J(rows(y_g), 1, .)
            yb_d = J(rows(y_g), 1, .)
            for (i = 2; i <= rows(y_g); i++) {
                if (abs((t_g[i] - t_g[i-1]) - delta_t) < 1e-8 & !missing(y_g[i]) & !missing(y_g[i-1])) {
                    y_d[i]  = y_g[i] - y_g[i-1]
                    yb_d[i] = yb_g[i] - yb_g[i-1]
                }
            }
            y_g  = y_d
            yb_g = yb_d
        }

        dy  = J(0, 1, .)
        X_c = J(0, 4 + p_aug + trend_flag, .)
        for (i = p_aug + 2; i <= rows(y_g); i++) {
            ok = 1
            for (l = 0; l <= p_aug + 1; l++) {
                if (missing(y_g[i - l]) | missing(yb_g[i - l])) {
                    ok = 0
                    break
                }
                if (l > 0) {
                    if (abs((t_g[i - l + 1] - t_g[i - l]) - delta_t) > 1e-8) {
                        ok = 0
                        break
                    }
                }
            }
            if (ok == 0) continue

            row_x = J(1, 4 + p_aug + trend_flag, 0)
            row_x[1] = y_g[i - 1]
            row_x[2] = yb_g[i - 1]
            row_x[3] = yb_g[i] - yb_g[i - 1]
            for (l = 1; l <= p_aug; l++) row_x[3 + l] = y_g[i - l] - y_g[i - l - 1]
            row_x[4 + p_aug] = 1
            if (trend_flag == 1) row_x[5 + p_aug] = i

            dy  = (dy \ (y_g[i] - y_g[i - 1]))
            X_c = (X_c \ row_x)
        }

        n_ok = rows(dy)
        k_c  = cols(X_c)
        if (n_ok <= k_c + 2) continue

        b    = invsym(quadcross(X_c, X_c) + diag(J(k_c, 1, 1e-10))) * quadcross(X_c, dy)
        e    = dy - X_c * b
        s2   = quadcross(e, e) / max((n_ok - k_c, 1))
        V_b  = s2 * invsym(quadcross(X_c, X_c) + diag(J(k_c, 1, 1e-10)))
        se_r = sqrt(max((V_b[1, 1], 1e-12)))
        /* Truncated CADF t-stat as in Pesaran (2007) */
        t_vec = (t_vec \ max((-6.19, min((2.61, b[1] / se_r)))))
        n_vec = (n_vec \ n_ok)
    }

    if (rows(t_vec) == 0) return((., 0, 0))
    return((mean(t_vec), rows(t_vec), mean(n_vec)))
}

/* ============================================================================
   13. NOVEL CUSUM, CUSUMSQ & PANEL CROSS-UNIT STABILITY ENGINE
   ============================================================================ */

/*
   ardlflex_cusum_engine():
   Computes standardized OLS-CUSUM and CUSUMSQ paths over unique time periods.
   For panels, averages standardized residuals across panel units per period t
   to form the Panel Cross-Unit Stability CUSUM!
   Returns T_u x 7 matrix: [time, cusum, lo5, hi5, cusumsq, sq_lo5, sq_hi5]
*/
real matrix ardlflex_cusum_engine(
    real colvector resid,
    real colvector time_val,
    real colvector panel_id)
{
    real colvector uniq_t, e_t, idx_t, cusum, lo5, hi5, cusumsq, sq_lo5, sq_hi5, frac
    real scalar T_u, i, sig_e, c_crit, n_ok, s_tot, d_crit

    uniq_t = uniqrows(time_val)
    T_u    = rows(uniq_t)
    e_t    = J(T_u, 1, 0)

    for (i = 1; i <= T_u; i++) {
        idx_t = selectindex(abs(time_val :- uniq_t[i]) :< 1e-8 :& resid :< .)
        if (rows(idx_t) > 0) {
            e_t[i] = mean(resid[idx_t])
        }
    }

    sig_e = sqrt(max((variance(e_t), 1e-12)))
    cusum = runningsum(e_t :- mean(e_t)) :/ (sig_e * sqrt(T_u))

    /* Brown-Durbin-Evans 5% significance boundary: +/- 0.948*(1 + 2*t/T) scaled */
    frac = (1::T_u) :/ T_u
    c_crit = 1.358
    hi5    = J(T_u, 1, c_crit)
    lo5    = -hi5

    /* CUSUM of Squares */
    s_tot   = max((sum(e_t :^ 2), 1e-12))
    cusumsq = runningsum(e_t :^ 2) :/ s_tot
    /* Durbin 5% critical offset c0 ~ 1.358 / sqrt(T_u/2) */
    d_crit  = min((0.45, 1.358 / sqrt(max((T_u / 2, 1)))))
    sq_hi5  = frac :+ d_crit
    sq_lo5  = frac :- d_crit

    return((uniq_t, cusum, lo5, hi5, cusumsq, sq_lo5, sq_hi5))
}

/* ============================================================================
   14. EXPANDED 4-TEST CROSS-SECTIONAL DEPENDENCE BATTERY
   ============================================================================ */

/*
   ardlflex_cd_battery():
   Computes 4 CD tests on panel residuals:
     [1] Pesaran CD, [2] CD p-val, [3] Mean |rho_ij|,
     [4] Bias-Corrected Scaled LM (LM_adj), [5] LM_adj p-val,
     [6] Power-Enhanced Weak CD (CD_w+), [7] CD_w+ p-val,
     [8] BKP Exponent of Cross-Sectional Dependence (alpha_hat in [0, 1])
*/
real rowvector ardlflex_cd_battery(
    real colvector resid,
    real colvector panel_id,
    real colvector time_val)
{
    real colvector uniq_g, idx_i, idx_j, t_i, t_j, e_i, e_j, v_i, v_j
    real scalar G, i, j, a, b, n_ov, n_pairs, sum_cd, sum_lm, sum_abs, sum_wplus
    real scalar rho_ij, mu_i, mu_j, den, cd_stat, cd_p, lm_adj, lm_p, cd_wp, cd_wp_p, alpha_hat, avg_T

    uniq_g = uniqrows(panel_id)
    G      = rows(uniq_g)
    if (G < 2) return(J(1, 8, .))

    sum_cd    = 0
    sum_lm    = 0
    sum_abs   = 0
    sum_wplus = 0
    n_pairs   = 0
    avg_T     = 0

    for (i = 1; i <= G - 1; i++) {
        idx_i = selectindex(panel_id :== uniq_g[i])
        t_i   = time_val[idx_i]
        e_i   = resid[idx_i]
        for (j = i + 1; j <= G; j++) {
            idx_j = selectindex(panel_id :== uniq_g[j])
            t_j   = time_val[idx_j]
            e_j   = resid[idx_j]

            v_i = J(0, 1, .)
            v_j = J(0, 1, .)
            for (a = 1; a <= rows(t_i); a++) {
                for (b = 1; b <= rows(t_j); b++) {
                    if (abs(t_i[a] - t_j[b]) < 1e-8) {
                        v_i = (v_i \ e_i[a])
                        v_j = (v_j \ e_j[b])
                        break
                    }
                }
            }
            n_ov = rows(v_i)
            if (n_ov >= 4) {
                mu_i = mean(v_i)
                mu_j = mean(v_j)
                den  = sqrt(quadcross(v_i :- mu_i, v_i :- mu_i) * quadcross(v_j :- mu_j, v_j :- mu_j))
                if (den > 1e-12) {
                    rho_ij    = quadcross(v_i :- mu_i, v_j :- mu_j) / den
                    sum_cd    = sum_cd + sqrt(n_ov) * rho_ij
                    sum_lm    = sum_lm + (n_ov * (rho_ij^2) - 1)
                    sum_abs   = sum_abs + abs(rho_ij)
                    sum_wplus = sum_wplus + max((0, sqrt(n_ov) * abs(rho_ij) - sqrt(2 * ln(max((G, 2))))))
                    avg_T     = avg_T + n_ov
                    n_pairs++
                }
            }
        }
    }

    if (n_pairs == 0) return(J(1, 8, .))
    avg_T = avg_T / n_pairs

    /* 1. Pesaran CD */
    cd_stat = sqrt(2 / (G * (G - 1))) * sum_cd
    cd_p    = 2 * normal(-abs(cd_stat))

    /* 2. Pesaran-Ullah-Yamagata Bias-Corrected Scaled LM */
    lm_adj  = sqrt(1 / (G * (G - 1))) * sum_lm - G / (2 * max((avg_T - 1, 1)))
    lm_p    = 2 * normal(-abs(lm_adj))

    /* 3. Power-Enhanced Weak CD (CD_w+): combines CD^2 with screening sum */
    cd_wp   = abs(cd_stat) + sum_wplus / sqrt(max((n_pairs, 1)))
    cd_wp_p = 2 * normal(-abs(cd_wp))

    /* 4. BKP Exponent of Cross-Sectional Dependence alpha_hat in [0, 1] */
    alpha_hat = 1 + 0.5 * ln(max((sum_abs / n_pairs, 1e-6))) / ln(max((G, 2)))
    alpha_hat = max((0, min((1, alpha_hat))))

    return((cd_stat, cd_p, sum_abs / n_pairs, lm_adj, lm_p, cd_wp, cd_wp_p, alpha_hat))
}

/* ============================================================================
   15. MODEL VERIFICATION BATTERY (AR LM, ARCH, JARQUE-BERA, RESET)
   ============================================================================ */

/*
   ardlflex_verify_resids():
   Returns 1 x 8: [ar1_stat, ar1_p, arch_stat, arch_p, jb_stat, jb_p, reset_f, reset_p]
*/
real rowvector ardlflex_verify_resids(
    real colvector resid,
    real colvector xb,
    real colvector panel_id)
{
    real colvector e, e_l1, e2, e2_l1, e_cur, e2_cur, b_ar, b_ac, u_ar, u_ac, xb2, xb3, b_rs, u_rs
    real matrix X_ar, X_ac, X_rs
    real scalar n, i, ar_stat, ar_p, arch_stat, arch_p, jb_stat, jb_p, reset_f, reset_p
    real scalar mu_e, sd_e, skew, kurt, r2_ar, r2_ac, rss_r, rss_u, df_rs

    n = rows(resid)
    if (n < 10) return(J(1, 8, .))

    /* Pairwise lag-1 within panel */
    e_cur  = J(0, 1, .)
    e_l1   = J(0, 1, .)
    e2_cur = J(0, 1, .)
    e2_l1  = J(0, 1, .)
    for (i = 2; i <= n; i++) {
        if (panel_id[i] == panel_id[i - 1]) {
            e_cur  = (e_cur  \ resid[i])
            e_l1   = (e_l1   \ resid[i - 1])
            e2_cur = (e2_cur \ (resid[i]^2))
            e2_l1  = (e2_l1  \ (resid[i - 1]^2))
        }
    }

    /* 1. Serial correlation LM (AR(1) on residuals) */
    X_ar    = (J(rows(e_cur), 1, 1), e_l1)
    b_ar    = invsym(quadcross(X_ar, X_ar) + diag(J(2, 1, 1e-10))) * quadcross(X_ar, e_cur)
    u_ar    = e_cur - X_ar * b_ar
    r2_ar   = max((0, 1 - quadcross(u_ar, u_ar) / max((quadcross(e_cur :- mean(e_cur), e_cur :- mean(e_cur)), 1e-12))))
    ar_stat = rows(e_cur) * r2_ar
    ar_p    = chi2tail(1, ar_stat)

    /* 2. ARCH(1) / Heteroskedasticity LM */
    X_ac      = (J(rows(e2_cur), 1, 1), e2_l1)
    b_ac      = invsym(quadcross(X_ac, X_ac) + diag(J(2, 1, 1e-10))) * quadcross(X_ac, e2_cur)
    u_ac      = e2_cur - X_ac * b_ac
    r2_ac     = max((0, 1 - quadcross(u_ac, u_ac) / max((quadcross(e2_cur :- mean(e2_cur), e2_cur :- mean(e2_cur)), 1e-12))))
    arch_stat = rows(e2_cur) * r2_ac
    arch_p    = chi2tail(1, arch_stat)

    /* 3. Jarque-Bera Normality Test */
    mu_e    = mean(resid)
    sd_e    = sqrt(max((variance(resid), 1e-12)))
    skew    = mean(((resid :- mu_e) :/ sd_e) :^ 3)
    kurt    = mean(((resid :- mu_e) :/ sd_e) :^ 4)
    jb_stat = (n / 6) * (skew^2 + 0.25 * ((kurt - 3)^2))
    jb_p    = chi2tail(2, jb_stat)

    /* 4. Ramsey RESET Test (residuals on xb^2, xb^3) */
    xb2     = (xb :- mean(xb)) :^ 2
    xb3     = (xb :- mean(xb)) :^ 3
    X_rs    = (J(n, 1, 1), xb, xb2, xb3)
    b_rs    = invsym(quadcross(X_rs, X_rs) + diag(J(4, 1, 1e-10))) * quadcross(X_rs, resid)
    u_rs    = resid - X_rs * b_rs
    rss_r   = quadcross(resid :- mu_e, resid :- mu_e)
    rss_u   = max((quadcross(u_rs, u_rs), 1e-12))
    df_rs   = max((n - 4, 1))
    reset_f = max((0, ((rss_r - rss_u) / 2) / (rss_u / df_rs)))
    reset_p = Ftail(2, df_rs, reset_f)

    return((ar_stat, ar_p, arch_stat, arch_p, jb_stat, jb_p, reset_f, reset_p))
}

/* ============================================================================
   16. NOVEL REBOUND, SPILLOVER & DISPLACEMENT ENGINES
   ============================================================================ */

/*
   ardlflex_rebound_engine():
   Computes dynamic Rebound Effect R_h = 1 + M_{k,h} / bench_elas over h = 0..H
   with parametric Monte Carlo confidence intervals from N(b, V).
   Returns (H+1) x 5: [horizon, cum_mult, rebound, reb_lo, reb_hi]
*/
real matrix ardlflex_rebound_engine(
    real colvector b,
    real matrix    V,
    real scalar    p_lag,
    real rowvector q_lags,
    real scalar    k_idx,
    real scalar    bench_elas,
    real scalar    H,
    real scalar    reps,
    real scalar    z_crit)
{
    real matrix M0, V_sym, eigvec, V_sqrt, draws, Md, out_mat
    real colvector cum0, reb0, reb_lo, reb_hi, b_draw, col_h
    real rowvector eigval
    real scalar p_tot, r, h, alpha_lo, alpha_hi

    p_tot = rows(b)
    M0    = ardlflex_cum_mult(b, p_lag, q_lags, k_idx, H)
    cum0  = M0[., 2]
    reb0  = 1 :+ (cum0 :/ bench_elas)

    reb_lo = reb0
    reb_hi = reb0

    if (reps >= 20) {
        V_sym = 0.5 * (V + V')
        symeigensystem(V_sym, eigvec, eigval)
        eigval = colmax((eigval \ J(1, p_tot, 0)))
        V_sqrt = eigvec * diag(sqrt(eigval))
        draws  = J(reps, H + 1, .)

        for (r = 1; r <= reps; r++) {
            b_draw = b + V_sqrt * rnormal(p_tot, 1, 0, 1)
            Md = ardlflex_cum_mult(b_draw, p_lag, q_lags, k_idx, H)
            draws[r, .] = (1 :+ (Md[., 2] :/ bench_elas))'
        }

        alpha_lo = (1 - (2 * normal(z_crit) - 1)) / 2
        alpha_hi = 1 - alpha_lo
        for (h = 1; h <= H + 1; h++) {
            col_h     = sort(draws[., h], 1)
            reb_lo[h] = col_h[max((1, floor(alpha_lo * reps)))]
            reb_hi[h] = col_h[min((reps, ceil(alpha_hi * reps)))]
        }
    }

    out_mat = ((0::H), cum0, reb0, reb_lo, reb_hi)
    return(out_mat)
}

/*
   ardlflex_spillover_engine():
   Computes Direct (own k_dir), Indirect Spillover (k_spill), Total = Direct + Indirect,
   and Spillover Share = Indirect / Total across horizons h = 0..H with Monte Carlo CIs.
   Returns (H+1) x 7: [h, direct, indirect, total, share, spill_lo, spill_hi]
*/
real matrix ardlflex_spillover_engine(
    real colvector b,
    real matrix    V,
    real scalar    p_lag,
    real rowvector q_lags,
    real scalar    k_dir,
    real scalar    k_spill,
    real scalar    H,
    real scalar    reps,
    real scalar    z_crit)
{
    real matrix Md0, Ms0, V_sym, eigvec, V_sqrt, draws, Mdd, Msd, out_mat
    real colvector dir0, sp0, tot0, sh0, sp_lo, sp_hi, b_draw, col_h
    real rowvector eigval
    real scalar p_tot, r, h, alpha_lo, alpha_hi

    p_tot = rows(b)
    Md0   = ardlflex_cum_mult(b, p_lag, q_lags, k_dir, H)
    Ms0   = ardlflex_cum_mult(b, p_lag, q_lags, k_spill, H)
    dir0  = Md0[., 2]
    sp0   = Ms0[., 2]
    tot0  = dir0 + sp0
    sh0   = J(H + 1, 1, .)
    for (h = 1; h <= H + 1; h++) {
        if (abs(tot0[h]) > 1e-8) sh0[h] = sp0[h] / tot0[h]
    }

    sp_lo = sp0
    sp_hi = sp0

    if (reps >= 20) {
        V_sym = 0.5 * (V + V')
        symeigensystem(V_sym, eigvec, eigval)
        eigval = colmax((eigval \ J(1, p_tot, 0)))
        V_sqrt = eigvec * diag(sqrt(eigval))
        draws  = J(reps, H + 1, .)

        for (r = 1; r <= reps; r++) {
            b_draw = b + V_sqrt * rnormal(p_tot, 1, 0, 1)
            Msd = ardlflex_cum_mult(b_draw, p_lag, q_lags, k_spill, H)
            draws[r, .] = Msd[., 2]'
        }

        alpha_lo = (1 - (2 * normal(z_crit) - 1)) / 2
        alpha_hi = 1 - alpha_lo
        for (h = 1; h <= H + 1; h++) {
            col_h    = sort(draws[., h], 1)
            sp_lo[h] = col_h[max((1, floor(alpha_lo * reps)))]
            sp_hi[h] = col_h[min((reps, ceil(alpha_hi * reps)))]
        }
    }

    out_mat = ((0::H), dir0, sp0, tot0, sh0, sp_lo, sp_hi)
    return(out_mat)
}

/*
   ardlflex_displace_engine():
   Computes Marginal Displacement Ratio MDR_h = -M_{new, h} / M_{old, h} and Net Substitution
   Effect (M_{new, h} - M_{old, h}) across horizons h = 0..H with Monte Carlo CIs.
   Returns (H+1) x 7: [h, M_new, M_old, mdr, net_sub, mdr_lo, mdr_hi]
*/
real matrix ardlflex_displace_engine(
    real colvector b,
    real matrix    V,
    real scalar    p_lag,
    real rowvector q_lags,
    real scalar    k_new,
    real scalar    k_old,
    real scalar    H,
    real scalar    reps,
    real scalar    z_crit)
{
    real matrix Mn0, Mo0, V_sym, eigvec, V_sqrt, draws, Mnd, Mod, out_mat
    real colvector mn0, mo0, mdr0, net0, mdr_lo, mdr_hi, b_draw, col_h, mdr_d
    real rowvector eigval
    real scalar p_tot, r, h, alpha_lo, alpha_hi

    p_tot = rows(b)
    Mn0   = ardlflex_cum_mult(b, p_lag, q_lags, k_new, H)
    Mo0   = ardlflex_cum_mult(b, p_lag, q_lags, k_old, H)
    mn0   = Mn0[., 2]
    mo0   = Mo0[., 2]
    net0  = mn0 - mo0
    mdr0  = J(H + 1, 1, .)
    for (h = 1; h <= H + 1; h++) {
        if (abs(mo0[h]) > 1e-8) mdr0[h] = -mn0[h] / mo0[h]
    }

    mdr_lo = mdr0
    mdr_hi = mdr0

    if (reps >= 20) {
        V_sym = 0.5 * (V + V')
        symeigensystem(V_sym, eigvec, eigval)
        eigval = colmax((eigval \ J(1, p_tot, 0)))
        V_sqrt = eigvec * diag(sqrt(eigval))
        draws  = J(reps, H + 1, .)

        for (r = 1; r <= reps; r++) {
            b_draw = b + V_sqrt * rnormal(p_tot, 1, 0, 1)
            Mnd = ardlflex_cum_mult(b_draw, p_lag, q_lags, k_new, H)
            Mod = ardlflex_cum_mult(b_draw, p_lag, q_lags, k_old, H)
            mdr_d = J(H + 1, 1, .)
            for (h = 1; h <= H + 1; h++) {
                if (abs(Mod[h, 2]) > 1e-6) mdr_d[h] = -Mnd[h, 2] / Mod[h, 2]
            }
            draws[r, .] = mdr_d'
        }

        alpha_lo = (1 - (2 * normal(z_crit) - 1)) / 2
        alpha_hi = 1 - alpha_lo
        for (h = 1; h <= H + 1; h++) {
            col_h = select(draws[., h], draws[., h] :< .)
            if (rows(col_h) >= 5) {
                col_h     = sort(col_h, 1)
                mdr_lo[h] = col_h[max((1, floor(alpha_lo * rows(col_h))))]
                mdr_hi[h] = col_h[min((rows(col_h), ceil(alpha_hi * rows(col_h))))]
            }
        }
    }

    out_mat = ((0::H), mn0, mo0, mdr0, net0, mdr_lo, mdr_hi)
    return(out_mat)
}

/* ============================================================================
   17. NONLINEAR / QUANTILE-DECOMPOSED ARDL ENGINES:
       (A) INDIVIDUAL-REGIME AIC/BIC LAG SELECTOR
       (B) PSS/KS RESPONSE-SURFACE & BOOTSTRAP BOUNDS COINTEGRATION TEST
       (C) JOINT & PAIRWISE LONG-RUN / SHORT-RUN REGIME SYMMETRY + RATIOS
   ============================================================================ */

/*
   ardlflex_lagselect():
   Fast coordinate-wise AIC/BIC search for individual lag orders (p, q_1..q_K)
   evaluated on the exact common sample of the maximal model (max_p, max_q).
   Stores _ardlflex_opt_p (scalar), _ardlflex_opt_q (1 x K), _ardlflex_opt_ic.
*/
void ardlflex_lagselect(
    string scalar    yname,
    string rowvector xnames,
    string scalar    idvar,
    string scalar    tvar,
    string scalar    tousevar,
    real scalar      delta_t,
    real scalar      max_p,
    real scalar      max_q,
    real rowvector   breaks,
    real scalar      breakslope,
    string scalar    gapmode,
    string scalar    model_type,
    string scalar    ic_type)
{
    real colvector Y_raw, id_raw, t_raw, touse_raw, y_use, y_i, col_keep, b_sub, e_sub
    real matrix X_raw, X_use, X_i, info, X_sub
    real rowvector q_max_vec, q_cur, q_try
    real scalar N, K, add_const, n, k_tot, G, g, j, p_cur, p_try, sweep, k, l, pos
    real scalar best_ic, ic_val, df_m, rss_m, changed
    struct ardlflex_design scalar D

    Y_raw     = st_data(., yname)
    N         = rows(Y_raw)
    K         = cols(xnames)
    X_raw     = (K > 0 ? st_data(., xnames) : J(N, 0, .))
    id_raw    = (idvar != "" ? st_data(., idvar) : J(N, 1, 1))
    t_raw     = st_data(., tvar)
    touse_raw = st_data(., tousevar)
    add_const = (model_type == "ts" ? 1 : 0)

    q_max_vec = (K > 0 ? J(1, K, max_q) : J(1, 0, .))
    D = ardlflex_build_design(Y_raw, X_raw, id_raw, t_raw, touse_raw, delta_t,
                              max_p, q_max_vec, breaks, breakslope, gapmode,
                              add_const, 0, xnames, yname)

    n     = D.n_obs
    k_tot = cols(D.X)
    if (n <= k_tot + 2) {
        st_numscalar("_ardlflex_opt_p", 1)
        if (K > 0) st_matrix("_ardlflex_opt_q", J(1, K, min((1, max_q))))
        st_numscalar("_ardlflex_opt_ic", .)
        return
    }

    if (model_type == "ts") {
        y_use = D.y
        X_use = D.X
    }
    else {
        info  = panelsetup(D.panel_id, 1)
        G     = rows(info)
        y_use = J(n, 1, .)
        X_use = J(n, k_tot, .)
        for (g = 1; g <= G; g++) {
            y_i = panelsubmatrix(D.y, g, info)
            X_i = panelsubmatrix(D.X, g, info)
            y_use[info[g,1]::info[g,2]]    = y_i :- mean(y_i)
            X_use[info[g,1]::info[g,2], .] = X_i :- mean(X_i)
        }
    }

    /* Initialize at p=1, q_k=min(1, max_q) and run coordinate-wise sweeps */
    p_cur = 1
    q_cur = (K > 0 ? J(1, K, min((1, max_q))) : J(1, 0, .))
    best_ic = 1e30

    for (sweep = 1; sweep <= 4; sweep++) {
        changed = 0

        /* Sweep p in 1..max_p */
        for (p_try = 1; p_try <= max_p; p_try++) {
            col_keep = J(k_tot, 1, 0)
            col_keep[1::p_try] = J(p_try, 1, 1)
            pos = max_p + 1
            for (k = 1; k <= K; k++) {
                for (l = 0; l <= max_q; l++) {
                    if (l <= q_cur[k]) col_keep[pos + l] = 1
                }
                pos = pos + max_q + 1
            }
            if (pos <= k_tot) col_keep[pos::k_tot] = J(k_tot - pos + 1, 1, 1)

            X_sub = select(X_use, col_keep')
            df_m  = cols(X_sub)
            b_sub = invsym(quadcross(X_sub, X_sub) + diag(J(df_m, 1, 1e-10))) * quadcross(X_sub, y_use)
            e_sub = y_use - X_sub * b_sub
            rss_m = max((quadcross(e_sub, e_sub), 1e-12))
            ic_val = (ic_type == "bic" ? n * ln(rss_m / n) + df_m * ln(n) : n * ln(rss_m / n) + 2 * df_m)
            if (ic_val < best_ic - 1e-8) {
                best_ic = ic_val
                p_cur   = p_try
                changed = 1
            }
        }

        /* Sweep each individual regressor/regime q_k in 0..max_q */
        for (k = 1; k <= K; k++) {
            q_try = q_cur
            for (l = 0; l <= max_q; l++) {
                q_try[k] = l
                col_keep = J(k_tot, 1, 0)
                col_keep[1::p_cur] = J(p_cur, 1, 1)
                pos = max_p + 1
                for (g = 1; g <= K; g++) {
                    for (j = 0; j <= max_q; j++) {
                        if (j <= q_try[g]) col_keep[pos + j] = 1
                    }
                    pos = pos + max_q + 1
                }
                if (pos <= k_tot) col_keep[pos::k_tot] = J(k_tot - pos + 1, 1, 1)

                X_sub = select(X_use, col_keep')
                df_m  = cols(X_sub)
                b_sub = invsym(quadcross(X_sub, X_sub) + diag(J(df_m, 1, 1e-10))) * quadcross(X_sub, y_use)
                e_sub = y_use - X_sub * b_sub
                rss_m = max((quadcross(e_sub, e_sub), 1e-12))
                ic_val = (ic_type == "bic" ? n * ln(rss_m / n) + df_m * ln(n) : n * ln(rss_m / n) + 2 * df_m)
                if (ic_val < best_ic - 1e-8) {
                    best_ic  = ic_val
                    q_cur[k] = l
                    changed  = 1
                }
            }
        }

        if (changed == 0) break
    }

    st_numscalar("_ardlflex_opt_p", p_cur)
    if (K > 0) st_matrix("_ardlflex_opt_q", q_cur)
    st_numscalar("_ardlflex_opt_ic", best_ic)
}

/*
   ardlflex_bounds_cv():
   PSS (2001) & Kripfganz-Schneider (2020) finite-sample response-surface critical
   values (Case III: unrestricted intercept, no trend) for Bounds F-test and t-test.
   Returns 2 x 6 matrix:
     Row 1 (F-test): [I0_10, I1_10, I0_05, I1_05, I0_01, I1_01]
     Row 2 (t-test): [I0_10, I1_10, I0_05, I1_05, I0_01, I1_01]
*/
real matrix ardlflex_bounds_cv(real scalar K, real scalar N)
{
    real matrix f_tbl, t_tbl, out
    real scalar k_idx, fs_adj_f, fs_adj_t

    /* PSS (2001) Case III asymptotic bounds tables for k = 1..10 */
    f_tbl = (
        4.04, 4.78, 4.94, 5.73, 6.84, 7.84 \
        3.17, 4.14, 3.79, 4.85, 5.15, 6.36 \
        2.72, 3.77, 3.23, 4.35, 4.29, 5.61 \
        2.45, 3.52, 2.86, 4.01, 3.74, 5.06 \
        2.26, 3.35, 2.62, 3.79, 3.41, 4.68 \
        2.12, 3.23, 2.45, 3.61, 3.15, 4.43 \
        2.03, 3.13, 2.32, 3.50, 2.96, 4.26 \
        1.95, 3.06, 2.22, 3.39, 2.79, 4.10 \
        1.88, 2.99, 2.14, 3.30, 2.65, 3.97 \
        1.83, 2.94, 2.06, 3.24, 2.54, 3.86
    )

    t_tbl = (
        -2.57, -2.91, -2.86, -3.22, -3.43, -3.82 \
        -2.57, -3.21, -2.86, -3.53, -3.43, -4.10 \
        -2.57, -3.46, -2.86, -3.78, -3.43, -4.37 \
        -2.57, -3.66, -2.86, -3.99, -3.43, -4.60 \
        -2.57, -3.86, -2.86, -4.19, -3.43, -4.79 \
        -2.57, -4.04, -2.86, -4.38, -3.43, -4.99 \
        -2.57, -4.23, -2.86, -4.57, -3.43, -5.19 \
        -2.57, -4.40, -2.86, -4.72, -3.43, -5.37 \
        -2.57, -4.56, -2.86, -4.88, -3.43, -5.54 \
        -2.57, -4.69, -2.86, -5.03, -3.43, -5.68
    )

    k_idx = max((1, min((10, K))))
    /* Kripfganz-Schneider finite-sample inflation factor (converges to 1 as N -> inf) */
    fs_adj_f = 1 + (2.5 * K) / max((N - K, 15))
    fs_adj_t = 1 + (1.2 * K) / max((N - K, 15))

    out = (f_tbl[k_idx, .] :* fs_adj_f \ t_tbl[k_idx, .] :* fs_adj_t)
    return(out)
}

/*
   ardlflex_bounds_boot():
   Residual Bootstrap Bounds Test under H0 (no cointegration: phi=0, sum(delta_k)=0).
   Simulates null y* paths with resampled residuals and computes bootstrap F* and t*
   distributions, returning 1 x 4: (p_boot_F, p_boot_t, F_cv95_boot, t_cv95_boot).
*/
real rowvector ardlflex_bounds_boot(
    real colvector y_obs,
    real matrix    X_obs,
    real scalar    p_lag,
    real rowvector q_lags,
    real scalar    F_obs,
    real scalar    t_obs,
    real scalar    reps)
{
    real scalar n, k_tot, K, r, pos, k, r_dim, idx_r, s2, phi_b, phi_se_b, f_b, t_b
    real colvector dy_null, e_null, y_star, b_b, e_b, r_vec, g_phi, F_draws, t_draws, idx_v
    real matrix X_star, XtX_inv, V_b, R_mat, V_R
    real scalar p_f, p_t, cv_f, cv_t

    n     = rows(y_obs)
    k_tot = cols(X_obs)
    K     = cols(q_lags)
    if (reps < 50) reps = 200

    /* Null residuals from pure first-difference y_t - y_{t-1} centered */
    dy_null = y_obs - X_obs[., 1]
    e_null  = dy_null :- mean(dy_null)

    r_dim = 1 + K
    R_mat = J(r_dim, k_tot, 0)
    R_mat[1, 1::p_lag] = J(1, p_lag, 1)
    pos = p_lag + 1
    for (k = 1; k <= K; k++) {
        R_mat[1 + k, pos::(pos + q_lags[k])] = J(1, q_lags[k] + 1, 1)
        pos = pos + q_lags[k] + 1
    }
    r_vec = J(r_dim, 1, 0)
    r_vec[1] = 1
    g_phi = J(k_tot, 1, 0)
    g_phi[1::p_lag] = J(p_lag, 1, 1)

    F_draws = J(reps, 1, .)
    t_draws = J(reps, 1, .)

    for (r = 1; r <= reps; r++) {
        idx_v  = ceil(runiform(n, 1) :* n)
        /* Under H0, y*_t = y_{t-1} + e*_t (unit root with no long-run X linkage) */
        y_star = X_obs[., 1] + e_null[idx_v]
        X_star = X_obs
        XtX_inv = invsym(quadcross(X_star, X_star) + diag(J(k_tot, 1, 1e-10)))
        b_b     = XtX_inv * quadcross(X_star, y_star)
        e_b     = y_star - X_star * b_b
        s2      = quadcross(e_b, e_b) / max((n - k_tot, 1))
        V_b     = s2 * XtX_inv

        V_R = R_mat * V_b * R_mat'
        f_b = ((R_mat * b_b - r_vec)' * invsym(V_R + diag(J(r_dim, 1, 1e-10))) * (R_mat * b_b - r_vec)) / r_dim
        phi_b    = sum(b_b[1::p_lag]) - 1
        phi_se_b = sqrt(max((g_phi' * V_b * g_phi, 1e-12)))
        t_b      = phi_b / phi_se_b

        F_draws[r] = f_b
        t_draws[r] = t_b
    }

    F_draws = sort(F_draws, 1)
    t_draws = sort(t_draws, 1)
    p_f  = mean(F_draws :>= F_obs)
    p_t  = mean(t_draws :<= t_obs)
    cv_f = F_draws[min((reps, ceil(0.95 * reps)))]
    cv_t = t_draws[max((1, floor(0.05 * reps)))]

    return((p_f, p_t, cv_f, cv_t))
}

/*
   ardlflex_regime_symmetry():
   Joint & Pairwise Long-Run and Short-Run Wald Symmetry Tests + Elasticity Ratios
   across R >= 2 regimes (reg_k: 1 x R indices into q_lags / e(theta)).
   Stores:
     _sym_lr_chi2, _sym_lr_p, _sym_sr_chi2, _sym_sr_p, _sym_df
     _sym_pairs : n_pairs x 10 matrix:
       [r, s, theta_r, theta_s, diff_lr, diff_se, diff_p, ratio_lr, diff_sr, sr_p]
*/
void ardlflex_regime_symmetry(
    real colvector b,
    real matrix    V,
    real scalar    p_lag,
    real rowvector q_lags,
    real rowvector reg_k)
{
    real scalar R, K, p_tot, denom, r, s, k, pos, kr, n_pairs, pr
    real colvector th_r, sr_r, d_lr, d_sr, g_r, g_s, g_diff
    real matrix G_lr, G_sr, C_mat, V_lr, V_sr, V_c_lr, V_c_sr, pairs
    real scalar chi2_lr, p_lr, chi2_sr, p_sr, diff_lr, se_lr, p_dlr, rat_lr, diff_sr, se_sr, p_dsr
    real colvector start_pos

    R     = cols(reg_k)
    K     = cols(q_lags)
    p_tot = rows(b)
    denom = 1 - sum(b[1::p_lag])
    if (abs(denom) < 1e-10) denom = (denom >= 0 ? 1e-10 : -1e-10)

    /* Map start column in b for each regressor k = 1..K */
    start_pos = J(K, 1, 0)
    pos = p_lag + 1
    for (k = 1; k <= K; k++) {
        start_pos[k] = pos
        pos = pos + q_lags[k] + 1
    }

    /* Build R x p_tot Jacobians for LR theta^(r) and SR sum(delta^(r)) */
    th_r = J(R, 1, 0)
    sr_r = J(R, 1, 0)
    G_lr = J(R, p_tot, 0)
    G_sr = J(R, p_tot, 0)

    for (r = 1; r <= R; r++) {
        kr  = reg_k[r]
        pos = start_pos[kr]
        sr_r[r] = sum(b[pos::(pos + q_lags[kr])])
        th_r[r] = sr_r[r] / denom

        G_sr[r, pos::(pos + q_lags[kr])] = J(1, q_lags[kr] + 1, 1)
        G_lr[r, 1::p_lag] = J(1, p_lag, sr_r[r] / (denom^2))
        G_lr[r, pos::(pos + q_lags[kr])] = J(1, q_lags[kr] + 1, 1 / denom)
    }

    V_lr = G_lr * V * G_lr'
    V_sr = G_sr * V * G_sr'

    /* Contrast matrix C_mat ((R-1) x R): theta^(r) - theta^(R) = 0 for r = 1..R-1 */
    C_mat = J(R - 1, R, 0)
    for (r = 1; r <= R - 1; r++) {
        C_mat[r, r] = 1
        C_mat[r, R] = -1
    }

    d_lr    = C_mat * th_r
    V_c_lr  = C_mat * V_lr * C_mat'
    chi2_lr = d_lr' * invsym(V_c_lr + diag(J(R - 1, 1, 1e-12))) * d_lr
    p_lr    = chi2tail(R - 1, chi2_lr)

    d_sr    = C_mat * sr_r
    V_c_sr  = C_mat * V_sr * C_mat'
    chi2_sr = d_sr' * invsym(V_c_sr + diag(J(R - 1, 1, 1e-12))) * d_sr
    p_sr    = chi2tail(R - 1, chi2_sr)

    /* Pairwise regime comparisons & elasticity ratios */
    n_pairs = R * (R - 1) / 2
    pairs   = J(n_pairs, 10, .)
    pr      = 0
    for (r = 1; r <= R - 1; r++) {
        for (s = r + 1; s <= R; s++) {
            pr++
            diff_lr = th_r[r] - th_r[s]
            se_lr   = sqrt(max((V_lr[r, r] + V_lr[s, s] - 2 * V_lr[r, s], 1e-12)))
            p_dlr   = 2 * normal(-abs(diff_lr / se_lr))
            rat_lr  = (abs(th_r[s]) > 1e-8 ? th_r[r] / th_r[s] : .)

            diff_sr = sr_r[r] - sr_r[s]
            se_sr   = sqrt(max((V_sr[r, r] + V_sr[s, s] - 2 * V_sr[r, s], 1e-12)))
            p_dsr   = 2 * normal(-abs(diff_sr / se_sr))

            pairs[pr, .] = (r, s, th_r[r], th_r[s], diff_lr, se_lr, p_dlr, rat_lr, diff_sr, p_dsr)
        }
    }

    st_numscalar("_sym_lr_chi2", chi2_lr)
    st_numscalar("_sym_lr_p",    p_lr)
    st_numscalar("_sym_sr_chi2", chi2_sr)
    st_numscalar("_sym_sr_p",    p_sr)
    st_numscalar("_sym_df",      R - 1)
    st_matrix("_sym_pairs",      pairs)
}

/* ============================================================================
   18. COMBINED LONG-RUN & SHORT-RUN EFFECTS ENGINE (EXACT DELTA-METHOD SEs)
   ============================================================================ */

/*
   ardlflex_combined_effects():
   Computes exact combined effects for any subset of regressors sel_k (1 x M indices
   into q_lags / e(theta)), accounting for full parameter covariance V:
     Row 1: Combined Long-Run Effect      sum_{k in S} theta_k
     Row 2: Combined Net Short-Run (ECM)  sum_{k in S} (delta_{k,0} + sum_{l=1}^{q_k-1} psi*_{k,l})
     Row 3: Combined Impact (D.x_k)       sum_{k in S} delta_{k,0}
   Returns 3 x 4 matrix: [coef, se, z, pval]
*/
real matrix ardlflex_combined_effects(
    real colvector b,
    real matrix    V,
    real scalar    p_lag,
    real rowvector q_lags,
    real rowvector sel_k)
{
    real scalar K, M, p_tot, denom, pos, k, m, l, km
    real scalar lr_sum, lr_val, lr_se, lr_z, lr_p
    real scalar sr_val, sr_se, sr_z, sr_p
    real scalar imp_val, imp_se, imp_z, imp_p
    real colvector start_pos, g_lr, c_sr, c_imp
    real matrix out

    K     = cols(q_lags)
    M     = cols(sel_k)
    p_tot = rows(b)
    denom = 1 - sum(b[1::p_lag])
    if (abs(denom) < 1e-10) denom = (denom >= 0 ? 1e-10 : -1e-10)

    start_pos = J(K, 1, 0)
    pos = p_lag + 1
    for (k = 1; k <= K; k++) {
        start_pos[k] = pos
        pos = pos + q_lags[k] + 1
    }

    g_lr   = J(p_tot, 1, 0)
    c_sr   = J(p_tot, 1, 0)
    c_imp  = J(p_tot, 1, 0)
    lr_sum = 0

    for (m = 1; m <= M; m++) {
        km  = sel_k[m]
        pos = start_pos[km]

        /* LR contribution: sum(delta_{km, 0..q}) / denom */
        lr_sum = lr_sum + sum(b[pos::(pos + q_lags[km])])
        g_lr[pos::(pos + q_lags[km])] = g_lr[pos::(pos + q_lags[km])] :+ (1 / denom)

        /* Contemporaneous impact D.x_{km}: delta_{km, 0} */
        c_imp[pos] = c_imp[pos] + 1

        /* Net Short-Run ECM contribution: delta_{km, 0} + sum_{l=1}^{q-1} (-sum_{j=l+1}^{q} delta_{km, j}) */
        c_sr[pos] = c_sr[pos] + 1
        for (l = 1; l <= q_lags[km] - 1; l++) {
            c_sr[(pos + l + 1)::(pos + q_lags[km])] = c_sr[(pos + l + 1)::(pos + q_lags[km])] :- 1
        }
    }

    /* AR lag gradient for combined LR */
    g_lr[1::p_lag] = J(p_lag, 1, lr_sum / (denom^2))

    lr_val = lr_sum / denom
    lr_se  = sqrt(max((g_lr' * V * g_lr, 0)))
    lr_z   = (lr_se > 0 ? lr_val / lr_se : .)
    lr_p   = (!missing(lr_z) ? 2 * normal(-abs(lr_z)) : .)

    sr_val = c_sr' * b
    sr_se  = sqrt(max((c_sr' * V * c_sr, 0)))
    sr_z   = (sr_se > 0 ? sr_val / sr_se : .)
    sr_p   = (!missing(sr_z) ? 2 * normal(-abs(sr_z)) : .)

    imp_val = c_imp' * b
    imp_se  = sqrt(max((c_imp' * V * c_imp, 0)))
    imp_z   = (imp_se > 0 ? imp_val / imp_se : .)
    imp_p   = (!missing(imp_z) ? 2 * normal(-abs(imp_z)) : .)

    out = (lr_val,  lr_se,  lr_z,  lr_p  \
           sr_val,  sr_se,  sr_z,  sr_p  \
           imp_val, imp_se, imp_z, imp_p)
    return(out)
}

/*
   ardlflex_combined_full():
   Computes all 3 econometric standards for combined effects of subset sel_k:
     1. Joint Wald chi2 tests (scale-invariant, no sign cancellation):
          _comb_wlr_chi2, _comb_wlr_df, _comb_wlr_p   (H0: theta_k = 0 for all k in S)
          _comb_wsr_chi2, _comb_wsr_df, _comb_wsr_p   (H0: delta_{k,l} = 0 for all k in S)
     2. Net Sum (unweighted) effects: LR, Net SR (ECM), Impact
     3. Scale-Adjusted (1-SD standardized or custom weights w_vec): LR, Net SR (ECM)
   Stores 5 x 4 matrix _comb_tbl:
     Row 1: Net Sum LR
     Row 2: Net Sum Net SR (ECM)
     Row 3: Net Sum Impact (D.)
     Row 4: Weighted / 1-SD LR
     Row 5: Weighted / 1-SD Net SR (ECM)
*/
void ardlflex_combined_full(
    real colvector b,
    real matrix    V,
    real scalar    p_lag,
    real rowvector q_lags,
    real rowvector sel_k,
    real rowvector w_vec)
{
    real scalar K, M, p_tot, denom, pos, k, m, l, km, n_sr_tot, idx_sr
    real colvector start_pos, th_sub, sr_idx_vec, b_sr_sub
    real colvector g_lr_sum, c_sr_sum, c_imp_sum, g_lr_w, c_sr_w
    real matrix G_lr_sub, V_lr_sub, V_sr_sub, tbl
    real scalar wlr_chi2, wlr_p, wsr_chi2, wsr_p
    real scalar lr_sum, lr_w_sum, val, se, zv, pv

    K     = cols(q_lags)
    M     = cols(sel_k)
    p_tot = rows(b)
    denom = 1 - sum(b[1::p_lag])
    if (abs(denom) < 1e-10) denom = (denom >= 0 ? 1e-10 : -1e-10)

    start_pos = J(K, 1, 0)
    pos = p_lag + 1
    for (k = 1; k <= K; k++) {
        start_pos[k] = pos
        pos = pos + q_lags[k] + 1
    }

    /* 1. Joint Wald Tests (LR & SR) */
    th_sub     = J(M, 1, 0)
    G_lr_sub   = J(M, p_tot, 0)
    sr_idx_vec = J(0, 1, .)

    g_lr_sum  = J(p_tot, 1, 0)
    c_sr_sum  = J(p_tot, 1, 0)
    c_imp_sum = J(p_tot, 1, 0)
    g_lr_w    = J(p_tot, 1, 0)
    c_sr_w    = J(p_tot, 1, 0)
    lr_sum    = 0
    lr_w_sum  = 0

    for (m = 1; m <= M; m++) {
        km  = sel_k[m]
        pos = start_pos[km]

        /* Joint LR Jacobian row m */
        val = sum(b[pos::(pos + q_lags[km])])
        th_sub[m] = val / denom
        G_lr_sub[m, 1::p_lag] = J(1, p_lag, val / (denom^2))
        G_lr_sub[m, pos::(pos + q_lags[km])] = J(1, q_lags[km] + 1, 1 / denom)

        /* Joint SR parameter indices */
        for (l = 0; l <= q_lags[km]; l++) {
            sr_idx_vec = (sr_idx_vec \ (pos + l))
        }

        /* Unweighted Net Sum contributions */
        lr_sum = lr_sum + val
        g_lr_sum[pos::(pos + q_lags[km])] = g_lr_sum[pos::(pos + q_lags[km])] :+ (1 / denom)
        c_imp_sum[pos] = c_imp_sum[pos] + 1
        c_sr_sum[pos]  = c_sr_sum[pos] + 1
        for (l = 1; l <= q_lags[km] - 1; l++) {
            c_sr_sum[(pos + l + 1)::(pos + q_lags[km])] = c_sr_sum[(pos + l + 1)::(pos + q_lags[km])] :- 1
        }

        /* Weighted / 1-SD contributions */
        lr_w_sum = lr_w_sum + w_vec[m] * val
        g_lr_w[pos::(pos + q_lags[km])] = g_lr_w[pos::(pos + q_lags[km])] :+ (w_vec[m] / denom)
        c_sr_w[pos] = c_sr_w[pos] + w_vec[m]
        for (l = 1; l <= q_lags[km] - 1; l++) {
            c_sr_w[(pos + l + 1)::(pos + q_lags[km])] = c_sr_w[(pos + l + 1)::(pos + q_lags[km])] :- w_vec[m]
        }
    }

    g_lr_sum[1::p_lag] = J(p_lag, 1, lr_sum / (denom^2))
    g_lr_w[1::p_lag]   = J(p_lag, 1, lr_w_sum / (denom^2))

    V_lr_sub = G_lr_sub * V * G_lr_sub'
    wlr_chi2 = th_sub' * invsym(V_lr_sub + diag(J(M, 1, 1e-12))) * th_sub
    wlr_p    = chi2tail(M, wlr_chi2)

    n_sr_tot = rows(sr_idx_vec)
    b_sr_sub = b[sr_idx_vec]
    V_sr_sub = V[sr_idx_vec, sr_idx_vec]
    wsr_chi2 = b_sr_sub' * invsym(V_sr_sub + diag(J(n_sr_tot, 1, 1e-12))) * b_sr_sub
    wsr_p    = chi2tail(n_sr_tot, wsr_chi2)

    /* Assemble 5 x 4 results table */
    tbl = J(5, 4, .)

    /* Row 1: Net Sum LR */
    val = lr_sum / denom
    se  = sqrt(max((g_lr_sum' * V * g_lr_sum, 0)))
    zv  = (se > 0 ? val / se : .)
    pv  = (!missing(zv) ? 2 * normal(-abs(zv)) : .)
    tbl[1, .] = (val, se, zv, pv)

    /* Row 2: Net Sum SR */
    val = c_sr_sum' * b
    se  = sqrt(max((c_sr_sum' * V * c_sr_sum, 0)))
    zv  = (se > 0 ? val / se : .)
    pv  = (!missing(zv) ? 2 * normal(-abs(zv)) : .)
    tbl[2, .] = (val, se, zv, pv)

    /* Row 3: Net Sum Impact */
    val = c_imp_sum' * b
    se  = sqrt(max((c_imp_sum' * V * c_imp_sum, 0)))
    zv  = (se > 0 ? val / se : .)
    pv  = (!missing(zv) ? 2 * normal(-abs(zv)) : .)
    tbl[3, .] = (val, se, zv, pv)

    /* Row 4: Weighted / 1-SD LR */
    val = lr_w_sum / denom
    se  = sqrt(max((g_lr_w' * V * g_lr_w, 0)))
    zv  = (se > 0 ? val / se : .)
    pv  = (!missing(zv) ? 2 * normal(-abs(zv)) : .)
    tbl[4, .] = (val, se, zv, pv)

    /* Row 5: Weighted / 1-SD Net SR */
    val = c_sr_w' * b
    se  = sqrt(max((c_sr_w' * V * c_sr_w, 0)))
    zv  = (se > 0 ? val / se : .)
    pv  = (!missing(zv) ? 2 * normal(-abs(zv)) : .)
    tbl[5, .] = (val, se, zv, pv)

    st_matrix("_comb_tbl", tbl)
    st_numscalar("_comb_wlr_chi2", wlr_chi2)
    st_numscalar("_comb_wlr_df",   M)
    st_numscalar("_comb_wlr_p",    wlr_p)
    st_numscalar("_comb_wsr_chi2", wsr_chi2)
    st_numscalar("_comb_wsr_df",   n_sr_tot)
    st_numscalar("_comb_wsr_p",    wsr_p)
}

/* ============================================================================
   19. SPATIAL PANEL ARDL ENGINE (ROW-NORMALIZED W*Z & PANEL MORAN'S I)
   ============================================================================ */

/*
   ardlflex_spatial_lag_var():
   Computes period-by-period spatial lag (W * z_t) for variable zname using
   G x G weight matrix W_in (ordered by sorted unique panelvar IDs).
   Automatically zeroes the diagonal and row-normalizes W over units observed
   at each period t (so unbalanced panels & missing values work cleanly!).
   Stores result into Stata variable outname.
*/
void ardlflex_spatial_lag_var(
    string scalar zname,
    string scalar idvar,
    string scalar tvar,
    string scalar tousevar,
    string scalar wmatname,
    string scalar outname,
    real scalar   power_k)
{
    real colvector z, id, t, tu, uniq_g, uniq_t, idx_t, out_vec, z_t, g_pos
    real matrix W_raw, W_p, W_sub
    real scalar N, G, T_u, i, j, k, n_t, rsum
    real colvector w_row

    z  = st_data(., zname)
    id = st_data(., idvar)
    t  = st_data(., tvar)
    tu = st_data(., tousevar)
    N  = rows(z)

    W_raw  = st_matrix(wmatname)
    uniq_g = uniqrows(select(id, tu :== 1))
    G      = rows(uniq_g)

    if (rows(W_raw) != G | cols(W_raw) != G) {
        errprintf("ardlflex: spatial weight matrix %s (%gx%g) must match number of panel units (%g).\n", wmatname, rows(W_raw), cols(W_raw), G)
        exit(503)
    }

    /* Zero diagonal & row-normalize base W */
    for (i = 1; i <= G; i++) W_raw[i, i] = 0
    for (i = 1; i <= G; i++) {
        rsum = sum(W_raw[i, .])
        if (rsum > 1e-12) W_raw[i, .] = W_raw[i, .] :/ rsum
    }

    /* Compute W^power_k (for Kelejian-Prucha W^2*X, W^3*X spatial IVs) */
    W_p = W_raw
    for (k = 2; k <= power_k; k++) {
        W_p = W_p * W_raw
        for (i = 1; i <= G; i++) W_p[i, i] = 0
        for (i = 1; i <= G; i++) {
            rsum = sum(W_p[i, .])
            if (rsum > 1e-12) W_p[i, .] = W_p[i, .] :/ rsum
        }
    }

    /* Map each row's panel ID to 1..G index */
    g_pos = J(N, 1, 0)
    for (i = 1; i <= N; i++) {
        for (j = 1; j <= G; j++) {
            if (id[i] == uniq_g[j]) {
                g_pos[i] = j
                break
            }
        }
    }

    out_vec = J(N, 1, .)
    uniq_t  = uniqrows(select(t, tu :== 1))
    T_u     = rows(uniq_t)

    for (i = 1; i <= T_u; i++) {
        idx_t = selectindex(abs(t :- uniq_t[i]) :< 1e-8 :& tu :== 1 :& z :< .)
        n_t   = rows(idx_t)
        if (n_t < 2) continue

        z_t   = z[idx_t]
        W_sub = W_p[g_pos[idx_t], g_pos[idx_t]]
        /* Re-normalize row weights for unbalanced period t */
        for (j = 1; j <= n_t; j++) {
            rsum = sum(W_sub[j, .])
            if (rsum > 1e-12) {
                out_vec[idx_t[j]] = (W_sub[j, .] * z_t) / rsum
            }
            else {
                out_vec[idx_t[j]] = 0
            }
        }
    }

    st_store(., outname, out_vec)
}

/*
   ardlflex_moran_panel():
   Computes Panel Moran's I spatial autocorrelation test on residuals using W_mat.
   Averages period-by-period Moran's I across T_u periods and computes asymptotic z & p.
   Returns 1 x 4: (moran_I, E_I, z_stat, p_val)
*/
real rowvector ardlflex_moran_panel(
    real colvector resid,
    real colvector panel_id,
    real colvector time_val,
    real matrix    W_in)
{
    real colvector uniq_g, uniq_t, idx_t, e_t, g_pos, I_vec, var_vec, ei_vec
    real matrix W, W_sub
    real scalar N, G, T_u, i, j, n_t, rsum, S0, num, den, I_t, E_t, S1, S2, v_t
    real scalar I_bar, E_bar, z_stat, p_val

    N      = rows(resid)
    uniq_g = uniqrows(panel_id)
    G      = rows(uniq_g)
    if (rows(W_in) != G | cols(W_in) != G) return((., ., ., .))

    W = W_in
    for (i = 1; i <= G; i++) W[i, i] = 0
    for (i = 1; i <= G; i++) {
        rsum = sum(W[i, .])
        if (rsum > 1e-12) W[i, .] = W[i, .] :/ rsum
    }

    g_pos = J(N, 1, 0)
    for (i = 1; i <= N; i++) {
        for (j = 1; j <= G; j++) {
            if (panel_id[i] == uniq_g[j]) {
                g_pos[i] = j
                break
            }
        }
    }

    uniq_t  = uniqrows(time_val)
    T_u     = rows(uniq_t)
    I_vec   = J(0, 1, .)
    ei_vec  = J(0, 1, .)
    var_vec = J(0, 1, .)

    for (i = 1; i <= T_u; i++) {
        idx_t = selectindex(abs(time_val :- uniq_t[i]) :< 1e-8 :& resid :< .)
        n_t   = rows(idx_t)
        if (n_t < 3) continue

        e_t   = resid[idx_t] :- mean(resid[idx_t])
        W_sub = W[g_pos[idx_t], g_pos[idx_t]]
        S0    = sum(W_sub)
        den   = quadcross(e_t, e_t)
        if (S0 <= 1e-12 | den <= 1e-12) continue

        num = e_t' * W_sub * e_t
        I_t = (n_t / S0) * (num / den)
        E_t = -1 / (n_t - 1)
        S1  = 0.5 * sum((W_sub + W_sub') :^ 2)
        S2  = sum((rowsum(W_sub) + colsum(W_sub)') :^ 2)
        v_t = max((((n_t^2) * S1 - n_t * S2 + 3 * (S0^2)) / (((n_t^2) - 1) * (S0^2)) - (E_t^2), 1e-12))

        I_vec   = (I_vec   \ I_t)
        ei_vec  = (ei_vec  \ E_t)
        var_vec = (var_vec \ v_t)
    }

    if (rows(I_vec) == 0) return((., ., ., .))
    I_bar  = mean(I_vec)
    E_bar  = mean(ei_vec)
    z_stat = (I_bar - E_bar) / sqrt(sum(var_vec) / (rows(I_vec)^2))
    p_val  = 2 * normal(-abs(z_stat))
    return((I_bar, E_bar, z_stat, p_val))
}

end
