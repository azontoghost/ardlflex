# Novel econometric modules for ardlflex (R):
#   1. ardlflex_decompose -- Dynamic Variance & Historical Level Contribution Decomposition
#   2. ardlflex_decouple  -- Dynamic Tapio (2005) Elasticity Decoupling / Coupling Index
#   3. ardlflex_policy    -- Dynamic Policy Intervention, Cumulative AUC & Persistence Evaluator
#   4. ardlflex_endog     -- Reverse Causality Ratio (RCR), Lead-Exogeneity & Oster (2019) OVB Audit
#   5. ardlflex_causality -- Hybrid Nonlinear, Multi-Horizon & ECM Omnibus Causality (HNMS-Causality)
#   6. ardlflex_shocks    -- Pre-NARDL Large-Shock, Heavy-Tail & Asymmetry Screening Test
#
# Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
# ORCID:  https://orcid.org/0000-0001-5035-5983
# Email:  asumadusarkodiesamuel@yahoo.com

#' Dynamic Variance & Historical Level Contribution Decomposition
ardlflex_decompose <- function(object) {
  y_full <- as.numeric(object$data[[object$depvar]])
  t_idx <- object$touse_idx
  y <- y_full[t_idx]
  y_var <- max(stats::var(y), 1e-12)
  p_lag <- object$lags; q_lags <- object$q_lags; b <- object$b

  ar_comp <- numeric(length(t_idx))
  for (j in seq_len(p_lag)) ar_comp <- ar_comp + b[j] * y_full[t_idx - j]

  comps <- list(AR_Persistence = ar_comp)
  pos <- p_lag
  for (k in seq_along(object$all_xvars)) {
    xv <- object$all_xvars[k]
    x_full <- as.numeric(object$data[[xv]])
    qk <- q_lags[k]
    ck <- numeric(length(t_idx))
    for (l in 0:qk) ck <- ck + b[pos + l + 1L] * x_full[t_idx - l]
    comps[[xv]] <- ck
    pos <- pos + qk + 1L
  }
  sum_tr <- Reduce(`+`, comps)
  comps[["Breaks_FE_Const"]] <- object$fitted - sum_tr
  comps[["Unexplained_Residual"]] <- object$resid

  rows <- lapply(names(comps), function(nm) {
    v <- comps[[nm]]
    cv <- if (length(y) > 1L) stats::cov(v, y) else 0.0
    data.frame(
      component = nm,
      var_share_pct = 100 * cv / y_var,
      mean_level = mean(v),
      net_change = if (length(v) > 1L) v[length(v)] - v[1] else 0.0,
      stringsAsFactors = FALSE
    )
  })
  list(r2_pct = 100 * object$r2, table = do.call(rbind, rows), components = comps)
}

.classify_tapio <- function(elast, driver_growth = 1.0) {
  if (driver_growth >= 0) {
    if (elast < 0) return("Strong Decoupling (e < 0, growth > 0)")
    if (elast < 0.8) return("Weak Decoupling (0 <= e < 0.8)")
    if (elast <= 1.2) return("Expansive Coupling (0.8 <= e <= 1.2)")
    return("Expansive Negative Decoupling (e > 1.2)")
  } else {
    if (elast < 0) return("Strong Negative Decoupling (e < 0, growth < 0)")
    if (elast < 0.8) return("Weak Negative Decoupling (0 <= e < 0.8)")
    if (elast <= 1.2) return("Recessive Coupling (0.8 <= e <= 1.2)")
    return("Recessive Decoupling (e > 1.2)")
  }
}

#' Dynamic Tapio (2005) Elasticity Decoupling / Coupling Index
ardlflex_decouple <- function(object, driver_var, horizon = 12L, driver_growth = NULL) {
  k <- match(driver_var, object$all_xvars)
  if (is.na(k)) stop(sprintf("driver_var '%s' not found.", driver_var))
  mp <- .cum_mult_path(object$b, object$lags, object$q_lags, k, horizon)
  if (is.null(driver_growth)) {
    xv <- as.numeric(object$data[object$touse_idx, driver_var])
    driver_growth <- if (length(xv) > 1L) xv[length(xv)] - xv[1] else 1.0
  }
  lr_e <- object$theta[k]; lr_se <- object$theta_se[k]; sr_e <- mp$cum[1]
  p_vs_1 <- 2 * stats::pnorm(abs((lr_e - 1) / max(lr_se, 1e-12)), lower.tail = FALSE)
  states <- vapply(mp$cum, .classify_tapio, character(1), driver_growth = driver_growth)
  list(
    driver_var = driver_var, driver_growth = driver_growth,
    sr_elasticity = sr_e, sr_state = .classify_tapio(sr_e, driver_growth),
    lr_elasticity = lr_e, lr_se = lr_se,
    lr_ci95 = c(lr_e - 1.96 * lr_se, lr_e + 1.96 * lr_se),
    lr_state = .classify_tapio(lr_e, driver_growth),
    p_diff_from_coupling_1 = p_vs_1,
    path = data.frame(horizon = 0:horizon, elasticity = mp$cum, state = states, stringsAsFactors = FALSE)
  )
}

#' Dynamic Policy Intervention & Cumulative AUC Evaluator
ardlflex_policy <- function(object, policy_var = NULL, shock_mag = 1.0, pct = FALSE,
                            nobreak = FALSE, horizon = 12L, reps = 200L, seed = 42L) {
  if (nobreak) {
    cf <- ardlflex_cf(object, nobreak = TRUE, horizon = horizon, reps = reps, seed = seed)
    eff <- -cf$diff; lo <- -cf$diff_hi; hi <- -cf$diff_lo
    lr_eff <- eff[length(eff)]
    lbl <- "Structural Policy Break Intervention"
  } else {
    if (is.null(policy_var)) policy_var <- object$all_xvars[1]
    sh <- stats::setNames(shock_mag, policy_var)
    cf <- ardlflex_cf(object, shock = sh, pct = pct, horizon = horizon, reps = reps, seed = seed)
    eff <- cf$diff; lo <- cf$diff_lo; hi <- cf$diff_hi
    k <- match(policy_var, object$all_xvars)
    lr_eff <- if (!pct) object$theta[k] * shock_mag else eff[length(eff)]
    lbl <- sprintf("Policy Shock (%s: %+.2f%s)", policy_var, shock_mag, if (pct) "%" else "")
  }
  list(
    policy = lbl, immediate_impact = eff[1], long_run_effect = lr_eff,
    cumulative_auc = sum(eff), cumulative_auc_ci95 = c(sum(lo), sum(hi)),
    halflife = object$halflife,
    path = data.frame(horizon = seq_along(eff), policy_effect = eff, ci_lo = lo, ci_hi = hi,
                      cumulative_effect = cumsum(eff))
  )
}

#' Reverse Causality Ratio (RCR), Lead-Exogeneity & Oster (2019) OVB Sensitivity Audit
ardlflex_endog <- function(object, var, rmax_mult = 1.3) {
  k <- match(var, object$all_xvars)
  if (is.na(k)) stop(sprintf("Variable '%s' not found.", var))
  df <- object$data
  other_x <- setdiff(object$all_xvars, var)

  # Forward F
  pos <- object$lags + if (k > 1L) sum(object$q_lags[seq_len(k - 1L)] + 1L) else 0L
  qk <- object$q_lags[k]
  idx_f <- (pos + 1L):(pos + qk + 1L)
  bf <- object$b[idx_f]; Vf <- object$V[idx_f, idx_f, drop = FALSE]
  F_fwd <- as.numeric(t(bf) %*% .pinv(Vf) %*% bf) / max(length(idx_f), 1L)
  p_fwd <- stats::pf(max(F_fwd, 0), length(idx_f), max(object$n_obs - length(object$b), 1L), lower.tail = FALSE)

  # Reverse ARDL
  rev_res <- ardlflex(df, var, c(object$depvar, other_x), timevar = object$timevar,
                      panelvar = object$panelvar, lags = object$lags, alags = qk,
                      model_type = object$model_type, vce = object$vce)
  idx_r <- (rev_res$lags + 1L):(rev_res$lags + rev_res$q_lags[1] + 1L)
  br <- rev_res$b[idx_r]; Vr <- rev_res$V[idx_r, idx_r, drop = FALSE]
  F_rev <- as.numeric(t(br) %*% .pinv(Vr) %*% br) / max(length(idx_r), 1L)
  p_rev <- stats::pf(max(F_rev, 0), length(idx_r), max(rev_res$n_obs - length(rev_res$b), 1L), lower.tail = FALSE)

  rcr <- F_rev / max(F_fwd + F_rev, 1e-12)
  rc_verdict <- if (p_fwd < 0.05 && p_rev >= 0.05) {
    sprintf("Unidirectional (%s -> %s; no reverse causality)", var, object$depvar)
  } else if (p_fwd >= 0.05 && p_rev < 0.05) {
    sprintf("Reverse Causality Detected (%s -> %s)", object$depvar, var)
  } else if (p_fwd < 0.05 && p_rev < 0.05) {
    sprintf("Bidirectional Feedback (%s <-> %s; IV recommended)", var, object$depvar)
  } else {
    "Weak/Independent Dynamic Link"
  }

  # Lead-exogeneity test
  xf <- as.numeric(df[[var]])
  lead_x <- c(xf[-1], NA_real_)
  if (!is.null(object$panelvar)) {
    ids <- df[[object$panelvar]]
    lead_x[ids[-length(ids)] != ids[-1]] <- NA_real_
  }
  lxs <- lead_x[object$touse_idx]
  ok <- is.finite(lxs) & is.finite(object$resid)
  if (sum(ok) > 5L) {
    Xl <- cbind(1, lxs[ok]); bl <- as.numeric(.pinv(crossprod(Xl)) %*% crossprod(Xl, object$resid[ok]))
    el <- object$resid[ok] - as.numeric(Xl %*% bl)
    Vl <- (sum(el^2) / max(length(el) - 2L, 1L)) * .pinv(crossprod(Xl))
    t_lead <- bl[2] / sqrt(max(Vl[2, 2], 1e-12))
    p_lead <- 2 * stats::pnorm(abs(t_lead), lower.tail = FALSE)
  } else { t_lead <- NA_real_; p_lead <- NA_real_ }

  # Oster (2019) OVB Sensitivity
  short_res <- ardlflex(df, object$depvar, var, timevar = object$timevar, panelvar = object$panelvar,
                        lags = object$lags, alags = qk, model_type = object$model_type, vce = object$vce)
  b_ctrl <- object$theta[k]; b_sh <- short_res$theta[1]
  R_ctrl <- object$r2; R_sh <- short_res$r2; R_max <- min(rmax_mult * R_ctrl, 1.0)
  denom <- (b_sh - b_ctrl) * max(R_max - R_ctrl, 1e-8)
  if (abs(denom) > 1e-10 && abs(R_ctrl - R_sh) > 1e-8) {
    oster_d <- (b_ctrl * (R_ctrl - R_sh)) / denom
    beta_adj <- b_ctrl - (b_sh - b_ctrl) * ((R_max - R_ctrl) / max(R_ctrl - R_sh, 1e-8))
  } else { oster_d <- Inf; beta_adj <- b_ctrl }

  t_lr <- abs(b_ctrl / max(object$theta_se[k], 1e-12))
  f2 <- (t_lr^2) / max(object$n_obs - length(object$b), 1L)
  rv <- 0.5 * (sqrt(f2^2 + 4 * f2) - f2)
  ovb_v <- if (!is.finite(oster_d) || abs(oster_d) >= 1) "Robust to OVB (|delta*| >= 1)" else "Sensitive to OVB (|delta*| < 1; add controls or IV)"

  list(var = var, F_forward = F_fwd, p_forward = p_fwd, F_reverse = F_rev, p_reverse = p_rev,
       reverse_causality_ratio = rcr, lead_exog_t = t_lead, lead_exog_p = p_lead, rc_verdict = rc_verdict,
       beta_short = b_sh, beta_controlled = b_ctrl, R_short = R_sh, R_controlled = R_ctrl, R_max = R_max,
       oster_delta = oster_d, oster_beta_adj = beta_adj, robustness_value_rv = rv, ovb_verdict = ovb_v)
}

#' ARDL-Flex Hybrid Nonlinear, Multi-Horizon & ECM Omnibus Causality Test (HNMS-Causality)
ardlflex_causality <- function(data, cause, effect, timevar, panelvar = NULL,
                               lags = 2L, dmax = 1L, controls = NULL) {
  mtype <- if (!is.null(panelvar)) "dfe" else "ts"
  vce_u <- if (!is.null(panelvar)) "cluster" else "hac"
  ind <- c(cause, controls)

  # 1. Toda-Yamamoto (p + dmax) linear Wald
  ty <- ardlflex(data, effect, ind, timevar = timevar, panelvar = panelvar,
                 lags = lags + dmax, alags = lags + dmax, model_type = mtype, vce = vce_u)
  idx_ty <- (ty$lags + 2L):(ty$lags + lags + 1L)
  b_ty <- ty$b[idx_ty]; V_ty <- ty$V[idx_ty, idx_ty, drop = FALSE]
  chi2_ty <- as.numeric(t(b_ty) %*% .pinv(V_ty) %*% b_ty)
  p_ty <- stats::pchisq(max(chi2_ty, 0), df = lags, lower.tail = FALSE)

  # 2. Nonlinear Asymmetric Causality
  nl <- ardlflex(data, effect, ind, timevar = timevar, panelvar = panelvar,
                 lags = lags, alags = lags, asymmetric = cause, model_type = mtype, vce = vce_u)
  n_nl <- nl$q_lags[1] + 1L + nl$q_lags[2] + 1L
  idx_nl <- (nl$lags + 1L):(nl$lags + n_nl)
  b_nl <- nl$b[idx_nl]; V_nl <- nl$V[idx_nl, idx_nl, drop = FALSE]
  chi2_nl <- as.numeric(t(b_nl) %*% .pinv(V_nl) %*% b_nl)
  p_nl <- stats::pchisq(max(chi2_nl, 0), df = n_nl, lower.tail = FALSE)

  # 3. Long-Run ECM Cointegrating Causality
  lr <- ardlflex(data, effect, ind, timevar = timevar, panelvar = panelvar,
                 lags = lags, alags = lags, model_type = mtype, vce = vce_u)
  prod_v <- lr$phi * lr$theta[1]
  se_p <- sqrt((lr$theta[1] * lr$phi_se)^2 + (lr$phi * lr$theta_se[1])^2)
  z_lr <- abs(prod_v / max(se_p, 1e-12))
  p_lr <- 2 * stats::pnorm(z_lr, lower.tail = FALSE)

  # 4. Cauchy Combination Omnibus Test
  pv <- pmin(pmax(c(p_ty, p_nl, p_lr), 1e-15), 1 - 1e-15)
  T_c <- mean(tan((0.5 - pv) * pi))
  p_om <- min(max(0.5 - atan(T_c) / pi, 0), 1)
  verdict <- if (p_om < 0.05) {
    if (p_nl < 0.05 && p_ty >= 0.05) {
      sprintf("CAUSALITY DETECTED (%s -> %s): Purely Nonlinear/Asymmetric", cause, effect)
    } else if (p_lr < 0.05 && p_ty < 0.05) {
      sprintf("CAUSALITY DETECTED (%s -> %s): Short-Run & Long-Run", cause, effect)
    } else {
      sprintf("CAUSALITY DETECTED (%s -> %s)", cause, effect)
    }
  } else {
    sprintf("No significant causality (%s -/-> %s)", cause, effect)
  }

  list(cause = cause, effect = effect, ty_linear_chi2 = chi2_ty, ty_linear_p = p_ty,
       nonlinear_chi2 = chi2_nl, nonlinear_p = p_nl, lr_ecm_z = z_lr, lr_ecm_p = p_lr,
       omnibus_cauchy_stat = T_c, omnibus_p = p_om, verdict = verdict)
}

#' Pre-NARDL Large-Shock, Heavy-Tail & Asymmetry Screening Diagnostic
ardlflex_shocks <- function(data, var, timevar, panelvar = NULL, depvar = NULL, threshold_sd = 2.0) {
  df <- as.data.frame(data)
  if (!is.null(panelvar)) {
    df <- df[order(df[[panelvar]], df[[timevar]]), , drop = FALSE]
    dx <- unlist(lapply(split(df[[var]], df[[panelvar]]), function(v) diff(as.numeric(v))))
  } else {
    df <- df[order(df[[timevar]]), , drop = FALSE]
    dx <- diff(as.numeric(df[[var]]))
  }
  dx <- dx[is.finite(dx)]
  n <- length(dx)
  z <- (dx - mean(dx)) / max(stats::sd(dx), 1e-12)
  n2 <- sum(abs(z) > threshold_sd); n3 <- sum(abs(z) > 3.0)
  pct2 <- 100 * n2 / n; pct3 <- 100 * n3 / n
  xc <- dx - mean(dx)
  m2 <- mean(xc^2); m3 <- mean(xc^3); m4 <- mean(xc^4)
  skew <- m3 / max(m2^1.5, 1e-12)
  ex_kurt <- m4 / max(m2^2, 1e-12) - 3.0
  jb_p <- stats::pchisq((n / 6) * (skew^2 + 0.25 * ex_kurt^2), df = 2, lower.tail = FALSE)
  pm <- mean(dx[dx > 0]); nm <- mean(abs(dx[dx < 0]))
  asym_r <- if (is.finite(pm) && is.finite(nm) && nm > 0) pm / nm else NA_real_

  nl_F <- NA_real_; nl_p <- NA_real_
  if (!is.null(depvar) && depvar %in% names(df)) {
    dy <- diff(as.numeric(df[[depvar]])); dxf <- diff(as.numeric(df[[var]]))
    ok <- is.finite(dy) & is.finite(dxf)
    dyv <- dy[ok]; dxs <- (dxf[ok] - mean(dxf[ok])) / max(stats::sd(dxf[ok]), 1e-12)
    X0 <- cbind(1, dxs); X1 <- cbind(1, dxs, dxs^2, dxs^3)
    rss0 <- sum((dyv - X0 %*% (.pinv(crossprod(X0)) %*% crossprod(X0, dyv)))^2)
    rss1 <- max(sum((dyv - X1 %*% (.pinv(crossprod(X1)) %*% crossprod(X1, dyv)))^2), 1e-12)
    nl_F <- ((rss0 - rss1) / 2) / (rss1 / max(length(dyv) - 4L, 1L))
    nl_p <- stats::pf(max(nl_F, 0), 2, max(length(dyv) - 4L, 1L), lower.tail = FALSE)
  }

  large <- (pct2 >= 6.0) || (n3 >= 2L) || (ex_kurt > 1.5)
  asym_f <- (abs(skew) > 0.5) || (is.finite(asym_r) && (asym_r > 1.25 || asym_r < 0.80))
  nl_f <- is.finite(nl_p) && nl_p < 0.05
  rec <- if (large && (asym_f || nl_f)) {
    "Multi-Threshold Quantile-Decomposed ARDL (qdecomp, nq=4) STRONGLY RECOMMENDED"
  } else if (asym_f || nl_f) {
    "2-Regime Asymmetric NARDL (asymmetric) RECOMMENDED"
  } else if (large) {
    "Large shocks detected: consider breaks='auto' or qdecomp"
  } else {
    "Linear ARDL sufficient (no severe large shocks or asymmetry detected)"
  }
  list(var = var, n_diffs = n, n_large_shocks_2sd = n2, pct_large_shocks_2sd = pct2,
       n_extreme_shocks_3sd = n3, skewness = skew, excess_kurtosis = ex_kurt, jb_p = jb_p,
       pos_neg_magnitude_ratio = asym_r, nonlinearity_F = nl_F, nonlinearity_p = nl_p,
       has_large_shocks = large, recommendation = rec)
}
