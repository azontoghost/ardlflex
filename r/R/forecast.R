# Dynamic multi-step forecasting and counterfactual simulation for ardlflex (R)
# Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
# Email: asumadusarkodiesamuel@yahoo.com

.extrapolate_exog <- function(X_hist, steps, mode = "hold", scenario = NULL) {
  K <- ncol(X_hist)
  if (!is.null(scenario)) {
    sc <- as.matrix(scenario)
    if (nrow(sc) != steps || ncol(sc) != K) stop("Scenario dimensions must match (steps, K).")
    return(sc)
  }
  out <- matrix(0, steps, K)
  for (k in seq_len(K)) {
    col <- X_hist[, k]
    valid <- col[is.finite(col)]
    if (length(valid) == 0) next
    last <- valid[length(valid)]
    if (mode == "hold") {
      out[, k] <- last
    } else if (mode == "drift") {
      drift <- if (length(valid) > 1) (last - valid[1]) / (length(valid) - 1) else 0.0
      out[, k] <- last + seq_len(steps) * drift
    } else if (mode == "ar") {
      if (length(valid) >= 4) {
        y_ar <- valid[-1]
        X_ar <- cbind(1, valid[-length(valid)])
        cf <- as.numeric(.pinv(crossprod(X_ar)) %*% crossprod(X_ar, y_ar))
        c0 <- cf[1]; rho <- max(min(cf[2], 0.98), -0.98)
      } else {
        c0 <- 0.0; rho <- 1.0
      }
      cur <- last
      for (h in seq_len(steps)) {
        cur <- c0 + rho * cur
        out[h, k] <- cur
      }
    } else {
      stop("exog must be 'hold', 'drift', 'ar', or a scenario matrix/data.frame.")
    }
  }
  out
}

.simulate_path <- function(b, p_lag, q_lags, colnames_b, all_xvars,
                           y_init, X_init, X_fut, t_fut, breaks, breakslope,
                           fe_val = 0.0, eps_fut = NULL, disable_breaks = FALSE) {
  steps <- length(t_fut)
  K <- length(q_lags)
  lam <- b[seq_len(p_lag)]
  deltas <- vector("list", K)
  pos <- p_lag
  for (k in seq_len(K)) {
    qk <- q_lags[k]
    deltas[[k]] <- b[(pos + 1):(pos + qk + 1)]
    pos <- pos + qk + 1
  }
  c_idx <- match("_cons", colnames_b)
  const_val <- if (!is.na(c_idx)) b[c_idx] else 0.0

  y_buf <- as.numeric(y_init)
  X_buf <- rbind(X_init, X_fut)
  n_init <- length(y_init)
  y_out <- numeric(steps)

  for (h in seq_len(steps)) {
    val <- fe_val + const_val
    n_b <- length(y_buf)
    for (j in seq_len(p_lag)) val <- val + lam[j] * y_buf[n_b - j + 1L]
    idx_now <- n_init + h
    for (k in seq_len(K)) {
      qk <- q_lags[k]; dk <- deltas[[k]]
      for (l in 0:qk) {
        if (idx_now - l >= 1L) val <- val + dk[l + 1L] * X_buf[idx_now - l, k]
      }
    }
    if (length(breaks) > 0 && !disable_breaks) {
      for (bi in seq_along(breaks)) {
        if (t_fut[h] >= breaks[bi]) {
          bi_idx <- match(sprintf("brk_%d", bi), colnames_b)
          if (!is.na(bi_idx)) val <- val + b[bi_idx]
          if (breakslope) {
            for (k in seq_len(K)) {
              sl_idx <- match(sprintf("brk%d_%s", bi, all_xvars[k]), colnames_b)
              if (!is.na(sl_idx)) val <- val + b[sl_idx] * X_buf[idx_now, k]
            }
          }
        }
      }
    }
    if (!is.null(eps_fut)) val <- val + eps_fut[h]
    y_out[h] <- val
    y_buf <- c(y_buf, val)
  }
  y_out
}

.extract_unit_history <- function(object, panel = NULL, origin = NULL) {
  df <- object$data
  if (!is.null(object$panelvar)) {
    if (is.null(panel)) panel <- df[[object$panelvar]][1]
    df <- df[df[[object$panelvar]] == panel, , drop = FALSE]
    fe_val <- if (!is.null(object$fe[[as.character(panel)]])) object$fe[[as.character(panel)]] else 0.0
  } else {
    fe_val <- 0.0
  }
  df <- df[order(df[[object$timevar]]), , drop = FALSE]
  if (!is.null(origin)) df <- df[df[[object$timevar]] <= origin, , drop = FALSE]
  list(
    t = as.numeric(df[[object$timevar]]),
    y = as.numeric(df[[object$depvar]]),
    X = as.matrix(df[, object$all_xvars, drop = FALSE]),
    fe = fe_val
  )
}

# Standardized IPCC AR5 Representative Concentration Pathways (van Vuuren et al., 2011)
.rcp_years <- seq(2000, 2100, by = 10)
.rcp_table <- list(
  rcp26 = list(
    forcing = c(1.75, 2.15, 2.65, 2.95, 3.05, 3.00, 2.90, 2.80, 2.72, 2.65, 2.60),
    co2eq   = c(375,  400,  430,  450,  460,  455,  445,  435,  430,  425,  421),
    temp    = c(0.60, 0.85, 1.10, 1.35, 1.50, 1.60, 1.60, 1.58, 1.55, 1.52, 1.50)
  ),
  rcp45 = list(
    forcing = c(1.75, 2.15, 2.65, 3.15, 3.65, 4.05, 4.28, 4.38, 4.44, 4.48, 4.50),
    co2eq   = c(375,  400,  435,  475,  520,  560,  595,  620,  635,  645,  650),
    temp    = c(0.60, 0.85, 1.12, 1.45, 1.75, 2.00, 2.18, 2.30, 2.38, 2.42, 2.45)
  ),
  rcp60 = list(
    forcing = c(1.75, 2.15, 2.60, 3.05, 3.55, 4.10, 4.70, 5.25, 5.65, 5.88, 6.00),
    co2eq   = c(375,  400,  430,  465,  515,  575,  645,  720,  785,  825,  850),
    temp    = c(0.60, 0.85, 1.10, 1.40, 1.70, 2.05, 2.35, 2.65, 2.90, 3.05, 3.15)
  ),
  rcp85 = list(
    forcing = c(1.75, 2.15, 2.70, 3.35, 4.10, 4.95, 5.85, 6.70, 7.45, 8.05, 8.50),
    co2eq   = c(375,  400,  440,  495,  575,  675,  800,  945, 1100, 1240, 1370),
    temp    = c(0.60, 0.85, 1.15, 1.55, 2.00, 2.50, 3.05, 3.60, 4.10, 4.55, 4.90)
  )
)

#' Standardized IPCC RCP Pathway Generator (RCP 2.6, 4.5, 6.0, 8.5 up to 2100)
ardlflex_rcp <- function(rcp = "rcp45", start_year = 2025, steps = 25L,
                         step_years = 1.0, metric = c("forcing", "co2eq", "temp")) {
  metric <- match.arg(metric)
  key <- tolower(gsub("[ ._-]", "", rcp))
  if (!key %in% names(.rcp_table)) stop("rcp must be 'rcp26', 'rcp45', 'rcp60', or 'rcp85'.")
  yrs <- pmin(start_year + seq_len(steps) * step_years, 2100)
  base_v <- stats::approx(.rcp_years, .rcp_table[[key]][[metric]], xout = min(start_year, 2100), rule = 2)$y
  vals <- stats::approx(.rcp_years, .rcp_table[[key]][[metric]], xout = yrs, rule = 2)$y
  data.frame(year = yrs, rcp = key, metric = metric, value = vals, rel_index = vals / max(base_v, 1e-12))
}

#' Dynamic Multi-Step ARDL Forecast (with optional IPCC RCP Scenarios up to 2100)
ardlflex_fcast <- function(object, steps = 8L, origin = NULL, exog = "hold",
                           ci_method = c("analytic", "bootstrap", "conformal"),
                           reps = 200L, level = 0.95, panel = NULL, seed = 42L,
                           rcp = NULL, rcp_vars = NULL, rcp_metric = "forcing",
                           rcp_start_year = NULL, rcp_log = FALSE) {
  ci_method <- match.arg(ci_method)
  hist <- .extract_unit_history(object, panel = panel, origin = origin)
  t_fut <- hist$t[length(hist$t)] + seq_len(steps) * object$tdelta

  X_fut <- if (is.data.frame(exog) || is.matrix(exog)) {
    .extrapolate_exog(hist$X, steps, scenario = as.matrix(exog[, object$all_xvars, drop = FALSE]))
  } else {
    .extrapolate_exog(hist$X, steps, mode = exog)
  }

  rcp_yrs <- NULL
  if (!is.null(rcp)) {
    last_t <- hist$t[length(hist$t)]
    sy <- if (!is.null(rcp_start_year)) rcp_start_year else if (last_t >= 1950 && last_t <= 2099) last_t else 2025
    rdf <- ardlflex_rcp(rcp = rcp, start_year = sy, steps = steps, step_years = object$tdelta, metric = rcp_metric)
    rcp_yrs <- rdf$year
    rel <- rdf$rel_index
    targets <- if (!is.null(rcp_vars)) rcp_vars else object$all_xvars[1]
    for (tv in targets) {
      k <- match(tv, object$all_xvars)
      if (is.na(k)) stop(sprintf("rcp_var '%s' not found.", tv))
      lx <- hist$X[nrow(hist$X), k]
      X_fut[, k] <- if (rcp_log) lx + log(pmax(rel, 1e-12)) else lx * rel
    }
  }

  y_hat <- .simulate_path(
    object$b, object$lags, object$q_lags, object$colnames, object$all_xvars,
    hist$y, hist$X, X_fut, t_fut, object$breaks, object$breakslope, hist$fe
  )

  alpha <- 1 - level
  z_crit <- stats::qnorm(1 - alpha / 2)
  lam <- object$b[seq_len(object$lags)]
  psi <- numeric(steps); psi[1] <- 1.0
  if (steps >= 2) {
    for (h in 2:steps) {
      s <- 0.0
      for (j in seq_len(min(object$lags, h - 1L))) s <- s + lam[j] * psi[h - j]
      psi[h] <- s
    }
  }

  if (ci_method == "analytic") {
    se_h <- object$rmse * sqrt(cumsum(psi^2))
    lo <- y_hat - z_crit * se_h
    hi <- y_hat + z_crit * se_h
  } else if (ci_method == "bootstrap") {
    set.seed(seed)
    res_pool <- object$resid[is.finite(object$resid)]
    res_pool <- res_pool - mean(res_pool)
    draws <- matrix(0, reps, steps)
    for (r in seq_len(reps)) {
      eps_r <- sample(res_pool, steps, replace = TRUE)
      draws[r, ] <- .simulate_path(
        object$b, object$lags, object$q_lags, object$colnames, object$all_xvars,
        hist$y, hist$X, X_fut, t_fut, object$breaks, object$breakslope, hist$fe,
        eps_fut = eps_r
      )
    }
    se_h <- apply(draws, 2, stats::sd)
    lo <- apply(draws, 2, stats::quantile, probs = alpha / 2)
    hi <- apply(draws, 2, stats::quantile, probs = 1 - alpha / 2)
  } else {
    res_abs <- abs(object$resid[is.finite(object$resid)])
    n_cal <- length(res_abs)
    q_lvl <- min(ceiling((1 - alpha) * (n_cal + 1)) / max(n_cal, 1), 1.0)
    q1 <- as.numeric(stats::quantile(res_abs, probs = q_lvl))
    half_w <- q1 * sqrt(cumsum(psi^2))
    se_h <- half_w / max(z_crit, 1e-6)
    lo <- y_hat - half_w
    hi <- y_hat + half_w
  }

  out <- data.frame(horizon = seq_len(steps), time = t_fut, yhat = y_hat, se = se_h, lo = lo, hi = hi)
  names(out)[2] <- object$timevar
  if (!is.null(rcp_yrs)) out$rcp_year <- rcp_yrs
  out
}

#' Dynamic Policy Counterfactual Simulation (Shocks & Historical No-Break)
ardlflex_cf <- function(object, shock = NULL, pct = FALSE, duration = NULL,
                        nobreak = FALSE, start = NULL, horizon = 12L,
                        exog = "hold", reps = 200L, level = 0.95,
                        panel = NULL, seed = 42L) {
  if (!nobreak && is.null(shock)) stop("Provide `shock` (named numeric vector) or set `nobreak = TRUE`.")

  if (nobreak && length(object$breaks) > 0) {
    hist <- .extract_unit_history(object, panel = panel, origin = NULL)
    t0 <- if (!is.null(start)) start else object$breaks[1]
    idx0 <- which(hist$t >= t0)[1]
    min_lag <- max(c(object$lags, object$q_lags)) + 1L
    idx0 <- max(idx0, min_lag + 1L)
    idx_end <- min(idx0 + horizon - 1L, length(hist$t))
    y_init <- hist$y[1:(idx0 - 1L)]
    X_init <- hist$X[1:(idx0 - 1L), , drop = FALSE]
    X_base_fut <- hist$X[idx0:idx_end, , drop = FALSE]
    t_fut <- hist$t[idx0:idx_end]
    H <- length(t_fut)
    X_cf_fut <- X_base_fut
  } else {
    hist <- .extract_unit_history(object, panel = panel, origin = start)
    H <- as.integer(horizon)
    y_init <- hist$y; X_init <- hist$X
    t_fut <- hist$t[length(hist$t)] + seq_len(H) * object$tdelta
    X_base_fut <- .extrapolate_exog(hist$X, H, mode = exog)
    X_cf_fut <- X_base_fut
  }

  dur <- if (is.null(duration)) H else min(as.integer(duration), H)
  if (!is.null(shock)) {
    for (vn in names(shock)) {
      k <- match(vn, object$all_xvars)
      if (is.na(k)) stop(sprintf("Shock variable '%s' not found.", vn))
      mag <- as.numeric(shock[[vn]])
      if (pct) {
        X_cf_fut[seq_len(dur), k] <- X_cf_fut[seq_len(dur), k] * (1 + mag / 100)
      } else {
        X_cf_fut[seq_len(dur), k] <- X_cf_fut[seq_len(dur), k] + mag
      }
    }
  }

  y_base <- .simulate_path(
    object$b, object$lags, object$q_lags, object$colnames, object$all_xvars,
    y_init, X_init, X_base_fut, t_fut, object$breaks, object$breakslope, hist$fe,
    disable_breaks = FALSE
  )
  y_cf <- .simulate_path(
    object$b, object$lags, object$q_lags, object$colnames, object$all_xvars,
    y_init, X_init, X_cf_fut, t_fut, object$breaks, object$breakslope, hist$fe,
    disable_breaks = nobreak
  )
  diff_v <- y_cf - y_base

  # Parameter-uncertainty Monte Carlo draws using eigen-square-root of V
  set.seed(seed)
  V_sym <- 0.5 * (object$V + t(object$V))
  eg <- eigen(V_sym, symmetric = TRUE)
  V_half <- eg$vectors %*% diag(sqrt(pmax(eg$values, 0)), nrow(V_sym))
  nb <- length(object$b)
  diff_draws <- matrix(0, reps, H)
  for (r in seq_len(reps)) {
    b_r <- object$b + as.numeric(V_half %*% stats::rnorm(nb))
    yb <- .simulate_path(b_r, object$lags, object$q_lags, object$colnames, object$all_xvars,
                         y_init, X_init, X_base_fut, t_fut, object$breaks, object$breakslope, hist$fe,
                         disable_breaks = FALSE)
    yc <- .simulate_path(b_r, object$lags, object$q_lags, object$colnames, object$all_xvars,
                         y_init, X_init, X_cf_fut, t_fut, object$breaks, object$breakslope, hist$fe,
                         disable_breaks = nobreak)
    diff_draws[r, ] <- yc - yb
  }

  alpha <- 1 - level
  out <- data.frame(
    horizon = seq_len(H), time = t_fut,
    baseline = y_base, counterfactual = y_cf, diff = diff_v,
    diff_se = apply(diff_draws, 2, stats::sd),
    diff_lo = apply(diff_draws, 2, stats::quantile, probs = alpha / 2),
    diff_hi = apply(diff_draws, 2, stats::quantile, probs = 1 - alpha / 2)
  )
  names(out)[2] <- object$timevar
  out
}
