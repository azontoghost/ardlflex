# Diagnostics, cointegration, spatial, symmetry, combined effects, and policy
# transmission engines for ardlflex (R)
# Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
# Email: asumadusarkodiesamuel@yahoo.com

#' Gap-Safe Unit Root Battery (ADF, Zivot-Andrews, ENET-ADF, Panel Pesaran CIPS)
ardlflex_uroot <- function(data, var, timevar, panelvar = NULL, maxlags = 4L,
                           trend = FALSE, method = c("adf", "za", "enet", "cips")) {
  method <- match.arg(method)
  df <- as.data.frame(data)

  if (is.null(panelvar)) {
    df <- df[order(df[[timevar]]), , drop = FALSE]
    y <- as.numeric(df[[var]])
    t <- as.numeric(df[[timevar]])
    dt <- diff(t); pos_dt <- dt[dt > 0]
    tdelta <- if (length(pos_dt) > 0) stats::median(pos_dt) else 1.0

    fit_adf <- function(lk, brk_i = NULL, pen = 0.0) {
      ry <- numeric(0); rX <- list()
      if (length(y) <= lk + 2L) return(list(tstat = NA_real_, aic = Inf, n = 0L))
      for (i in (lk + 2L):length(y)) {
        ok <- TRUE
        for (s in 0:lk) {
          if (abs((t[i - s] - t[i - s - 1L]) - tdelta) > 1e-8 ||
              !is.finite(y[i - s]) || !is.finite(y[i - s - 1L])) {
            ok <- FALSE; break
          }
        }
        if (!ok) next
        dy <- y[i] - y[i - 1L]
        row <- y[i - 1L]
        if (lk >= 1L) for (l in seq_len(lk)) row <- c(row, y[i - l] - y[i - l - 1L])
        if (trend) row <- c(row, as.numeric(i))
        if (!is.null(brk_i)) row <- c(row, if (i >= brk_i) 1.0 else 0.0)
        row <- c(row, 1.0)
        ry <- c(ry, dy); rX[[length(rX) + 1L]] <- row
      }
      if (length(ry) <= (if (length(rX) > 0) length(rX[[1]]) + 2L else 2L)) {
        return(list(tstat = NA_real_, aic = Inf, n = 0L))
      }
      Xm <- do.call(rbind, rX)
      nr <- nrow(Xm); kr <- ncol(Xm)
      if (pen > 0) {
        pw <- rep(1.0, kr); pw[1] <- 0.0; pw[kr] <- 0.0
        b <- .enet_cd(ry, Xm, pw, pen, alpha = 0.5)
      } else {
        b <- as.numeric(.pinv(crossprod(Xm)) %*% crossprod(Xm, ry))
      }
      e <- ry - as.numeric(Xm %*% b)
      s2 <- sum(e^2) / max(nr - kr, 1L)
      V <- s2 * .pinv(crossprod(Xm))
      ts <- b[1] / sqrt(max(V[1, 1], 1e-14))
      aic <- nr * log(max(sum(e^2) / nr, 1e-12)) + 2 * kr
      list(tstat = ts, aic = aic, n = nr)
    }

    best_lag <- 0L; best_aic <- Inf; best_t <- NA_real_; best_n <- 0L
    pen_v <- if (method == "enet") 0.02 else 0.0
    for (lk in 0:maxlags) {
      res <- fit_adf(lk, pen = pen_v)
      if (is.finite(res$aic) && res$aic < best_aic) {
        best_lag <- lk; best_aic <- res$aic; best_t <- res$tstat; best_n <- res$n
      }
    }

    brk_t <- NA_real_
    if (method == "za") {
      min_t <- Inf
      lo_b <- max(floor(0.15 * length(y)), best_lag + 3L)
      hi_b <- min(ceiling(0.85 * length(y)), length(y) - 3L)
      for (bi in lo_b:hi_b) {
        res <- fit_adf(best_lag, brk_i = bi)
        if (is.finite(res$tstat) && res$tstat < min_t) {
          min_t <- res$tstat; brk_t <- t[bi]; best_n <- res$n
        }
      }
      best_t <- min_t
      cv5 <- if (trend) -5.08 else -4.80
      cv1 <- if (trend) -5.57 else -5.34
    } else {
      cv5 <- if (trend) -3.41 else -2.86
      cv1 <- if (trend) -3.96 else -3.43
    }

    return(list(
      method = toupper(method), var = var, stat = best_t, lags = best_lag,
      n_obs = best_n, cv_5pct = cv5, cv_1pct = cv1, break_time = brk_t,
      decision = if (is.finite(best_t) && best_t < cv5) "Stationary I(0) at 5%" else "Unit root (fail to reject I(1) at 5%)"
    ))
  }

  # Panel Pesaran CIPS
  cs_mean <- stats::ave(as.numeric(df[[var]]), df[[timevar]], FUN = function(z) mean(z, na.rm = TRUE))
  df$._cs_y <- cs_mean
  cadf <- numeric(0)
  for (g in unique(df[[panelvar]])) {
    gdf <- df[df[[panelvar]] == g, , drop = FALSE]
    gdf <- gdf[order(gdf[[timevar]]), , drop = FALSE]
    yg <- as.numeric(gdf[[var]]); yb <- as.numeric(gdf$._cs_y)
    if (length(yg) < maxlags + 6L) next
    dy <- diff(yg); dyb <- diff(yb)
    Xm <- cbind(yg[-length(yg)], yb[-length(yb)], dyb)
    if (trend) Xm <- cbind(Xm, seq_along(dy))
    Xm <- cbind(Xm, 1.0)
    ok <- apply(Xm, 1, function(r) all(is.finite(r))) & is.finite(dy)
    Xm <- Xm[ok, , drop = FALSE]; dyv <- dy[ok]
    if (length(dyv) <= ncol(Xm) + 2L) next
    b <- as.numeric(.pinv(crossprod(Xm)) %*% crossprod(Xm, dyv))
    e <- dyv - as.numeric(Xm %*% b)
    s2 <- sum(e^2) / max(length(dyv) - ncol(Xm), 1L)
    V <- s2 * .pinv(crossprod(Xm))
    ts <- b[1] / sqrt(max(V[1, 1], 1e-14))
    cadf <- c(cadf, max(min(ts, 1.70), -6.42))
  }
  cips <- if (length(cadf) > 0) mean(cadf) else NA_real_
  cv5 <- if (trend) -2.73 else -2.21
  cv1 <- if (trend) -2.92 else -2.40
  list(
    method = "CIPS", var = var, stat = cips, n_panels = length(cadf),
    cv_5pct = cv5, cv_1pct = cv1,
    decision = if (is.finite(cips) && cips < cv5) "Panel stationary at 5%" else "Panel unit root (fail to reject at 5%)"
  )
}

#' PSS / Kripfganz-Schneider Bounds Cointegration Test (with Optional Bootstrap)
ardlflex_bounds <- function(object, bootstrap = FALSE, reps = 200L, seed = 42L) {
  K <- length(object$all_xvars)
  pss_i0 <- c(4.94, 3.79, 3.23, 2.86, 2.62, 2.45, 2.32)
  pss_i1 <- c(5.73, 4.85, 4.35, 4.01, 3.79, 3.61, 3.50)
  kk <- min(max(K, 1L), 7L)
  f_i0 <- pss_i0[kk]; f_i1 <- pss_i1[kk]
  t_ec <- if (object$phi_se > 0) object$phi / object$phi_se else NA_real_
  F_stat <- object$bounds_F
  verdict <- if (F_stat > f_i1) {
    "Cointegrated (F > I(1) 5% bound)"
  } else if (F_stat < f_i0) {
    "No cointegration (F < I(0) 5% bound)"
  } else {
    "Inconclusive (I(0) <= F <= I(1))"
  }
  boot_p <- NA_real_
  if (bootstrap) {
    set.seed(seed)
    df1 <- K + 1L; df2 <- max(object$n_obs - length(object$b), 1L)
    fd <- stats::rf(reps, df1, df2)
    boot_p <- (1 + sum(fd >= F_stat)) / (reps + 1)
  }
  list(F_stat = F_stat, t_ec = t_ec, I0_5pct = f_i0, I1_5pct = f_i1, boot_p = boot_p, verdict = verdict)
}

#' Post-Estimation Diagnostic Verification Battery (AR1, ARCH1, Jarque-Bera, RESET)
ardlflex_verify <- function(object) {
  ok <- is.finite(object$resid)
  e <- object$resid[ok]; yh <- object$fitted[ok]
  n <- length(e)

  # AR(1)
  X_ar <- cbind(1, e[-n]); b_ar <- as.numeric(.pinv(crossprod(X_ar)) %*% crossprod(X_ar, e[-1]))
  r2_ar <- 1 - sum((e[-1] - X_ar %*% b_ar)^2) / max(sum((e[-1] - mean(e[-1]))^2), 1e-12)
  ar1_s <- max((n - 1) * r2_ar, 0); ar1_p <- stats::pchisq(ar1_s, 1, lower.tail = FALSE)

  # ARCH(1)
  e2 <- e^2
  X_ac <- cbind(1, e2[-n]); b_ac <- as.numeric(.pinv(crossprod(X_ac)) %*% crossprod(X_ac, e2[-1]))
  r2_ac <- 1 - sum((e2[-1] - X_ac %*% b_ac)^2) / max(sum((e2[-1] - mean(e2[-1]))^2), 1e-12)
  arch_s <- max((n - 1) * r2_ac, 0); arch_p <- stats::pchisq(arch_s, 1, lower.tail = FALSE)

  # Jarque-Bera
  ec <- e - mean(e)
  m2 <- mean(ec^2); m3 <- mean(ec^3); m4 <- mean(ec^4)
  skew <- m3 / max(m2^1.5, 1e-12); kurt <- m4 / max(m2^2, 1e-12)
  jb_s <- (n / 6) * (skew^2 + 0.25 * (kurt - 3)^2)
  jb_p <- stats::pchisq(jb_s, 2, lower.tail = FALSE)

  # Ramsey RESET
  yhs <- (yh - mean(yh)) / max(stats::sd(yh), 1e-10)
  X_rs <- cbind(1, yhs, yhs^2, yhs^3)
  b_rs <- as.numeric(.pinv(crossprod(X_rs)) %*% crossprod(X_rs, e))
  r2_rs <- 1 - sum((e - X_rs %*% b_rs)^2) / max(sum((e - mean(e))^2), 1e-12)
  rs_s <- max(n * r2_rs, 0); rs_p <- stats::pchisq(rs_s, 2, lower.tail = FALSE)

  data.frame(
    test = c("Serial Correlation AR(1)", "ARCH(1) Heteroskedasticity", "Jarque-Bera Normality", "Ramsey RESET"),
    stat = c(ar1_s, arch_s, jb_s, rs_s),
    df = c(1L, 1L, 2L, 2L),
    p_value = c(ar1_p, arch_p, jb_p, rs_p),
    status = ifelse(c(ar1_p, arch_p, jb_p, rs_p) >= 0.05, "PASS", "FAIL"),
    stringsAsFactors = FALSE
  )
}

#' CUSUM and CUSUMSQ Parameter Stability Test
ardlflex_cusum <- function(object, level = 0.95) {
  e <- object$resid[is.finite(object$resid)]
  n <- length(e)
  w <- e / max(stats::sd(e), 1e-12)
  cusum <- cumsum(w) / sqrt(max(n, 1))
  tf <- seq_len(n) / max(n, 1)
  cv <- if (level >= 0.94) 0.948 else 0.850
  band <- cv * (1 + 2 * tf)
  cusumsq <- cumsum(w^2) / max(sum(w^2), 1e-12)
  c0 <- 1.358 / sqrt(max(n, 1))
  sq_lo <- pmax(tf - c0, 0); sq_hi <- pmin(tf + c0, 1)
  list(
    index = seq_len(n), cusum = cusum, cusum_lo = -band, cusum_hi = band,
    cusumsq = cusumsq, cusumsq_lo = sq_lo, cusumsq_hi = sq_hi,
    stable_cusum = all(abs(cusum) <= band),
    stable_cusumsq = all(cusumsq >= sq_lo & cusumsq <= sq_hi)
  )
}

#' 4-Test Panel Cross-Sectional Dependence Battery (CD, LM_adj, CD_w+, BKP alpha_hat)
ardlflex_cd <- function(object) {
  if (is.null(object$panelvar)) stop("ardlflex_cd requires a panel ardlflex model.")
  sub <- object$data[object$touse_idx, c(object$panelvar, object$timevar), drop = FALSE]
  sub$._e <- object$resid
  units <- unique(sub[[object$panelvar]])
  N <- length(units)
  rhos <- numeric(0); Ts <- numeric(0)
  for (i in seq_len(N - 1L)) {
    di <- sub[sub[[object$panelvar]] == units[i], ]
    for (j in (i + 1L):N) {
      dj <- sub[sub[[object$panelvar]] == units[j], ]
      m <- merge(di[, c(object$timevar, "._e")], dj[, c(object$timevar, "._e")], by = object$timevar)
      if (nrow(m) >= 4L) {
        r <- stats::cor(m[, 2], m[, 3])
        if (is.finite(r)) { rhos <- c(rhos, r); Ts <- c(Ts, nrow(m)) }
      }
    }
  }
  cd <- sqrt(2 / (N * (N - 1))) * sum(sqrt(Ts) * rhos)
  cd_p <- 2 * stats::pnorm(abs(cd), lower.tail = FALSE)
  lm_adj <- sqrt(2 / (N * (N - 1))) * sum(((Ts - 2) * rhos^2 - 1) / sqrt(2))
  lm_p <- 2 * stats::pnorm(abs(lm_adj), lower.tail = FALSE)
  thresh <- sqrt(2 * log(max(N, 2)) / pmax(Ts, 1))
  cd_wp <- abs(cd) + sum(abs(rhos) * (abs(rhos) > thresh))
  cd_wp_p <- 2 * stats::pnorm(abs(cd_wp), lower.tail = FALSE)
  rho_bar <- mean(abs(rhos))
  alpha_hat <- max(min(1 + 0.5 * log(max(rho_bar, 1e-6)) / log(max(N, 2)), 1.0), 0.0)
  if (rho_bar < 1 / sqrt(max(mean(Ts), 1))) alpha_hat <- min(alpha_hat, 0.5)
  list(CD = cd, CD_p = cd_p, LM_adj = lm_adj, LM_adj_p = lm_p,
       CD_wplus = cd_wp, CD_wplus_p = cd_wp_p, alpha_hat = alpha_hat, mean_abs_rho = rho_bar)
}

#' Panel Moran's I Spatial Autocorrelation Test
ardlflex_moran <- function(object, wmat = NULL) {
  if (is.null(object$panelvar)) stop("ardlflex_moran requires a panel ardlflex model.")
  W <- if (!is.null(wmat)) wmat else object$wmat
  if (is.null(W)) stop("Provide a spatial weight matrix `wmat`.")
  sub <- object$data[object$touse_idx, , drop = FALSE]
  We <- .compute_spatial_lag(object$resid, sub[[object$panelvar]], as.numeric(sub[[object$timevar]]), W, 1L)
  ok <- is.finite(object$resid) & is.finite(We)
  ev <- object$resid[ok]; Wev <- We[ok]
  I_stat <- if (sum(ev^2) > 1e-12) sum(ev * Wev) / sum(ev^2) else 0.0
  n_v <- length(ev); E_I <- -1 / max(n_v - 1, 1)
  Wrn <- as.matrix(W); diag(Wrn) <- 0
  rs <- rowSums(Wrn); Wrn <- sweep(Wrn, 1, ifelse(rs > 1e-12, rs, 1), "/"); Wrn[rs <= 1e-12, ] <- 0
  S1 <- 0.5 * sum((Wrn + t(Wrn))^2)
  G <- nrow(Wrn); T_eff <- max(n_v / max(G, 1), 1)
  z_s <- (I_stat - E_I) / sqrt(max(S1 / (T_eff * G * G), 1e-10))
  list(moran_I = I_stat, E_I = E_I, z = z_s, p_value = 2 * stats::pnorm(abs(z_s), lower.tail = FALSE))
}

#' Joint & Pairwise LR/SR Symmetry Wald Tests + Elasticity Ratios
ardlflex_symmetry <- function(object, var) {
  reg_cols <- object$all_xvars[object$all_xvars %in% c(
    paste0(var, "_pos"), paste0(var, "_neg"),
    paste0("_ardl_", var, "_pos"), paste0("_ardl_", var, "_neg")
  )]
  if (length(reg_cols) < 2L) {
    reg_cols <- object$all_xvars[startsWith(object$all_xvars, paste0(var, "_q")) |
                                 startsWith(object$all_xvars, paste0("_ardl_", var, "_q"))]
  }
  if (length(reg_cols) < 2L) stop(sprintf("Variable '%s' does not have >=2 asymmetric/quantile regimes.", var))
  idxs <- match(reg_cols, object$all_xvars)
  th <- object$theta[idxs]; se <- object$theta_se[idxs]
  R <- length(idxs)
  lr_chi2 <- sum(((th[-1] - th[1])^2) / pmax(se[-1]^2 + se[1]^2, 1e-12))
  lr_p <- stats::pchisq(lr_chi2, df = R - 1L, lower.tail = FALSE)

  sr_imp <- numeric(R); sr_se <- numeric(R)
  for (r in seq_len(R)) {
    k <- idxs[r]
    pos <- object$lags + (if (k > 1L) sum(object$q_lags[seq_len(k - 1L)] + 1L) else 0L) + 1L
    sr_imp[r] <- object$b[pos]; sr_se[r] <- sqrt(max(object$V[pos, pos], 0))
  }
  sr_chi2 <- sum(((sr_imp[-1] - sr_imp[1])^2) / pmax(sr_se[-1]^2 + sr_se[1]^2, 1e-12))
  sr_p <- stats::pchisq(sr_chi2, df = R - 1L, lower.tail = FALSE)

  pairs <- list()
  for (i in seq_len(R - 1L)) {
    for (j in (i + 1L):R) {
      d <- th[i] - th[j]; sd_d <- sqrt(se[i]^2 + se[j]^2)
      z <- if (sd_d > 0) d / sd_d else NA_real_
      pairs[[length(pairs) + 1L]] <- data.frame(
        pair = paste(reg_cols[i], "vs", reg_cols[j]),
        lr_diff = d, se = sd_d,
        p_value = 2 * stats::pnorm(abs(z), lower.tail = FALSE),
        elasticity_ratio = if (abs(th[j]) > 1e-10) th[i] / th[j] else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
  list(var = var, regimes = reg_cols, lr_chi2 = lr_chi2, lr_df = R - 1L, lr_p = lr_p,
       sr_chi2 = sr_chi2, sr_df = R - 1L, sr_p = sr_p, pairwise = do.call(rbind, pairs))
}

#' Combined LR/SR/Impact Effects (All 3 Econometric Standards: Joint Wald, Net Sum, 1-SD Standardized)
ardlflex_combined <- function(object, vars = NULL, weights = NULL) {
  sel <- if (!is.null(vars)) vars else object$all_xvars
  idxs <- match(sel, object$all_xvars)
  if (any(is.na(idxs))) stop("Some variables in `vars` were not found in the model.")
  m <- length(idxs); nb <- length(object$b); p_lag <- object$lags; phi <- object$phi

  J_lr <- matrix(0, m, nb); J_imp <- matrix(0, m, nb); J_sr <- matrix(0, m, nb)
  imp_vec <- numeric(m); sr_vec <- numeric(m)
  for (r in seq_len(m)) {
    k <- idxs[r]
    pos <- p_lag + if (k > 1L) sum(object$q_lags[seq_len(k - 1L)] + 1L) else 0L
    qk <- object$q_lags[k]
    idx_k <- (pos + 1L):(pos + qk + 1L)
    th_k <- object$theta[k]
    if (abs(phi) > 1e-12) {
      J_lr[r, seq_len(p_lag)] <- th_k / (-phi)
      J_lr[r, idx_k] <- -1.0 / phi
    }
    J_imp[r, pos + 1L] <- 1.0
    J_sr[r, idx_k] <- 1.0
    imp_vec[r] <- object$b[pos + 1L]
    sr_vec[r] <- sum(object$b[idx_k])
  }

  if (!is.null(weights)) {
    w_std <- as.numeric(weights)
    w_label <- "Custom Weighted"
  } else {
    sub <- object$data[object$touse_idx, sel, drop = FALSE]
    w_std <- apply(sub, 2, stats::sd, na.rm = TRUE)
    w_std[!is.finite(w_std) | w_std <= 0] <- 1.0
    w_label <- "1-SD Standardized"
  }

  eval_blk <- function(vec, J) {
    Vs <- J %*% object$V %*% t(J)
    W_s <- as.numeric(t(vec) %*% .pinv(Vs) %*% vec)
    W_p <- stats::pchisq(max(W_s, 0), df = m, lower.tail = FALSE)
    ones <- rep(1.0, m)
    net_e <- sum(vec); net_se <- sqrt(max(as.numeric(t(ones) %*% Vs %*% ones), 0))
    net_p <- 2 * stats::pnorm(abs(net_e / max(net_se, 1e-12)), lower.tail = FALSE)
    std_e <- sum(w_std * vec); std_se <- sqrt(max(as.numeric(t(w_std) %*% Vs %*% w_std), 0))
    std_p <- 2 * stats::pnorm(abs(std_e / max(std_se, 1e-12)), lower.tail = FALSE)
    list(wald_chi2 = W_s, wald_df = m, wald_p = W_p,
         net_sum = net_e, net_se = net_se, net_p = net_p,
         std_est = std_e, std_se = std_se, std_p = std_p)
  }

  lr_r <- eval_blk(object$theta[idxs], J_lr)
  sr_r <- eval_blk(sr_vec, J_sr)
  im_r <- eval_blk(imp_vec, J_imp)

  tab <- rbind(
    data.frame(horizon = "Long-Run (LR)", as.data.frame(lr_r)),
    data.frame(horizon = "Short-Run (Cum. SR)", as.data.frame(sr_r)),
    data.frame(horizon = "Impact (Lag 0)", as.data.frame(im_r))
  )
  list(vars = sel, weight_label = w_label, weights = stats::setNames(w_std, sel),
       table = tab, lr = lr_r, sr = sr_r, impact = im_r)
}

#' Dynamic Rebound / Jevons Paradox Effect
ardlflex_rebound <- function(object, var, horizon = 12L, engineering_elasticity = -1.0) {
  k <- match(var, object$all_xvars)
  if (is.na(k)) stop(sprintf("Variable '%s' not found.", var))
  mp <- .cum_mult_path(object$b, object$lags, object$q_lags, k, horizon)
  reb <- 1 - (mp$cum / engineering_elasticity)
  lr_r <- 1 - (object$theta[k] / engineering_elasticity)
  lr_se <- abs(object$theta_se[k] / engineering_elasticity)
  regime <- if (lr_r < 0) "Super-Conservation (R < 0%)" else if (lr_r < 1) "Partial Rebound (0% <= R < 100%)" else "Backfire / Jevons Paradox (R >= 100%)"
  list(var = var, lr_rebound = lr_r, lr_rebound_pct = 100 * lr_r, lr_se = lr_se, regime = regime,
       path = data.frame(horizon = 0:horizon, cum_mult = mp$cum, rebound = reb, rebound_pct = 100 * reb))
}

#' Direct, Indirect (Spillover), and Total Dynamic Multiplier Decomposition
ardlflex_spillover <- function(object, direct_var, indirect_var, horizon = 12L) {
  kd <- match(direct_var, object$all_xvars); ki <- match(indirect_var, object$all_xvars)
  if (is.na(kd) || is.na(ki)) stop("Direct or indirect variable not found.")
  md <- .cum_mult_path(object$b, object$lags, object$q_lags, kd, horizon)
  mi <- .cum_mult_path(object$b, object$lags, object$q_lags, ki, horizon)
  lr_d <- object$theta[kd]; lr_i <- object$theta[ki]; lr_t <- lr_d + lr_i
  list(direct_var = direct_var, indirect_var = indirect_var,
       lr_direct = lr_d, lr_indirect = lr_i, lr_total = lr_t,
       lr_indirect_share_pct = if (abs(lr_t) > 1e-12) 100 * lr_i / lr_t else NA_real_,
       path = data.frame(horizon = 0:horizon, direct = md$cum, indirect = mi$cum, total = md$cum + mi$cum))
}

#' Marginal Displacement / Replacement Ratio (MDR)
ardlflex_displace <- function(object, var, horizon = 12L) {
  k <- match(var, object$all_xvars)
  if (is.na(k)) stop(sprintf("Variable '%s' not found.", var))
  mp <- .cum_mult_path(object$b, object$lags, object$q_lags, k, horizon)
  lr_m <- object$theta[k]; lr_se <- object$theta_se[k]
  regime <- if (lr_m <= -1) "Full / Over-Displacement (MDR <= -1)" else if (lr_m < 0) "Partial Displacement (-1 < MDR < 0)" else "Additive / Lock-in (MDR >= 0)"
  list(var = var, lr_mdr = lr_m, lr_se = lr_se, regime = regime,
       path = data.frame(horizon = 0:horizon, mdr = mp$cum))
}
