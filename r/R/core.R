# Core estimation engine for ardlflex (R)
# Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
# Email: asumadusarkodiesamuel@yahoo.com

.pinv <- function(A, tol = 1e-10) {
  A <- as.matrix(A)
  if (nrow(A) == 0 || ncol(A) == 0) return(A)
  sv <- svd(A)
  d <- sv$d
  d_inv <- ifelse(d > max(tol * max(d, 1e-12), 1e-14), 1 / d, 0)
  sv$v %*% (d_inv * t(sv$u))
}

.soft_thresh <- function(z, g) {
  if (z > g) return(z - g)
  if (z < -g) return(z + g)
  0.0
}

.enet_cd <- function(y, X, pen_w, lam, alpha = 0.5, maxiter = 800, tol = 1e-8) {
  n <- nrow(X); p <- ncol(X)
  if (lam <= 0) return(as.numeric(.pinv(crossprod(X)) %*% crossprod(X, y)))

  xmean <- colMeans(X)
  xsd <- apply(X, 2, stats::sd)
  xsd[is.na(xsd)] <- 0
  is_const <- xsd < 1e-12
  xsd_safe <- ifelse(is_const, 1.0, xsd)

  ymean <- if (any(is_const)) mean(y) else 0.0
  yc <- y - ymean
  Xs <- sweep(sweep(X, 2, xmean, "-"), 2, xsd_safe, "/")
  if (any(is_const)) Xs[, is_const] <- 0.0

  gram <- crossprod(Xs) / n
  rhs <- as.numeric(crossprod(Xs, yc)) / n
  beta_s <- as.numeric(.pinv(gram + diag(lam * (1 - alpha + 1e-6) * pen_w, p)) %*% rhs)
  beta_s[is_const] <- 0.0
  resid <- yc - as.numeric(Xs %*% beta_s)
  col_ss <- colSums(Xs^2) / n

  for (it in seq_len(maxiter)) {
    max_diff <- 0.0
    for (j in seq_len(p)) {
      if (is_const[j]) next
      b_old <- beta_s[j]
      z <- sum(Xs[, j] * resid) / n + b_old * col_ss[j]
      pen_l1 <- lam * alpha * pen_w[j]
      pen_l2 <- lam * (1 - alpha) * pen_w[j]
      denom <- col_ss[j] + pen_l2
      b_new <- if (denom <= 1e-14) 0.0 else .soft_thresh(z, pen_l1) / denom
      if (b_new != b_old) {
        resid <- resid - Xs[, j] * (b_new - b_old)
        beta_s[j] <- b_new
        max_diff <- max(max_diff, abs(b_new - b_old))
      }
    }
    if (max_diff < tol) break
  }

  beta <- numeric(p)
  beta[!is_const] <- beta_s[!is_const] / xsd_safe[!is_const]
  if (any(is_const)) beta[is_const] <- ymean - sum(xmean * beta)
  beta
}

.select_lambda_ebic <- function(y, X, pen_w, alpha = 0.5) {
  n <- nrow(X); p <- ncol(X)
  lam_max <- max(abs(crossprod(X, y))) / (n * max(alpha, 0.05))
  if (!is.finite(lam_max) || lam_max <= 0) return(0.0)
  scale <- min(lam_max * 0.25, 2.0)
  grid <- c(0.0, 0.001, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0) * scale
  best_lam <- 0.0; best_ebic <- Inf
  for (lam in grid) {
    b <- .enet_cd(y, X, pen_w, lam, alpha, maxiter = 400, tol = 1e-7)
    e <- y - as.numeric(X %*% b)
    rss <- max(sum(e^2), 1e-12)
    df <- sum(abs(b) > 1e-7)
    ebic <- n * log(rss / n) + df * log(n) + 0.5 * df * log(max(p, 1))
    if (ebic < best_ebic) {
      best_ebic <- ebic; best_lam <- lam
    }
  }
  best_lam
}

.vcov_ardl <- function(X, resid, cluster_id, pen_w, lam, alpha, vce = "ols", hac_lags = 0) {
  n <- nrow(X); k <- ncol(X)
  df_r <- max(n - k, 1)
  XtX <- crossprod(X)
  if (lam > 0) XtX <- XtX + diag((n * lam * (1 - alpha) + 1e-6) * pen_w, k)
  bread <- .pinv(XtX)

  if (vce %in% c("ols", "conventional")) {
    return((sum(resid^2) / df_r) * bread)
  }
  if (vce == "robust") {
    meat <- crossprod(X * resid)
    return((n / df_r) * (bread %*% meat %*% bread))
  }
  if (vce == "hac") {
    L <- if (hac_lags > 0) hac_lags else floor(4 * (n / 100)^(2 / 9))
    uX <- X * resid
    meat <- crossprod(uX)
    if (L >= 1 && n > 1) {
      for (l in seq_len(min(L, n - 1))) {
        wl <- 1 - l / (L + 1)
        Sl <- crossprod(uX[(l + 1):n, , drop = FALSE], uX[1:(n - l), , drop = FALSE])
        meat <- meat + wl * (Sl + t(Sl))
      }
    }
    return((n / df_r) * (bread %*% meat %*% bread))
  }
  if (vce == "cluster") {
    uniq <- unique(cluster_id)
    G <- length(uniq)
    meat <- matrix(0, k, k)
    for (g in uniq) {
      m <- cluster_id == g
      ug <- as.numeric(crossprod(X[m, , drop = FALSE], resid[m]))
      meat <- meat + tcrossprod(ug)
    }
    mult <- if (G > 1) (G / (G - 1)) * ((n - 1) / df_r) else (n / df_r)
    return(mult * (bread %*% meat %*% bread))
  }
  (sum(resid^2) / df_r) * bread
}

.compute_spatial_lag <- function(z, panel_id, time_val, W_in, power_k = 1) {
  uniq_g <- sort(unique(panel_id))
  G <- length(uniq_g)
  W <- as.matrix(W_in)
  if (nrow(W) != G || ncol(W) != G) {
    stop(sprintf("Spatial weight matrix W (%dx%d) must match %d panel units.", nrow(W), ncol(W), G))
  }
  diag(W) <- 0
  rs <- rowSums(W)
  W <- sweep(W, 1, ifelse(rs > 1e-12, rs, 1), "/")
  W[rs <= 1e-12, ] <- 0
  Wp <- W
  if (power_k >= 2) {
    for (pw in 2:power_k) {
      Wp <- Wp %*% W
      diag(Wp) <- 0
      rs <- rowSums(Wp)
      Wp <- sweep(Wp, 1, ifelse(rs > 1e-12, rs, 1), "/")
      Wp[rs <= 1e-12, ] <- 0
    }
  }
  g_pos <- match(panel_id, uniq_g)
  out <- rep(NA_real_, length(z))
  for (tv in unique(time_val)) {
    idx <- which(time_val == tv & is.finite(z))
    if (length(idx) < 2) next
    W_sub <- Wp[g_pos[idx], g_pos[idx], drop = FALSE]
    rs_sub <- rowSums(W_sub)
    zt <- z[idx]
    val <- as.numeric(W_sub %*% zt)
    out[idx] <- ifelse(rs_sub > 1e-12, val / rs_sub, 0.0)
  }
  out
}

.cum_mult_path <- function(b, p_lag, q_lags, k_idx, H = 12) {
  lam <- b[seq_len(p_lag)]
  pos <- p_lag + if (k_idx > 1) sum(q_lags[seq_len(k_idx - 1)] + 1) else 0
  qk <- q_lags[k_idx]
  delta <- b[(pos + 1):(pos + qk + 1)]
  imp <- numeric(H + 1)
  cum <- numeric(H + 1)
  for (h in 0:H) {
    val <- if (h <= qk) delta[h + 1] else 0.0
    if (h >= 1) {
      for (j in seq_len(min(p_lag, h))) {
        val <- val + lam[j] * imp[h - j + 1]
      }
    }
    imp[h + 1] <- val
    cum[h + 1] <- if (h == 0) val else cum[h] + val
  }
  list(imp = imp, cum = cum)
}

.ecm_lr_sr <- function(b, V, p_lag, q_lags, depvar, all_xvars) {
  lam <- b[seq_len(p_lag)]
  phi <- sum(lam) - 1.0
  phi_se <- sqrt(max(sum(V[seq_len(p_lag), seq_len(p_lag), drop = FALSE]), 0))
  halflife <- if (phi < 0 && phi > -1) -log(2) / log(1 + phi) else NA_real_

  # Spectral radius of AR companion matrix
  if (p_lag == 1) {
    spec_rad <- abs(lam[1])
  } else {
    comp <- matrix(0, p_lag, p_lag)
    comp[1, ] <- lam
    comp[2:p_lag, 1:(p_lag - 1)] <- diag(p_lag - 1)
    spec_rad <- max(Mod(eigen(comp, only.values = TRUE)$values))
  }

  K <- length(all_xvars)
  theta <- numeric(K)
  theta_se <- numeric(K)
  nb <- length(b)
  for (k in seq_len(K)) {
    pos <- p_lag + if (k > 1) sum(q_lags[seq_len(k - 1)] + 1) else 0
    qk <- q_lags[k]
    idx_k <- (pos + 1):(pos + qk + 1)
    sum_dk <- sum(b[idx_k])
    th <- if (abs(phi) > 1e-12) -sum_dk / phi else 0.0
    theta[k] <- th
    grad <- numeric(nb)
    if (abs(phi) > 1e-12) {
      grad[seq_len(p_lag)] <- th / (-phi)
      grad[idx_k] <- -1.0 / phi
    }
    theta_se[k] <- sqrt(max(as.numeric(t(grad) %*% V %*% grad), 0))
  }

  # Bounds Wald F on levels: H0: phi = 0 and sum(delta_k) = 0
  R_mat <- matrix(0, K + 1, nb)
  R_mat[1, seq_len(p_lag)] <- 1.0
  r_vec <- numeric(K + 1)
  r_vec[1] <- 1.0
  for (k in seq_len(K)) {
    pos <- p_lag + if (k > 1) sum(q_lags[seq_len(k - 1)] + 1) else 0
    qk <- q_lags[k]
    R_mat[k + 1, (pos + 1):(pos + qk + 1)] <- 1.0
  }
  diff_v <- as.numeric(R_mat %*% b) - r_vec
  V_R <- R_mat %*% V %*% t(R_mat)
  bounds_F <- as.numeric(t(diff_v) %*% .pinv(V_R) %*% diff_v) / max(K + 1, 1)

  # Exact ECM short-run terms: LD.y (p>=2), D.x, LD.x (q>=2)
  sr <- numeric(0); sr_se <- numeric(0); sr_names <- character(0)
  if (p_lag >= 2) {
    for (j in 1:(p_lag - 1)) {
      g <- numeric(nb)
      g[(j + 1):p_lag] <- -1.0
      sr <- c(sr, as.numeric(sum(g * b)))
      sr_se <- c(sr_se, sqrt(max(as.numeric(t(g) %*% V %*% g), 0)))
      sr_names <- c(sr_names, sprintf("L%dD.%s", j, depvar))
    }
  }
  for (k in seq_len(K)) {
    pos <- p_lag + if (k > 1) sum(q_lags[seq_len(k - 1)] + 1) else 0
    qk <- q_lags[k]
    # D.x (impact delta_{k,0})
    g0 <- numeric(nb); g0[pos + 1] <- 1.0
    sr <- c(sr, b[pos + 1])
    sr_se <- c(sr_se, sqrt(max(V[pos + 1, pos + 1], 0)))
    sr_names <- c(sr_names, paste0("D.", all_xvars[k]))
    if (qk >= 2) {
      for (l in 1:(qk - 1)) {
        gl <- numeric(nb)
        gl[(pos + l + 2):(pos + qk + 1)] <- -1.0
        sr <- c(sr, as.numeric(sum(gl * b)))
        sr_se <- c(sr_se, sqrt(max(as.numeric(t(gl) %*% V %*% gl), 0)))
        sr_names <- c(sr_names, sprintf("L%dD.%s", l, all_xvars[k]))
      }
    }
  }

  list(
    phi = phi, phi_se = phi_se, halflife = halflife, spec_rad = spec_rad,
    theta = theta, theta_se = theta_se, bounds_F = bounds_F,
    sr = sr, sr_se = sr_se, sr_names = sr_names
  )
}

.build_design <- function(df, depvar, all_xvars, timevar, panelvar, p_lag, q_lags,
                          breaks = numeric(0), breakslope = FALSE, gapmode = "skip",
                          add_const = TRUE, pen_all = FALSE, tdelta = 1.0) {
  y_raw <- as.numeric(df[[depvar]])
  K <- length(all_xvars)
  X_raw <- if (K > 0) as.matrix(df[, all_xvars, drop = FALSE]) else matrix(0, nrow(df), 0)
  storage.mode(X_raw) <- "double"
  t_raw <- as.numeric(df[[timevar]])
  id_raw <- if (!is.null(panelvar)) df[[panelvar]] else rep(1, nrow(df))
  N <- length(y_raw)

  if (gapmode == "interpolate" && N >= 3) {
    for (i in 2:(N - 1)) {
      if (id_raw[i] == id_raw[i - 1] && id_raw[i] == id_raw[i + 1]) {
        dt <- t_raw[i + 1] - t_raw[i - 1]
        if (dt > 0) {
          w <- (t_raw[i] - t_raw[i - 1]) / dt
          if (is.na(y_raw[i]) && !is.na(y_raw[i - 1]) && !is.na(y_raw[i + 1])) {
            y_raw[i] <- (1 - w) * y_raw[i - 1] + w * y_raw[i + 1]
          }
          for (k in seq_len(K)) {
            if (is.na(X_raw[i, k]) && !is.na(X_raw[i - 1, k]) && !is.na(X_raw[i + 1, k])) {
              X_raw[i, k] <- (1 - w) * X_raw[i - 1, k] + w * X_raw[i + 1, k]
            }
          }
        }
      }
    }
  }

  spell_id <- integer(N)
  postgap <- numeric(N)
  gap_count <- 0L
  cur_sp <- 1L
  spell_id[1] <- 1L
  if (N >= 2) {
    for (i in 2:N) {
      if (id_raw[i] != id_raw[i - 1]) {
        cur_sp <- cur_sp + 1L
      } else if (abs((t_raw[i] - t_raw[i - 1]) - tdelta) > 1e-8) {
        gap_count <- gap_count + 1L
        cur_sp <- cur_sp + 1L
        postgap[i] <- 1.0
      }
      spell_id[i] <- cur_sp
    }
  }

  cnames <- character(0); pen_w <- numeric(0)
  for (j in seq_len(p_lag)) {
    cnames <- c(cnames, sprintf("L%d.%s", j, depvar))
    pen_w <- c(pen_w, if (pen_all || j >= 2) 1.0 + 0.25 * (j - 1) else 0.0)
  }
  for (k in seq_len(K)) {
    for (l in 0:q_lags[k]) {
      cnames <- c(cnames, if (l == 0) all_xvars[k] else sprintf("L%d.%s", l, all_xvars[k]))
      if (l == 0) {
        pen_w <- c(pen_w, if (pen_all) 1.0 else 0.0)
      } else {
        pen_w <- c(pen_w, if (pen_all || l >= 2) 1.0 + 0.25 * (l - 1) else 0.0)
      }
    }
  }
  for (bi in seq_along(breaks)) {
    cnames <- c(cnames, sprintf("brk_%d", bi))
    pen_w <- c(pen_w, 0.0)
  }
  if (breakslope && length(breaks) > 0 && K > 0) {
    for (bi in seq_along(breaks)) {
      for (xv in all_xvars) {
        cnames <- c(cnames, sprintf("brk%d_%s", bi, xv))
        pen_w <- c(pen_w, if (pen_all) 0.5 else 0.0)
      }
    }
  }
  if (gapmode == "regime" && gap_count > 0L) {
    cnames <- c(cnames, "gap_reset")
    pen_w <- c(pen_w, 0.0)
  }
  if (add_const) {
    cnames <- c(cnames, "_cons")
    pen_w <- c(pen_w, 0.0)
  }

  max_lag <- max(c(p_lag, if (K > 0) max(q_lags) else 0L))
  keep_idx <- integer(0)
  rows_X <- list()
  for (i in seq.int(max_lag + 1L, N)) {
    if (is.na(y_raw[i])) next
    ok <- TRUE
    for (j in seq_len(p_lag)) {
      if (spell_id[i - j] != spell_id[i] || is.na(y_raw[i - j])) {
        ok <- FALSE; break
      }
    }
    if (!ok) next
    if (K > 0) {
      for (k in seq_len(K)) {
        for (l in 0:q_lags[k]) {
          if (spell_id[i - l] != spell_id[i] || is.na(X_raw[i - l, k])) {
            ok <- FALSE; break
          }
        }
        if (!ok) break
      }
    }
    if (!ok) next
    row <- numeric(0)
    for (j in seq_len(p_lag)) row <- c(row, y_raw[i - j])
    if (K > 0) {
      for (k in seq_len(K)) {
        for (l in 0:q_lags[k]) row <- c(row, X_raw[i - l, k])
      }
    }
    for (bt in breaks) row <- c(row, if (t_raw[i] >= bt) 1.0 else 0.0)
    if (breakslope && length(breaks) > 0 && K > 0) {
      for (bt in breaks) {
        ind <- if (t_raw[i] >= bt) 1.0 else 0.0
        row <- c(row, ind * X_raw[i, ])
      }
    }
    if (gapmode == "regime" && gap_count > 0L) row <- c(row, postgap[i])
    if (add_const) row <- c(row, 1.0)
    keep_idx <- c(keep_idx, i)
    rows_X[[length(rows_X) + 1L]] <- row
  }

  if (length(keep_idx) == 0) stop("No valid observations after gap-safe lag construction.")
  Xm <- do.call(rbind, rows_X)
  colnames(Xm) <- cnames
  list(
    y = y_raw[keep_idx], X = Xm, idx = keep_idx,
    id = id_raw[keep_idx], t = t_raw[keep_idx],
    cnames = cnames, pen_w = pen_w, n_gaps = gap_count
  )
}

#' Fit a Flexible Unified Time-Series, Panel, Nonlinear, IV, or Spatial ARDL Model
#'
#' @param data Data frame containing time-series or panel data.
#' @param depvar Character name of dependent variable.
#' @param indepvars Character vector of independent variable names.
#' @param timevar Character name of time variable.
#' @param panelvar Optional character name of panel group variable.
#' @param lags Integer AR lag order p (default 1).
#' @param alags Integer or integer vector of distributed lag orders q_k (default 1).
#' @param model_type One of "ts", "dfe", "pmg", "csardl".
#' @param penalize Elastic-Net penalty lambda (default 0).
#' @param alpha Elastic-Net mixing parameter in [0, 1] (default 0.5).
#' @param autopen Logical; select lambda automatically via EBIC.
#' @param pen_all Logical; penalize contemporaneous and lag-1 terms too.
#' @param breaks Numeric vector of break times or "auto" for Sup-Wald scan.
#' @param breakslope Logical; include slope-break interactions.
#' @param gapmode One of "skip", "regime", "interpolate".
#' @param vce One of "ols", "robust", "hac", "cluster".
#' @param hac_lags Integer Newey-West truncation lag (0 = automatic).
#' @param asymmetric Character vector of variables for 2-regime NARDL (+/-).
#' @param qdecomp Character vector of variables for multi-threshold quantile decomposition.
#' @param nq Number of quantile regimes for qdecomp (default 4).
#' @param qcuts Optional numeric cutpoints for qdecomp.
#' @param lagselect Optional "aic" or "bic" for automatic per-regressor lag selection.
#' @param maxlags Maximum lag order for lagselect (default 3).
#' @param endog Optional character vector of endogenous regressors (Panel IV).
#' @param iv Optional character vector of external instruments (Panel IV).
#' @param ivlags Optional integer vector of internal lags as instruments.
#' @param ivmethod "2sls" or "lasso" (Post-Lasso IV).
#' @param wmat Optional NxN spatial weight matrix (Panel Spatial ARDL).
#' @param spatial Optional "slx", "sar", or "sdm".
#' @param quantile Optional quantile tau in (0, 1) for Quantile ARDL.
#' @param tvp Logical; Kernel Time-Varying Parameter ARDL.
#' @param bw Kernel bandwidth for TVP-ARDL (0 = automatic).
#' @param aicavg Logical; AICc Model Averaging over ARDL lag specifications.
#' @param tdelta Time step size (default 1).
#' @return An S3 object of class "ardlflex".
ardlflex <- function(
  data, depvar, indepvars, timevar, panelvar = NULL,
  lags = 1L, alags = 1L, model_type = NULL,
  penalize = 0.0, alpha = 0.5, autopen = FALSE, pen_all = FALSE,
  breaks = NULL, breakslope = FALSE, gapmode = "skip",
  vce = NULL, hac_lags = 0L,
  asymmetric = NULL, qdecomp = NULL, nq = 4L, qcuts = NULL,
  lagselect = NULL, maxlags = 3L,
  endog = NULL, iv = NULL, ivlags = NULL, ivmethod = "2sls",
  wmat = NULL, spatial = NULL,
  quantile = NULL, tvp = FALSE, bw = 0.0, aicavg = FALSE,
  tdelta = 1.0
) {
  df <- as.data.frame(data)
  if (!is.null(panelvar)) {
    df <- df[order(df[[panelvar]], df[[timevar]]), , drop = FALSE]
  } else {
    df <- df[order(df[[timevar]]), , drop = FALSE]
  }
  rownames(df) <- NULL

  mtype <- tolower(if (!is.null(model_type)) model_type else if (!is.null(panelvar)) "dfe" else "ts")
  vce_use <- tolower(if (!is.null(vce)) vce else if (!is.null(panelvar)) "cluster" else "ols")
  sp_mode <- if (!is.null(spatial)) tolower(spatial) else if (!is.null(wmat)) "sdm" else NULL

  # Nonlinear / Quantile partial-sum decomposition
  all_x <- character(0)
  id_vec <- if (!is.null(panelvar)) df[[panelvar]] else rep(1, nrow(df))
  for (xv in indepvars) {
    if (!is.null(asymmetric) && xv %in% asymmetric) {
      xval <- as.numeric(df[[xv]])
      pos_s <- numeric(nrow(df)); neg_s <- numeric(nrow(df))
      for (g in unique(id_vec)) {
        idx <- which(id_vec == g)
        dx <- c(0, diff(xval[idx]))
        dx[is.na(dx)] <- 0
        pos_s[idx] <- cumsum(pmax(dx, 0))
        neg_s[idx] <- cumsum(pmin(dx, 0))
      }
      nm_p <- paste0("_ardl_", xv, "_pos")
      nm_n <- paste0("_ardl_", xv, "_neg")
      df[[nm_p]] <- pos_s; df[[nm_n]] <- neg_s
      all_x <- c(all_x, nm_p, nm_n)
    } else if (!is.null(qdecomp) && xv %in% qdecomp) {
      xval <- as.numeric(df[[xv]])
      dx_all <- numeric(nrow(df))
      for (g in unique(id_vec)) {
        idx <- which(id_vec == g)
        dx <- c(0, diff(xval[idx]))
        dx[is.na(dx)] <- 0
        dx_all[idx] <- dx
      }
      cuts <- if (!is.null(qcuts)) sort(unique(qcuts)) else {
        stats::quantile(dx_all[dx_all != 0], probs = seq(1 / nq, (nq - 1) / nq, length.out = nq - 1), na.rm = TRUE)
      }
      R <- length(cuts) + 1L
      for (r in seq_len(R)) {
        lo <- if (r == 1L) -Inf else cuts[r - 1L]
        hi <- if (r == R) Inf else cuts[r]
        reg_s <- numeric(nrow(df))
        for (g in unique(id_vec)) {
          idx <- which(id_vec == g)
          dx <- dx_all[idx]
          in_r <- if (r == R) (dx >= lo & dx <= hi) else (dx >= lo & dx < hi)
          reg_s[idx] <- cumsum(ifelse(in_r, dx, 0))
        }
        nm_r <- sprintf("_ardl_%s_q%d", xv, r)
        df[[nm_r]] <- reg_s
        all_x <- c(all_x, nm_r)
      }
    } else {
      all_x <- c(all_x, xv)
    }
  }

  # Spatial lags (SLX / SAR / SDM)
  wy_col <- NULL
  if (!is.null(sp_mode)) {
    if (is.null(panelvar) || is.null(wmat)) stop("Spatial mode requires panelvar and wmat.")
    if (sp_mode %in% c("slx", "sdm")) {
      orig_x <- all_x
      for (xv in orig_x) {
        wnm <- paste0("_ardl_wx_", xv)
        df[[wnm]] <- .compute_spatial_lag(as.numeric(df[[xv]]), df[[panelvar]], as.numeric(df[[timevar]]), wmat, 1L)
        all_x <- c(all_x, wnm)
      }
    }
    if (sp_mode %in% c("sar", "sdm")) {
      wy_col <- paste0("_ardl_wy_", depvar)
      df[[wy_col]] <- .compute_spatial_lag(as.numeric(df[[depvar]]), df[[panelvar]], as.numeric(df[[timevar]]), wmat, 1L)
    }
  }

  K <- length(all_x)
  q_lags <- if (length(alags) == 1L) rep(as.integer(alags), K) else as.integer(alags)
  if (length(q_lags) != K) q_lags <- rep(q_lags[1], K)
  p_lag <- as.integer(lags)

  # Automatic per-regressor AIC/BIC lag selection
  if (!is.null(lagselect)) {
    crit <- tolower(lagselect)
    for (k in seq_len(K)) {
      best_q <- q_lags[k]; best_ic <- Inf
      for (q_try in 0:maxlags) {
        q_vec <- q_lags; q_vec[k] <- q_try
        ds_try <- .build_design(df, depvar, all_x, timevar, panelvar, p_lag, q_vec,
                                numeric(0), FALSE, gapmode, is.null(panelvar), pen_all, tdelta)
        bt <- as.numeric(.pinv(crossprod(ds_try$X)) %*% crossprod(ds_try$X, ds_try$y))
        et <- ds_try$y - as.numeric(ds_try$X %*% bt)
        nt <- length(et); kt <- ncol(ds_try$X)
        ic <- nt * log(max(sum(et^2) / nt, 1e-12)) + kt * (if (crit == "bic") log(nt) else 2.0)
        if (ic < best_ic) { best_ic <- ic; best_q <- q_try }
      }
      q_lags[k] <- best_q
    }
  }

  # Structural breaks (explicit or automatic Sup-Wald scan)
  brk_vec <- numeric(0)
  supwald_F <- NA_real_
  if (is.character(breaks) && length(breaks) == 1 && tolower(breaks) == "auto") {
    ds0 <- .build_design(df, depvar, all_x, timevar, panelvar, p_lag, q_lags,
                         numeric(0), FALSE, gapmode, is.null(panelvar), pen_all, tdelta)
    b0 <- as.numeric(.pinv(crossprod(ds0$X)) %*% crossprod(ds0$X, ds0$y))
    rss0 <- sum((ds0$y - as.numeric(ds0$X %*% b0))^2)
    ut <- sort(unique(ds0$t))
    lo_i <- max(floor(0.15 * length(ut)), 2L)
    hi_i <- min(ceiling(0.85 * length(ut)), length(ut) - 1L)
    best_F <- -Inf; best_bt <- ut[lo_i]
    for (ti in lo_i:hi_i) {
      bt_try <- ut[ti]
      ds1 <- .build_design(df, depvar, all_x, timevar, panelvar, p_lag, q_lags,
                           bt_try, breakslope, gapmode, is.null(panelvar), pen_all, tdelta)
      b1 <- as.numeric(.pinv(crossprod(ds1$X)) %*% crossprod(ds1$X, ds1$y))
      rss1 <- max(sum((ds1$y - as.numeric(ds1$X %*% b1))^2), 1e-12)
      df1 <- max(ncol(ds1$X) - ncol(ds0$X), 1L)
      df2 <- max(nrow(ds1$X) - ncol(ds1$X), 1L)
      Fval <- ((rss0 - rss1) / df1) / (rss1 / df2)
      if (is.finite(Fval) && Fval > best_F) {
        best_F <- Fval; best_bt <- bt_try
      }
    }
    brk_vec <- best_bt
    supwald_F <- best_F
  } else if (is.numeric(breaks)) {
    brk_vec <- as.numeric(breaks)
  }

  # Build main design matrix
  add_const <- is.null(panelvar)
  ds <- .build_design(df, depvar, all_x, timevar, panelvar, p_lag, q_lags,
                      brk_vec, breakslope, gapmode, add_const, pen_all, tdelta)
  y <- ds$y; X <- ds$X; cnames <- ds$cnames; pen_w <- ds$pen_w

  # Append W*y for SAR/SDM
  if (!is.null(wy_col)) {
    wy_vals <- as.numeric(df[[wy_col]][ds$idx])
    ok_wy <- is.finite(wy_vals)
    y <- y[ok_wy]; X <- cbind(X[ok_wy, , drop = FALSE], wy_vals[ok_wy])
    colnames(X)[ncol(X)] <- wy_col
    cnames <- c(cnames, wy_col); pen_w <- c(pen_w, 0.0)
    ds$idx <- ds$idx[ok_wy]; ds$id <- ds$id[ok_wy]; ds$t <- ds$t[ok_wy]
  }

  # CS-ARDL: augment with cross-sectional averages of y and X
  if (mtype == "csardl" && !is.null(panelvar)) {
    cs_mat <- matrix(0, length(y), 1 + K)
    t_sub <- ds$t
    for (tv in unique(t_sub)) {
      m <- t_sub == tv
      cs_mat[m, 1] <- mean(y[m], na.rm = TRUE)
      for (k in seq_len(K)) {
        cs_mat[m, 1 + k] <- mean(as.numeric(df[[all_x[k]]][ds$idx[m]]), na.rm = TRUE)
      }
    }
    cs_names <- c(paste0("_cs_", depvar), paste0("_cs_", all_x))
    X <- cbind(X, cs_mat)
    colnames(X) <- c(cnames, cs_names)
    cnames <- c(cnames, cs_names)
    pen_w <- c(pen_w, rep(0.0, ncol(cs_mat)))
  }

  n_obs <- length(y)
  fe_map <- list()
  y_est <- y; X_est <- X
  if (!is.null(panelvar) && mtype %in% c("dfe", "csardl")) {
    # Within (fixed-effects) demeaning
    for (g in unique(ds$id)) {
      m <- ds$id == g
      y_est[m] <- y[m] - mean(y[m])
      X_est[m, ] <- sweep(X[m, , drop = FALSE], 2, colMeans(X[m, , drop = FALSE]), "-")
    }
  }

  # Determine estimation mode: PMG / IV / Spatial-IV / Quantile / TVP / AICc / ENET-OLS
  iv_stats <- list()
  tvp_theta <- NULL
  mma_weights <- NULL
  lam_use <- penalize

  is_iv <- (!is.null(endog) && length(endog) > 0) || (!is.null(wy_col))

  if (mtype == "pmg" && !is.null(panelvar)) {
    # Pooled Mean Group: group-specific ARDL estimates averaged across units (MG/PMG)
    ug <- unique(ds$id)
    B_g <- list()
    for (g in ug) {
      m <- ds$id == g
      if (sum(m) <= ncol(X) + 1) next
      Xg <- cbind(X[m, , drop = FALSE], 1.0)
      bg <- as.numeric(.pinv(crossprod(Xg)) %*% crossprod(Xg, y[m]))
      B_g[[length(B_g) + 1L]] <- bg[seq_len(ncol(X))]
      fe_map[[as.character(g)]] <- bg[ncol(X) + 1L]
    }
    Bm <- do.call(rbind, B_g)
    b <- colMeans(Bm)
    G_eff <- nrow(Bm)
    V <- if (G_eff > 1) stats::cov(Bm) / G_eff else diag(1e-6, ncol(X))
    fitted <- numeric(n_obs)
    for (g in ug) {
      m <- ds$id == g
      fv <- if (!is.null(fe_map[[as.character(g)]])) fe_map[[as.character(g)]] else 0.0
      fitted[m] <- as.numeric(X[m, , drop = FALSE] %*% b) + fv
    }
    resid <- y - fitted
  } else if (is_iv) {
    # Panel 2SLS / Post-Lasso IV (including Kelejian-Prucha spatial IVs for SAR/SDM)
    endog_cols <- character(0)
    if (!is.null(endog)) endog_cols <- c(endog_cols, endog)
    if (!is.null(wy_col)) endog_cols <- c(endog_cols, wy_col)
    endog_idx <- which(cnames %in% endog_cols)
    exog_idx <- setdiff(seq_len(ncol(X_est)), endog_idx)

    Z_extra <- list()
    if (!is.null(iv)) {
      for (ivv in iv) Z_extra[[length(Z_extra) + 1L]] <- as.numeric(df[[ivv]][ds$idx])
    }
    if (!is.null(ivlags)) {
      for (ev in endog_cols) {
        if (ev %in% names(df)) {
          for (lg in ivlags) {
            lag_v <- rep(NA_real_, nrow(df))
            for (g in unique(df[[panelvar]])) {
              idx_g <- which(df[[panelvar]] == g)
              if (length(idx_g) > lg) lag_v[idx_g[(lg + 1):length(idx_g)]] <- df[[ev]][idx_g[1:(length(idx_g) - lg)]]
            }
            Z_extra[[length(Z_extra) + 1L]] <- lag_v[ds$idx]
          }
        }
      }
    }
    if (!is.null(wy_col)) {
      # Automatic Kelejian-Prucha spatial IVs: WX, W^2X, W^3X
      base_x <- indepvars[indepvars %in% names(df)]
      for (xv in base_x) {
        for (pw in 1:3) {
          wx_p <- .compute_spatial_lag(as.numeric(df[[xv]]), df[[panelvar]], as.numeric(df[[timevar]]), wmat, pw)
          Z_extra[[length(Z_extra) + 1L]] <- wx_p[ds$idx]
        }
      }
    }
    Z_ext <- if (length(Z_extra) > 0) do.call(cbind, Z_extra) else matrix(0, n_obs, 0)
    ok_z <- apply(Z_ext, 1, function(r) all(is.finite(r)))
    y_est <- y_est[ok_z]; X_est <- X_est[ok_z, , drop = FALSE]; Z_ext <- Z_ext[ok_z, , drop = FALSE]
    y <- y[ok_z]; X <- X[ok_z, , drop = FALSE]
    ds$idx <- ds$idx[ok_z]; ds$id <- ds$id[ok_z]; ds$t <- ds$t[ok_z]
    n_obs <- length(y)

    # Demean excluded IVs by panel
    if (!is.null(panelvar) && ncol(Z_ext) > 0) {
      for (g in unique(ds$id)) {
        m <- ds$id == g
        Z_ext[m, ] <- sweep(Z_ext[m, , drop = FALSE], 2, colMeans(Z_ext[m, , drop = FALSE]), "-")
      }
    }
    Z <- cbind(X_est[, exog_idx, drop = FALSE], Z_ext)

    # First-stage projection (2SLS or Post-Lasso IV)
    X_hat <- X_est
    fs_Fs <- numeric(length(endog_idx))
    for (ei in seq_along(endog_idx)) {
      col_e <- endog_idx[ei]
      ye <- X_est[, col_e]
      if (tolower(ivmethod) == "lasso" && ncol(Z) > 2) {
        pw_z <- rep(1.0, ncol(Z))
        pw_z[seq_along(exog_idx)] <- 0.0
        lam_z <- .select_lambda_ebic(ye, Z, pw_z, alpha = 1.0)
        bz <- .enet_cd(ye, Z, pw_z, lam_z, alpha = 1.0)
        sel <- union(seq_along(exog_idx), which(abs(bz) > 1e-6))
        if (length(sel) <= length(exog_idx)) sel <- seq_len(ncol(Z))
        Zs <- Z[, sel, drop = FALSE]
        b_fs <- as.numeric(.pinv(crossprod(Zs)) %*% crossprod(Zs, ye))
        X_hat[, col_e] <- as.numeric(Zs %*% b_fs)
      } else {
        b_fs <- as.numeric(.pinv(crossprod(Z)) %*% crossprod(Z, ye))
        X_hat[, col_e] <- as.numeric(Z %*% b_fs)
      }
      # First-stage F
      b_red <- as.numeric(.pinv(crossprod(X_est[, exog_idx, drop = FALSE])) %*% crossprod(X_est[, exog_idx, drop = FALSE], ye))
      rss_r <- sum((ye - as.numeric(X_est[, exog_idx, drop = FALSE] %*% b_red))^2)
      rss_u <- max(sum((ye - X_hat[, col_e])^2), 1e-12)
      q_iv <- max(ncol(Z_ext), 1L)
      df2 <- max(n_obs - ncol(Z), 1L)
      fs_Fs[ei] <- ((rss_r - rss_u) / q_iv) / (rss_u / df2)
    }

    b <- as.numeric(.pinv(crossprod(X_hat, X_est)) %*% crossprod(X_hat, y_est))
    resid <- y_est - as.numeric(X_est %*% b)
    V <- .vcov_ardl(X_hat, resid, ds$id, pen_w, 0.0, alpha, vce_use, hac_lags)

    # Hansen J (overidentification)
    L_over <- ncol(Z_ext) - length(endog_idx)
    if (L_over > 0) {
      Pz_e <- as.numeric(Z %*% (.pinv(crossprod(Z)) %*% crossprod(Z, resid)))
      s2 <- max(sum(resid^2) / max(n_obs - ncol(X_est), 1L), 1e-12)
      J_stat <- sum(Pz_e^2) / s2
      J_p <- stats::pchisq(J_stat, df = L_over, lower.tail = FALSE)
    } else {
      J_stat <- NA_real_; J_p <- NA_real_
    }
    # Wu-Hausman endogeneity test
    v_fs <- X_est[, endog_idx, drop = FALSE] - X_hat[, endog_idx, drop = FALSE]
    X_wh <- cbind(X_est, v_fs)
    b_wh <- as.numeric(.pinv(crossprod(X_wh)) %*% crossprod(X_wh, y_est))
    rss_wh <- max(sum((y_est - as.numeric(X_wh %*% b_wh))^2), 1e-12)
    b_ols <- as.numeric(.pinv(crossprod(X_est)) %*% crossprod(X_est, y_est))
    rss_ols <- sum((y_est - as.numeric(X_est %*% b_ols))^2)
    wh_F <- ((rss_ols - rss_wh) / length(endog_idx)) / (rss_wh / max(n_obs - ncol(X_wh), 1L))
    wh_p <- stats::pf(max(wh_F, 0), length(endog_idx), max(n_obs - ncol(X_wh), 1L), lower.tail = FALSE)

    iv_stats <- list(iv_F = min(fs_Fs), iv_wh = wh_F, iv_whp = wh_p, iv_J = J_stat, iv_Jp = J_p)
    fitted <- y - resid
    if (!is.null(panelvar)) {
      for (g in unique(ds$id)) {
        m <- ds$id == g
        fe_map[[as.character(g)]] <- mean(y[m] - as.numeric(X[m, , drop = FALSE] %*% b))
        fitted[m] <- as.numeric(X[m, , drop = FALSE] %*% b) + fe_map[[as.character(g)]]
      }
      resid <- y - fitted
    }
  } else if (!is.null(quantile)) {
    # Quantile ARDL via IRLS check-loss minimization
    tau <- as.numeric(quantile)
    b <- as.numeric(.pinv(crossprod(X_est)) %*% crossprod(X_est, y_est))
    for (it in 1:60) {
      e <- y_est - as.numeric(X_est %*% b)
      w <- ifelse(e >= 0, tau, 1 - tau) / pmax(abs(e), 1e-4)
      Xw <- X_est * w
      b_new <- as.numeric(.pinv(crossprod(Xw, X_est) + diag(1e-8, ncol(X_est))) %*% crossprod(Xw, y_est))
      if (max(abs(b_new - b)) < 1e-6) { b <- b_new; break }
      b <- b_new
    }
    resid <- y_est - as.numeric(X_est %*% b)
    V <- .vcov_ardl(X_est, resid, ds$id, pen_w, 0.0, alpha, "robust", hac_lags)
    fitted <- y - resid
  } else if (tvp) {
    # Kernel Time-Varying Parameter ARDL (Gaussian local-linear weights)
    bw_use <- if (bw > 0) bw else max(0.15 * n_obs, 5.0)
    t_idx <- seq_len(n_obs)
    th_mat <- matrix(0, n_obs, K)
    b_mat <- matrix(0, n_obs, ncol(X_est))
    for (i in seq_len(n_obs)) {
      w <- exp(-0.5 * ((t_idx - i) / bw_use)^2)
      Xw <- X_est * w
      bi <- as.numeric(.pinv(crossprod(Xw, X_est) + diag(1e-6, ncol(X_est))) %*% crossprod(Xw, y_est))
      b_mat[i, ] <- bi
      phi_i <- sum(bi[seq_len(p_lag)]) - 1.0
      for (k in seq_len(K)) {
        pos <- p_lag + if (k > 1) sum(q_lags[seq_len(k - 1)] + 1) else 0
        th_mat[i, k] <- if (abs(phi_i) > 1e-6) -sum(bi[(pos + 1):(pos + q_lags[k] + 1)]) / phi_i else 0.0
      }
    }
    colnames(th_mat) <- all_x
    tvp_theta <- data.frame(time = ds$t, th_mat, check.names = FALSE)
    b <- colMeans(b_mat)
    resid <- y_est - as.numeric(X_est %*% b)
    V <- .vcov_ardl(X_est, resid, ds$id, pen_w, 0.0, alpha, vce_use, hac_lags)
    fitted <- y - resid
  } else if (aicavg) {
    # AICc Model Averaging across p in 1..p_lag
    cand_b <- list(); cand_aicc <- numeric(0); cand_spec <- character(0)
    for (pt in seq_len(p_lag)) {
      ds_t <- .build_design(df, depvar, all_x, timevar, panelvar, pt, q_lags,
                            brk_vec, breakslope, gapmode, add_const, pen_all, tdelta)
      bt <- as.numeric(.pinv(crossprod(ds_t$X)) %*% crossprod(ds_t$X, ds_t$y))
      et <- ds_t$y - as.numeric(ds_t$X %*% bt)
      nt <- length(et); kt <- ncol(ds_t$X)
      aicc <- nt * log(max(sum(et^2) / nt, 1e-12)) + 2 * kt + (2 * kt * (kt + 1)) / max(nt - kt - 1, 1)
      # Map bt into full-length b vector
      b_full <- numeric(ncol(X_est))
      m_idx <- match(ds_t$cnames, cnames)
      valid_m <- !is.na(m_idx)
      b_full[m_idx[valid_m]] <- bt[valid_m]
      cand_b[[length(cand_b) + 1L]] <- b_full
      cand_aicc <- c(cand_aicc, aicc)
      cand_spec <- c(cand_spec, sprintf("ARDL(%d)", pt))
    }
    d_aic <- cand_aicc - min(cand_aicc)
    w_mma <- exp(-0.5 * d_aic)
    w_mma <- w_mma / sum(w_mma)
    b <- as.numeric(Reduce(`+`, Map(`*`, cand_b, w_mma)))
    mma_weights <- data.frame(spec = cand_spec, aicc = cand_aicc, weight = w_mma)
    resid <- y_est - as.numeric(X_est %*% b)
    V <- .vcov_ardl(X_est, resid, ds$id, pen_w, 0.0, alpha, vce_use, hac_lags)
    fitted <- y - resid
  } else {
    # Standard OLS / DFE / CS-ARDL / Elastic-Net with optional EBIC autopen
    if (autopen) {
      lam_use <- .select_lambda_ebic(y_est, X_est, pen_w, alpha)
    }
    b <- .enet_cd(y_est, X_est, pen_w, lam_use, alpha)
    resid <- y_est - as.numeric(X_est %*% b)
    V <- .vcov_ardl(X_est, resid, ds$id, pen_w, lam_use, alpha, vce_use, hac_lags)
    fitted <- y - resid
    if (!is.null(panelvar)) {
      for (g in unique(ds$id)) {
        m <- ds$id == g
        fe_map[[as.character(g)]] <- mean(y[m] - as.numeric(X[m, , drop = FALSE] %*% b))
        fitted[m] <- as.numeric(X[m, , drop = FALSE] %*% b) + fe_map[[as.character(g)]]
      }
      resid <- y - fitted
    }
  }

  names(b) <- cnames
  rownames(V) <- cnames; colnames(V) <- cnames
  ecm <- .ecm_lr_sr(b, V, p_lag, q_lags, depvar, all_x)
  tss <- sum((y - mean(y))^2)
  r2 <- if (tss > 1e-12) 1.0 - sum(resid^2) / tss else 0.0
  rmse <- sqrt(sum(resid^2) / max(n_obs - ncol(X_est), 1L))

  structure(
    list(
      depvar = depvar, indepvars = indepvars, all_xvars = all_x,
      timevar = timevar, panelvar = panelvar, model_type = mtype,
      lags = p_lag, q_lags = q_lags, b = b, V = V, colnames = cnames,
      theta = ecm$theta, theta_se = ecm$theta_se,
      sr = ecm$sr, sr_se = ecm$sr_se, sr_names = ecm$sr_names,
      phi = ecm$phi, phi_se = ecm$phi_se, halflife = ecm$halflife,
      spec_rad = ecm$spec_rad, bounds_F = ecm$bounds_F,
      r2 = r2, rmse = rmse, n_obs = n_obs,
      n_panels = if (!is.null(panelvar)) length(unique(ds$id)) else 1L,
      n_gaps = ds$n_gaps, gapmode = gapmode, vce = vce_use,
      penalize = lam_use, alpha = alpha,
      breaks = brk_vec, breakslope = breakslope, supwald_F = supwald_F,
      fe = fe_map, resid = resid, fitted = fitted, touse_idx = ds$idx,
      data = df, tdelta = tdelta,
      spatial = sp_mode, wmat = wmat, iv_stats = iv_stats,
      tvp_theta = tvp_theta, mma_weights = mma_weights, quantile = quantile
    ),
    class = "ardlflex"
  )
}

#' @export
print.ardlflex <- function(x, ...) {
  cat(sprintf("ardlflex (%s) | Depvar: %s | N = %d | Groups = %d | R2 = %.4f\n",
              toupper(x$model_type), x$depvar, x$n_obs, x$n_panels, x$r2))
  cat(sprintf("EC Speed (phi) = %.4f (SE %.4f) | Bounds F = %.3f | Half-Life = %.2f\n",
              x$phi, x$phi_se, x$bounds_F, x$halflife))
  invisible(x)
}

#' @export
summary.ardlflex <- function(object, ...) {
  se <- sqrt(pmax(diag(object$V), 0))
  z <- ifelse(se > 0, object$b / se, NA_real_)
  p <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
  cat(strrep("=", 76), "\n")
  cat(sprintf("ardlflex (%s) | Depvar: %s | N = %d | Groups = %d\n",
              toupper(object$model_type), object$depvar, object$n_obs, object$n_panels))
  cat(sprintf("R2 = %.4f | RMSE = %.4f | Spec. Rad. = %.4f | Gaps = %d\n",
              object$r2, object$rmse, object$spec_rad, object$n_gaps))
  cat(strrep("-", 76), "\n")
  tab <- data.frame(Coef = object$b, Std.Err = se, z = z, P = p)
  print(round(tab, 4))
  cat(strrep("-", 76), "\nLong-Run & Error-Correction (ECM)\n", strrep("-", 76), "\n", sep = "")
  lr_tab <- data.frame(
    Coef = c(object$phi, object$theta),
    Std.Err = c(object$phi_se, object$theta_se),
    row.names = c("EC Speed (phi)", paste0("LR: ", object$all_xvars))
  )
  print(round(lr_tab, 4))
  if (length(object$sr) > 0) {
    cat(strrep("-", 76), "\nShort-Run Dynamics\n", strrep("-", 76), "\n", sep = "")
    sr_tab <- data.frame(Coef = object$sr, Std.Err = object$sr_se, row.names = paste0("SR: ", object$sr_names))
    print(round(sr_tab, 4))
  }
  cat(strrep("=", 76), "\n")
  invisible(object)
}

#' @export
predict.ardlflex <- function(object, type = c("xb", "residuals", "lr_eq", "cum_mult"),
                             var = NULL, horizon = 12L, ...) {
  type <- match.arg(type)
  if (type == "cum_mult") {
    v <- if (!is.null(var)) var else object$all_xvars[1]
    k_idx <- match(v, object$all_xvars)
    if (is.na(k_idx)) stop(sprintf("Variable '%s' not found.", v))
    res <- .cum_mult_path(object$b, object$lags, object$q_lags, k_idx, horizon)
    return(data.frame(horizon = 0:horizon, impact = res$imp, cum_mult = res$cum))
  }
  out <- rep(NA_real_, nrow(object$data))
  if (type == "xb") {
    out[object$touse_idx] <- object$fitted
    return(out)
  }
  if (type == "residuals") {
    out[object$touse_idx] <- object$resid
    return(out)
  }
  if (type == "lr_eq") {
    y_raw <- as.numeric(object$data[[object$depvar]])
    X_raw <- as.matrix(object$data[, object$all_xvars, drop = FALSE])
    t_raw <- as.numeric(object$data[[object$timevar]])
    id_raw <- if (!is.null(object$panelvar)) object$data[[object$panelvar]] else rep(1, nrow(object$data))
    for (i in 2:nrow(object$data)) {
      if (id_raw[i] == id_raw[i - 1] && abs((t_raw[i] - t_raw[i - 1]) - object$tdelta) < 1e-8) {
        if (is.finite(y_raw[i - 1]) && all(is.finite(X_raw[i - 1, ]))) {
          out[i] <- y_raw[i - 1] - sum(X_raw[i - 1, ] * object$theta)
        }
      }
    }
    return(out)
  }
}
