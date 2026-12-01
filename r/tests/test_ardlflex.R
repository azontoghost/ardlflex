# Comprehensive unit test suite for ardlflex (R)
# Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (Independent Researcher)
# Email: asumadusarkodiesamuel@yahoo.com

pkg_root <- "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex-r"
source(file.path(pkg_root, "R", "core.R"))
source(file.path(pkg_root, "R", "forecast.R"))
source(file.path(pkg_root, "R", "diagnostics.R"))
source(file.path(pkg_root, "R", "plotting.R"))
source(file.path(pkg_root, "R", "advanced.R"))

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) stop(paste("ASSERTION FAILED:", msg))
}

make_ts_data <- function(T_len = 120, seed = 123, add_break = FALSE, add_gap = FALSE) {
  set.seed(seed)
  t <- seq_len(T_len)
  x1 <- cumsum(rnorm(T_len, 0.05, 0.5))
  x2 <- cumsum(rnorm(T_len, 0.02, 0.4))
  y <- numeric(T_len)
  for (i in 3:T_len) {
    brk <- if (add_break && i >= T_len / 2) 3.0 else 0.0
    y[i] <- 1.0 + 0.55 * y[i - 1] - 0.10 * y[i - 2] + 0.45 * x1[i] + 0.25 * x1[i - 1] - 0.30 * x2[i] + brk + rnorm(1, 0, 0.3)
  }
  df <- data.frame(t = t, y = y, x1 = x1, x2 = x2)
  if (add_gap) df <- df[-c(40, 41), ]
  df
}

ring_W <- function(N) {
  W <- matrix(0, N, N)
  for (i in seq_len(N)) {
    W[i, ifelse(i == 1, N, i - 1)] <- 1
    W[i, ifelse(i == N, 1, i + 1)] <- 1
  }
  W
}

make_panel_data <- function(N = 8, T_len = 30, seed = 456, spatial_W = NULL) {
  set.seed(seed)
  x1 <- matrix(0, N, T_len); x2 <- matrix(0, N, T_len); z1 <- matrix(0, N, T_len); y <- matrix(0, N, T_len)
  fe <- rnorm(N, 0, 1.0)
  for (i in seq_len(N)) {
    z1[i, ] <- cumsum(rnorm(T_len, 0, 0.6))
    x1[i, ] <- 0.7 * z1[i, ] + rnorm(T_len, 0, 0.5)
    x2[i, ] <- cumsum(rnorm(T_len, 0, 0.4))
  }
  if (!is.null(spatial_W)) {
    W <- spatial_W; diag(W) <- 0; W <- W / rowSums(W)
    invM <- solve(diag(N) - 0.35 * W)
    for (t in 2:T_len) {
      rhs <- fe + 0.45 * y[, t - 1] + 0.6 * x1[, t] - 0.3 * x2[, t] + 0.4 * as.numeric(W %*% x1[, t]) + rnorm(N, 0, 0.3)
      y[, t] <- as.numeric(invM %*% rhs)
    }
  } else {
    for (t in 2:T_len) {
      y[, t] <- fe + 0.5 * y[, t - 1] + 0.6 * x1[, t] - 0.35 * x2[, t] + rnorm(N, 0, 0.35)
    }
  }
  rows <- list()
  for (i in seq_len(N)) {
    rows[[i]] <- data.frame(id = i, t = seq_len(T_len), y = y[i, ], x1 = x1[i, ], x2 = x2[i, ], z1 = z1[i, ])
  }
  do.call(rbind, rows)
}

run_test <- function(name, fn) {
  cat(sprintf("%-52s ... ", name))
  fn()
  cat("OK\n")
}

# 1. TS basic, ECM SR/LR, Combined (3 standards), Predict
run_test("test_01_ts_basic_ecm_and_combined", function() {
  df <- make_ts_data()
  res <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", lags = 2, alags = 1, vce = "hac")
  assert_true(res$r2 > 0.90, "R2 > 0.90")
  assert_true(res$phi < -0.2, "phi < -0.2")
  assert_true(length(res$sr) > 0, "ECM SR populated")
  comb <- ardlflex_combined(res, vars = c("x1", "x2"))
  assert_true(nrow(comb$table) == 3, "3 horizons in combined table")
  assert_true(comb$lr$wald_chi2 > 10, "Joint Wald > 10")
  assert_true(is.finite(comb$lr$net_sum) && is.finite(comb$lr$std_est), "Net sum and 1-SD finite")
  assert_true(length(predict(res, "xb")) == nrow(df), "predict xb length")
  assert_true(nrow(predict(res, "cum_mult", var = "x1", horizon = 10)) == 11, "cum_mult rows")
})

# 2. Elastic Net EBIC autopen + auto Sup-Wald break + gaps
run_test("test_02_enet_autopen_breaks_and_gaps", function() {
  df <- make_ts_data(add_break = TRUE, add_gap = TRUE)
  res <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", lags = 2, alags = 2,
                  autopen = TRUE, alpha = 0.5, breaks = "auto", gapmode = "skip")
  assert_true(res$n_gaps > 0, "gaps detected")
  assert_true(length(res$breaks) == 1, "1 auto break detected")
  assert_true(res$supwald_F > 5, "Sup-Wald F > 5")
})

# 3. Quantile-decomposed nonlinear ARDL + BIC lagselect + symmetry
run_test("test_03_nonlinear_qdecomp_lagselect_and_symmetry", function() {
  df <- make_ts_data(T_len = 150, seed = 77)
  res <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", lags = 1, alags = 2,
                  qdecomp = "x1", nq = 3, lagselect = "bic")
  assert_true("_ardl_x1_q1" %in% res$all_xvars, "q1 present")
  assert_true("_ardl_x1_q3" %in% res$all_xvars, "q3 present")
  sym <- ardlflex_symmetry(res, "x1")
  assert_true(sym$lr_df == 2, "LR symmetry df == 2")
  assert_true(nrow(sym$pairwise) == 3, "3 pairwise comparisons")
})

# 4. Panel DFE, PMG, CS-ARDL + 4-test CD battery
run_test("test_04_panel_dfe_pmg_csardl_and_cd", function() {
  df <- make_panel_data(N = 8, T_len = 30)
  for (mt in c("dfe", "pmg", "csardl")) {
    res <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", panelvar = "id",
                    model_type = mt, lags = 1, alags = 1)
    assert_true(res$n_panels == 8, paste(mt, "n_panels == 8"))
    assert_true(res$phi < -0.1, paste(mt, "phi < -0.1"))
    cd <- ardlflex_cd(res)
    assert_true(is.finite(cd$CD), paste(mt, "CD finite"))
    assert_true(cd$alpha_hat >= 0 && cd$alpha_hat <= 1, paste(mt, "alpha_hat in [0,1]"))
  }
})

# 5. Panel IV (2SLS and Post-Lasso IV)
run_test("test_05_panel_iv_2sls_and_lasso", function() {
  df <- make_panel_data(N = 8, T_len = 30)
  for (ivm in c("2sls", "lasso")) {
    res <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", panelvar = "id",
                    model_type = "dfe", lags = 1, alags = 0,
                    endog = "x1", iv = "z1", ivlags = 1, ivmethod = ivm)
    assert_true(!is.null(res$iv_stats$iv_F) && res$iv_stats$iv_F > 5, paste(ivm, "first-stage F > 5"))
  }
})

# 6. Dynamic Spatial Panel ARDL (SLX, SAR, SDM) + Moran's I
run_test("test_06_spatial_slx_sar_sdm_and_moran", function() {
  W <- ring_W(8)
  df <- make_panel_data(N = 8, T_len = 30, spatial_W = W)
  for (sp in c("slx", "sar", "sdm")) {
    res <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", panelvar = "id",
                    model_type = "dfe", lags = 1, alags = 0, wmat = W, spatial = sp)
    assert_true(res$spatial == sp, paste(sp, "spatial mode set"))
    if (sp %in% c("sar", "sdm")) assert_true("_ardl_wy_y" %in% res$colnames, paste(sp, "W_y present"))
    mor <- ardlflex_moran(res)
    assert_true(is.finite(mor$moran_I), paste(sp, "Moran I finite"))
  }
})

# 7. Quantile ARDL, Kernel TVP-ARDL, AICc Model Averaging
run_test("test_07_quantile_tvp_and_aicavg", function() {
  df <- make_ts_data(T_len = 100, seed = 99)
  rq <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", lags = 1, alags = 1, quantile = 0.5)
  assert_true(rq$quantile == 0.5, "quantile == 0.5")
  rt <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", lags = 1, alags = 1, tvp = TRUE)
  assert_true(!is.null(rt$tvp_theta) && nrow(rt$tvp_theta) == rt$n_obs, "tvp_theta populated")
  rm <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", lags = 2, alags = 1, aicavg = TRUE)
  assert_true(abs(sum(rm$mma_weights$weight) - 1.0) < 1e-5, "AICc weights sum to 1")
})

# 8. Dynamic Forecast (Analytic, Bootstrap, Conformal) & Counterfactuals (Shock & No-Break)
run_test("test_08_forecast_and_counterfactual", function() {
  df <- make_ts_data(T_len = 100, add_break = TRUE)
  res <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", lags = 1, alags = 1, breaks = 50)
  for (cm in c("analytic", "bootstrap", "conformal")) {
    fc <- ardlflex_fcast(res, steps = 6, exog = "drift", ci_method = cm, reps = 40)
    assert_true(nrow(fc) == 6 && all(fc$hi >= fc$lo), paste(cm, "forecast valid"))
  }
  cf1 <- ardlflex_cf(res, shock = c(x1 = 1.0), horizon = 8, reps = 40)
  assert_true(nrow(cf1) == 8 && abs(cf1$diff[8]) > 0.1, "shock counterfactual non-trivial")
  cf2 <- ardlflex_cf(res, nobreak = TRUE, horizon = 8, reps = 40)
  assert_true(abs(cf2$diff[8]) > 0.5, "nobreak counterfactual non-trivial")
})

# 9. Unit Roots, Bounds, Verify, CUSUM, Policy Engines (Rebound, Spillover, Displace)
run_test("test_09_diagnostics_and_policy_engines", function() {
  df <- make_ts_data(T_len = 120)
  u1 <- ardlflex_uroot(df, "y", timevar = "t", method = "adf")
  u2 <- ardlflex_uroot(df, "y", timevar = "t", method = "za")
  u3 <- ardlflex_uroot(df, "y", timevar = "t", method = "enet")
  assert_true(is.finite(u1$stat) && is.finite(u2$break_time) && is.finite(u3$stat), "TS uroot ok")

  pdf <- make_panel_data(N = 6, T_len = 25)
  u4 <- ardlflex_uroot(pdf, "y", timevar = "t", panelvar = "id", method = "cips")
  assert_true(is.finite(u4$stat), "Panel CIPS ok")

  res <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", lags = 1, alags = 1)
  bnd <- ardlflex_bounds(res, bootstrap = TRUE, reps = 50)
  assert_true(bnd$boot_p >= 0 && bnd$boot_p <= 1, "bounds boot_p valid")
  ver <- ardlflex_verify(res)
  assert_true(nrow(ver) == 4, "4 verification tests")
  cus <- ardlflex_cusum(res)
  assert_true(length(cus$cusum) == res$n_obs, "cusum length")

  reb <- ardlflex_rebound(res, "x2", horizon = 10)
  spi <- ardlflex_spillover(res, "x1", "x2", horizon = 10)
  dis <- ardlflex_displace(res, "x2", horizon = 10)
  assert_true(nrow(reb$path) == 11 && nrow(spi$path) == 11 && nrow(dis$path) == 11, "policy paths ok")
})

# 10. Plotting (journal themes) & Export (Markdown, LaTeX, CSV, HTML)
run_test("test_10_plotting_and_export", function() {
  df <- make_ts_data(T_len = 100)
  res <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", lags = 1, alags = 1)
  fc <- ardlflex_fcast(res, steps = 6)
  cf <- ardlflex_cf(res, shock = c(x1 = 1.0), horizon = 6, reps = 30)
  cus <- ardlflex_cusum(res)
  reb <- ardlflex_rebound(res, "x2", horizon = 6)
  spi <- ardlflex_spillover(res, "x1", "x2", horizon = 6)
  dis <- ardlflex_displace(res, "x2", horizon = 6)

  tmp_png <- tempfile(fileext = ".png")
  ardlflex_plot(res, "multiplier", var = "x1", theme = "aer", save = tmp_png)
  assert_true(file.exists(tmp_png) && file.info(tmp_png)$size > 1000, "PNG plot written")
  unlink(tmp_png)

  tmp_pdf <- tempfile(fileext = ".pdf")
  ardlflex_plot(fc, "fcast", theme = "nature", save = tmp_pdf)
  assert_true(file.exists(tmp_pdf), "PDF fcast plot written")
  unlink(tmp_pdf)

  for (fmt in c("markdown", "latex", "csv", "html")) {
    out <- ardlflex_export(list(res, res), names = c("Model 1", "Model 2"), fmt = fmt)
    assert_true(nchar(out) > 50, paste("export", fmt, "non-empty"))
  }
})

# 11. Advanced Modules (Decompose, Decouple, Policy, Endog/OVB, Causality, Shocks, IPCC RCPs)
run_test("test_11_advanced_modules_and_rcp_forecasting", function() {
  df <- make_ts_data(T_len = 120, add_break = TRUE)
  res <- ardlflex(df, "y", c("x1", "x2"), timevar = "t", lags = 2, alags = 1, breaks = 60)

  dec <- ardlflex_decompose(res)
  assert_true(abs(sum(dec$table$var_share_pct) - 100) < 0.5, "Variance shares sum to 100%")

  dc <- ardlflex_decouple(res, "x1", horizon = 10)
  assert_true(nrow(dc$path) == 11 && nzchar(dc$lr_state), "Tapio decoupling ok")

  pol <- ardlflex_policy(res, policy_var = "x1", shock_mag = 1.0, horizon = 10, reps = 40)
  assert_true(nrow(pol$path) == 10 && is.finite(pol$cumulative_auc), "Policy AUC ok")

  ea <- ardlflex_endog(res, "x1")
  assert_true(ea$reverse_causality_ratio >= 0 && ea$reverse_causality_ratio <= 1, "RCR in [0,1]")
  assert_true(is.finite(ea$robustness_value_rv), "Oster/RV finite")

  caus <- ardlflex_causality(df, cause = "x1", effect = "y", timevar = "t", lags = 2)
  assert_true(caus$omnibus_p >= 0 && caus$omnibus_p < 0.05, "HNMS causality detects x1 -> y")

  scr <- ardlflex_shocks(df, var = "x1", timevar = "t", depvar = "y")
  assert_true(nzchar(scr$recommendation) && scr$n_diffs >= 100, "Shock screen ok")

  fc26 <- ardlflex_fcast(res, steps = 20, rcp = "rcp26", rcp_vars = "x1", rcp_start_year = 2025, ci_method = "conformal")
  fc85 <- ardlflex_fcast(res, steps = 20, rcp = "rcp85", rcp_vars = "x1", rcp_start_year = 2025, ci_method = "conformal")
  assert_true(nrow(fc26) == 20 && abs(fc26$yhat[20] - fc85$yhat[20]) > 0.01, "RCP 2.6 vs 8.5 diverge")
})

cat("\nALL 11 R ARDLFLEX TEST SUITES PASSED!\n")
