# Publication-quality graphics (journal themes) and table export for ardlflex (R)
# Author: Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
# Email: asumadusarkodiesamuel@yahoo.com

.ardl_theme <- function(theme = "default") {
  themes <- list(
    default = list(primary = "#1f4e79", secondary = "#c0392b", accent = "#27ae60", band = "#5dade2"),
    aer = list(primary = "#1b365d", secondary = "#8b2635", accent = "#2e6f40", band = "#7fa1c3"),
    nature = list(primary = "#0072b2", secondary = "#d55e00", accent = "#009e73", band = "#56b4e9"),
    econometrica = list(primary = "#111111", secondary = "#666666", accent = "#333333", band = "#bbbbbb"),
    bw = list(primary = "#000000", secondary = "#444444", accent = "#777777", band = "#cccccc")
  )
  if (!is.null(themes[[theme]])) themes[[theme]] else themes$default
}

#' Publication-Quality Plots for ardlflex Objects and Results
ardlflex_plot <- function(x, type = c("multiplier", "fcast", "counterfactual", "regimes",
                                      "rebound", "spillover", "displace", "cusum",
                                      "coef", "groups", "decompose", "decouple", "rcp"),
                          var = NULL, horizon = 12L, theme = "default", save = NULL,
                          which = "lr", exp_scale = FALSE, ref = NULL, names = NULL,
                          group_labels = NULL, history = NULL) {
  type <- match.arg(type)
  pal <- .ardl_theme(theme)
  if (!is.null(save)) {
    if (endsWith(tolower(save), ".pdf")) {
      grDevices::pdf(save, width = 8, height = 5)
    } else {
      grDevices::png(save, width = 1200, height = 720, res = 150)
    }
    on.exit(grDevices::dev.off(), add = TRUE)
  }

  if (type == "multiplier") {
    v <- if (!is.null(var)) var else x$all_xvars[1]
    k <- match(v, x$all_xvars)
    mp <- .cum_mult_path(x$b, x$lags, x$q_lags, k, horizon)
    h <- 0:horizon
    graphics::plot(h, mp$cum, type = "o", pch = 19, lwd = 2.2, col = pal$primary,
                   xlab = "Horizon (h)", ylab = "Cumulative Multiplier",
                   main = sprintf("Dynamic Cumulative Multiplier: %s -> %s", v, x$depvar), bty = "l")
    graphics::grid(col = "#e5e8e8", lty = 2)
    graphics::abline(h = x$theta[k], lty = 2, lwd = 1.5, col = pal$secondary)
    graphics::abline(h = 0, lty = 3, col = "#666666")
    graphics::legend("topright", bty = "n", lwd = c(2.2, 1.5), lty = c(1, 2),
                     col = c(pal$primary, pal$secondary),
                     legend = c(v, sprintf("LR Eq. (%.3f)", x$theta[k])))
  } else if (type == "fcast") {
    xv <- x[[2]]
    yr <- range(c(x$lo, x$hi), na.rm = TRUE)
    graphics::plot(xv, x$yhat, type = "n", ylim = yr, xlab = names(x)[2], ylab = "Forecast",
                   main = "Dynamic ARDL Forecast", bty = "l")
    graphics::grid(col = "#e5e8e8", lty = 2)
    graphics::polygon(c(xv, rev(xv)), c(x$lo, rev(x$hi)),
                      col = grDevices::adjustcolor(pal$band, alpha.f = 0.28), border = NA)
    graphics::lines(xv, x$yhat, type = "o", pch = 19, lwd = 2.2, col = pal$primary)
  } else if (type == "counterfactual") {
    op <- graphics::par(mfrow = c(1, 2))
    on.exit(graphics::par(op), add = TRUE)
    h <- x$horizon
    yr1 <- range(c(x$baseline, x$counterfactual), na.rm = TRUE)
    graphics::plot(h, x$baseline, type = "l", lty = 2, lwd = 2, col = pal$secondary, ylim = yr1,
                   xlab = "Horizon", ylab = "Level", main = "Baseline vs. Counterfactual", bty = "l")
    graphics::lines(h, x$counterfactual, lwd = 2.2, col = pal$primary)
    graphics::legend("topleft", bty = "n", lty = c(2, 1), lwd = 2,
                     col = c(pal$secondary, pal$primary), legend = c("Baseline", "Counterfactual"))
    yr2 <- range(c(x$diff_lo, x$diff_hi, 0), na.rm = TRUE)
    graphics::plot(h, x$diff, type = "n", ylim = yr2, xlab = "Horizon", ylab = "Causal Gap",
                   main = "Dynamic Treatment Effect", bty = "l")
    graphics::polygon(c(h, rev(h)), c(x$diff_lo, rev(x$diff_hi)),
                      col = grDevices::adjustcolor(pal$band, alpha.f = 0.30), border = NA)
    graphics::lines(h, x$diff, type = "o", pch = 19, lwd = 2.2, col = pal$accent)
    graphics::abline(h = 0, lty = 3, col = "#666666")
  } else if (type == "regimes") {
    reg_cols <- x$all_xvars[x$all_xvars %in% c(
      paste0(var, "_pos"), paste0(var, "_neg"),
      paste0("_ardl_", var, "_pos"), paste0("_ardl_", var, "_neg")
    ) | startsWith(x$all_xvars, paste0(var, "_q")) | startsWith(x$all_xvars, paste0("_ardl_", var, "_q"))]
    h <- 0:horizon
    paths <- lapply(reg_cols, function(rc) .cum_mult_path(x$b, x$lags, x$q_lags, match(rc, x$all_xvars), horizon)$cum)
    yr <- range(unlist(paths), 0, na.rm = TRUE)
    cols <- c(pal$primary, pal$secondary, pal$accent, "#8e44ad", "#d35400")
    graphics::plot(h, paths[[1]], type = "o", pch = 19, lwd = 2, col = cols[1], ylim = yr,
                   xlab = "Horizon", ylab = "Cumulative Multiplier",
                   main = paste("Regime Multipliers:", var), bty = "l")
    if (length(paths) >= 2L) {
      for (i in 2:length(paths)) graphics::lines(h, paths[[i]], type = "o", pch = 19, lwd = 2, col = cols[(i - 1L) %% length(cols) + 1L])
    }
    graphics::abline(h = 0, lty = 3, col = "#666666")
    graphics::legend("topleft", bty = "n", lwd = 2, col = cols[seq_along(reg_cols)], legend = reg_cols)
  } else if (type == "rebound") {
    df <- x$path
    graphics::plot(df$horizon, df$rebound_pct, type = "o", pch = 19, lwd = 2.2, col = pal$primary,
                   xlab = "Horizon", ylab = "Rebound (%)", main = paste("Rebound:", x$var), bty = "l")
    graphics::abline(h = 100, lty = 2, col = pal$secondary)
    graphics::abline(h = 0, lty = 3, col = "#666666")
  } else if (type == "spillover") {
    df <- x$path
    yr <- range(c(df$direct, df$indirect, df$total, 0), na.rm = TRUE)
    graphics::plot(df$horizon, df$direct, type = "l", lwd = 2, col = pal$primary, ylim = yr,
                   xlab = "Horizon", ylab = "Cumulative Effect", main = "Direct vs. Indirect Spillover", bty = "l")
    graphics::lines(df$horizon, df$indirect, lwd = 2, lty = 2, col = pal$secondary)
    graphics::lines(df$horizon, df$total, lwd = 2.3, col = pal$accent)
    graphics::abline(h = 0, lty = 3, col = "#666666")
  } else if (type == "displace") {
    df <- x$path
    graphics::plot(df$horizon, df$mdr, type = "o", pch = 19, lwd = 2.2, col = pal$primary,
                   xlab = "Horizon", ylab = "MDR", main = paste("Displacement Ratio:", x$var), bty = "l")
    graphics::abline(h = -1, lty = 2, col = pal$accent)
    graphics::abline(h = 0, lty = 3, col = pal$secondary)
  } else if (type == "cusum") {
    op <- graphics::par(mfrow = c(1, 2))
    on.exit(graphics::par(op), add = TRUE)
    idx <- x$index
    graphics::plot(idx, x$cusum, type = "l", lwd = 2, col = pal$primary,
                   ylim = range(c(x$cusum, x$cusum_lo, x$cusum_hi)),
                   xlab = "Index", ylab = "CUSUM", main = "CUSUM Stability", bty = "l")
    graphics::lines(idx, x$cusum_hi, lty = 2, col = pal$secondary)
    graphics::lines(idx, x$cusum_lo, lty = 2, col = pal$secondary)
    graphics::plot(idx, x$cusumsq, type = "l", lwd = 2, col = pal$primary, ylim = c(0, 1),
                   xlab = "Index", ylab = "CUSUMSQ", main = "CUSUMSQ Stability", bty = "l")
    graphics::lines(idx, x$cusumsq_hi, lty = 2, col = pal$secondary)
    graphics::lines(idx, x$cusumsq_lo, lty = 2, col = pal$secondary)
  } else if (type == "coef") {
    # Modern Dot-Whisker / Forest Plot across predictors or multiple models
    mlist <- if (inherits(x, "ardlflex")) list(x) else x
    mnames <- if (!is.null(names)) names else vapply(seq_along(mlist), function(i) sprintf("(%d) %s", i, toupper(mlist[[i]]$model_type)), character(1))
    extract_m <- function(m) {
      if (which == "lr") {
        list(nm = c("EC Speed (\u03c6)", m$all_xvars), est = c(m$phi, m$theta), se = c(m$phi_se, m$theta_se))
      } else if (which == "sr") {
        list(nm = m$sr_names, est = m$sr, se = m$sr_se)
      } else {
        list(nm = m$colnames, est = as.numeric(m$b), se = sqrt(pmax(diag(m$V), 0)))
      }
    }
    ext <- lapply(mlist, extract_m)
    terms <- unique(unlist(lapply(ext, function(z) z$nm)))
    nt <- length(terms); nm <- length(mlist)
    ref_v <- if (!is.null(ref)) ref else if (exp_scale) 1.0 else 0.0
    all_lo <- unlist(lapply(ext, function(z) if (exp_scale) exp(z$est - 1.96 * z$se) else z$est - 1.96 * z$se))
    all_hi <- unlist(lapply(ext, function(z) if (exp_scale) exp(z$est + 1.96 * z$se) else z$est + 1.96 * z$se))
    xr <- range(c(all_lo, all_hi, ref_v), na.rm = TRUE)
    xr[2] <- xr[2] + 0.25 * diff(xr)
    op <- graphics::par(mar = c(4.5, 9, 3, 2))
    on.exit(graphics::par(op), add = TRUE)
    graphics::plot(NA, xlim = xr, ylim = c(nt + 0.5, 0.5), yaxt = "n", bty = "l",
                   xlab = if (exp_scale) "Exponentiated Ratio (90% / 95% CI)" else "Point Estimate (90% / 95% CI)",
                   ylab = "", main = sprintf("Coefficient / Forest Plot (%s)", toupper(which)))
    graphics::axis(2, at = seq_len(nt), labels = terms, las = 1, cex.axis = 0.85)
    graphics::abline(v = ref_v, lty = 2, col = "#64748b", lwd = 1.2)
    cols <- c(pal$primary, pal$secondary, pal$accent, "#7c3aed", "#d97706")
    offs <- if (nm > 1L) seq(-0.2, 0.2, length.out = nm) else 0
    for (mi in seq_len(nm)) {
      col <- cols[(mi - 1L) %% length(cols) + 1L]
      z <- ext[[mi]]
      for (ti in seq_len(nt)) {
        idx <- match(terms[ti], z$nm)
        if (is.na(idx)) next
        c0 <- z$est[idx]; s0 <- z$se[idx]
        p0 <- 2 * stats::pnorm(abs(c0 / max(s0, 1e-12)), lower.tail = FALSE)
        st <- .stars_r(p0)
        lo95 <- c0 - 1.96 * s0; hi95 <- c0 + 1.96 * s0
        lo90 <- c0 - 1.645 * s0; hi90 <- c0 + 1.645 * s0
        pt <- if (exp_scale) exp(c0) else c0
        if (exp_scale) { lo95 <- exp(lo95); hi95 <- exp(hi95); lo90 <- exp(lo90); hi90 <- exp(hi90) }
        yp <- ti + offs[mi]
        graphics::segments(lo95, yp, hi95, yp, col = col, lwd = 1.4)
        graphics::segments(lo90, yp, hi90, yp, col = grDevices::adjustcolor(col, 0.55), lwd = 3.6)
        graphics::points(pt, yp, pch = 21, bg = col, col = "white", cex = 1.25)
        graphics::text(hi95, yp, sprintf("  %.3f%s", pt, st), pos = 4, cex = 0.78, col = "#1e293b")
      }
    }
    if (nm > 1L) graphics::legend("bottomright", bty = "n", pch = 19, col = cols[seq_len(nm)], legend = mnames, cex = 0.85)
  } else if (type == "groups") {
    if (is.null(x$panelvar)) stop("groups plot requires a panel ardlflex model.")
    v <- if (!is.null(var)) var else x$all_xvars[1]
    k <- match(v, x$all_xvars)
    units <- unique(x$data[[x$panelvar]])
    rows <- list()
    for (u in units) {
      udf <- x$data[x$data[[x$panelvar]] == u, , drop = FALSE]
      u_lbl <- if (!is.null(group_labels) && as.character(u) %in% names(group_labels)) group_labels[[as.character(u)]] else as.character(u)
      res_u <- tryCatch(ardlflex(udf, x$depvar, x$all_xvars, timevar = x$timevar, lags = x$lags, alags = x$q_lags, model_type = "ts", vce = "ols"), error = function(e) NULL)
      if (!is.null(res_u) && is.finite(res_u$theta[k]) && is.finite(res_u$theta_se[k])) {
        p0 <- 2 * stats::pnorm(abs(res_u$theta[k] / max(res_u$theta_se[k], 1e-12)), lower.tail = FALSE)
        rows[[length(rows) + 1L]] <- data.frame(unit = u_lbl, est = res_u$theta[k], se = res_u$theta_se[k], stars = .stars_r(p0), stringsAsFactors = FALSE)
      }
    }
    gdf <- do.call(rbind, rows)
    gdf <- gdf[order(-gdf$est), ]
    ng <- nrow(gdf); pe <- x$theta[k]; pse <- x$theta_se[k]
    xr <- range(c(gdf$est - 1.96 * gdf$se, gdf$est + 1.96 * gdf$se, pe, 0), na.rm = TRUE)
    xr[2] <- xr[2] + 0.22 * diff(xr)
    op <- graphics::par(mar = c(4.5, 6.5, 3, 2))
    on.exit(graphics::par(op), add = TRUE)
    ylab_txt <- gsub("_", " ", as.character(x$panelvar))
    ylab_txt <- paste0(toupper(substr(ylab_txt, 1, 1)), substr(ylab_txt, 2, nchar(ylab_txt)))
    graphics::plot(NA, xlim = xr, ylim = c(ng + 0.5, 0.5), yaxt = "n", bty = "l",
                   xlab = sprintf("Unit-Specific Long-Run Elasticity of %s (90%% / 95%% CI)", v),
                   ylab = ylab_txt, main = sprintf("Panel Group-Comparison Forest Plot: %s", v))
    graphics::rect(pe - 1.96 * pse, 0, pe + 1.96 * pse, ng + 1, col = grDevices::adjustcolor(pal$band, 0.22), border = NA)
    graphics::abline(v = pe, col = pal$secondary, lwd = 1.8)
    graphics::abline(v = 0, lty = 2, col = "#64748b")
    graphics::axis(2, at = seq_len(ng), labels = gdf$unit, las = 1, cex.axis = 0.85)
    for (i in seq_len(ng)) {
      lo95 <- gdf$est[i] - 1.96 * gdf$se[i]; hi95 <- gdf$est[i] + 1.96 * gdf$se[i]
      lo90 <- gdf$est[i] - 1.645 * gdf$se[i]; hi90 <- gdf$est[i] + 1.645 * gdf$se[i]
      graphics::segments(lo95, i, hi95, i, col = pal$primary, lwd = 1.3)
      graphics::segments(lo90, i, hi90, i, col = grDevices::adjustcolor(pal$primary, 0.55), lwd = 3.4)
      graphics::points(gdf$est[i], i, pch = 21, bg = pal$primary, col = "white", cex = 1.2)
      graphics::text(hi95, i, sprintf("  %.3f%s", gdf$est[i], gdf$stars[i]), pos = 4, cex = 0.78)
    }
  } else if (type == "decompose") {
    df <- x$table[order(x$table$var_share_pct), ]
    op <- graphics::par(mar = c(4.5, 10, 3, 2))
    on.exit(graphics::par(op), add = TRUE)
    cols <- ifelse(df$var_share_pct < 0, pal$secondary, pal$primary)
    graphics::barplot(df$var_share_pct, names.arg = df$component, horiz = TRUE, las = 1,
                      col = cols, border = NA, xlab = "Variance Share (%)", main = "Dynamic ARDL Variance Decomposition")
    graphics::abline(v = 0, lty = 2, col = "#64748b")
  } else if (type == "decouple") {
    df <- x$path
    yr <- range(c(df$elasticity, -0.2, 1.35), na.rm = TRUE)
    graphics::plot(df$horizon, df$elasticity, type = "n", ylim = yr, bty = "l",
                   xlab = "Horizon (h)", ylab = "Tapio Elasticity e(h)",
                   main = paste("Dynamic Tapio Decoupling:", x$driver_var))
    graphics::rect(-1, yr[1] - 1, max(df$horizon) + 2, 0, col = grDevices::adjustcolor("#16a34a", 0.12), border = NA)
    graphics::rect(-1, 0, max(df$horizon) + 2, 0.8, col = grDevices::adjustcolor("#0284c7", 0.12), border = NA)
    graphics::rect(-1, 0.8, max(df$horizon) + 2, 1.2, col = grDevices::adjustcolor("#d97706", 0.15), border = NA)
    graphics::lines(df$horizon, df$elasticity, type = "o", pch = 19, lwd = 2.2, col = pal$primary)
    graphics::abline(h = x$lr_elasticity, lty = 2, col = pal$secondary, lwd = 1.5)
  } else if (type == "rcp") {
    # x is a named list of ardlflex_fcast data frames; optional history = list(x = ..., y = ...)
    cols <- c(rcp26 = "#0f766e", rcp45 = "#0284c7", rcp60 = "#d97706", rcp85 = "#b42318")
    pretty_rcp <- c(rcp26 = "RCP2.6", rcp45 = "RCP4.5", rcp60 = "RCP6.0", rcp85 = "RCP8.5")
    get_x <- function(d) if ("rcp_year" %in% names(d)) d$rcp_year else d[[2]]
    all_x <- unlist(lapply(x, get_x))
    all_y <- unlist(lapply(x, function(d) c(d$lo, d$hi)))
    if (!is.null(history)) { all_x <- c(history$x, all_x); all_y <- c(history$y, all_y) }
    graphics::plot(NA, xlim = range(all_x, na.rm = TRUE), ylim = range(all_y, na.rm = TRUE), bty = "l",
                   xlab = "Year", ylab = "Projected Outcome", main = "IPCC RCP Scenario Projections (to 2100)")
    leg_lbl <- character(0); leg_col <- character(0)
    if (!is.null(history)) {
      graphics::lines(history$x, history$y, lwd = 2.3, col = "#0f172a")
      graphics::abline(v = history$x[length(history$x)], lty = 2, col = "#64748b")
      leg_lbl <- c(leg_lbl, "Observed History"); leg_col <- c(leg_col, "#0f172a")
    }
    for (nm in names(x)) {
      k <- tolower(gsub("[ ._-]", "", nm))
      col <- if (!is.na(cols[k])) cols[k] else pal$primary
      lbl <- if (!is.na(pretty_rcp[k])) pretty_rcp[k] else toupper(nm)
      d <- x[[nm]]; xv <- get_x(d)
      yh <- d$yhat; lo <- d$lo; hi <- d$hi
      if (!is.null(history)) {
        hx_end <- history$x[length(history$x)]; hy_end <- history$y[length(history$y)]
        xv <- c(hx_end, xv); yh <- c(hy_end, yh); lo <- c(hy_end, lo); hi <- c(hy_end, hi)
      }
      graphics::polygon(c(xv, rev(xv)), c(lo, rev(hi)), col = grDevices::adjustcolor(col, 0.15), border = NA)
      graphics::lines(xv, yh, lwd = 2.2, col = col)
      leg_lbl <- c(leg_lbl, lbl); leg_col <- c(leg_col, col)
    }
    graphics::legend("topleft", bty = "n", lwd = 2.2, col = leg_col, legend = leg_lbl)
  }
  invisible(x)
}

.stars_r <- function(p) {
  if (!is.finite(p)) return("")
  if (p < 0.01) return("***")
  if (p < 0.05) return("**")
  if (p < 0.10) return("*")
  ""
}

#' Export Publication-Quality Regression Tables (Markdown, LaTeX, CSV, HTML)
ardlflex_export <- function(models, names = NULL, fmt = c("markdown", "latex", "csv", "html"),
                            path = NULL, title = "ARDL-Flex Estimation Results", digits = 3L) {
  fmt <- match.arg(fmt)
  mlist <- if (inherits(models, "ardlflex")) list(models) else models
  mnames <- if (!is.null(names)) names else vapply(seq_along(mlist), function(i) sprintf("(%d) %s", i, toupper(mlist[[i]]$model_type)), character(1))

  all_vars <- unique(unlist(lapply(mlist, function(m) m$all_xvars)))
  rows <- list()

  # EC Speed
  r_phi <- c("EC Speed (phi)", vapply(mlist, function(m) {
    p <- 2 * stats::pnorm(abs(m$phi / max(m$phi_se, 1e-12)), lower.tail = FALSE)
    sprintf(paste0("%.", digits, "f%s"), m$phi, .stars_r(p))
  }, character(1)))
  r_phi_se <- c("", vapply(mlist, function(m) sprintf(paste0("(%.", digits, "f)"), m$phi_se), character(1)))
  rows[[1]] <- r_phi; rows[[2]] <- r_phi_se

  for (v in all_vars) {
    rc <- c(paste0("LR: ", v), vapply(mlist, function(m) {
      k <- match(v, m$all_xvars)
      if (is.na(k)) return("")
      p <- 2 * stats::pnorm(abs(m$theta[k] / max(m$theta_se[k], 1e-12)), lower.tail = FALSE)
      sprintf(paste0("%.", digits, "f%s"), m$theta[k], .stars_r(p))
    }, character(1)))
    rs <- c("", vapply(mlist, function(m) {
      k <- match(v, m$all_xvars)
      if (is.na(k)) return("")
      sprintf(paste0("(%.", digits, "f)"), m$theta_se[k])
    }, character(1)))
    rows[[length(rows) + 1L]] <- rc
    rows[[length(rows) + 1L]] <- rs
  }

  rows[[length(rows) + 1L]] <- c("Observations", vapply(mlist, function(m) as.character(m$n_obs), character(1)))
  rows[[length(rows) + 1L]] <- c("Panels", vapply(mlist, function(m) as.character(m$n_panels), character(1)))
  rows[[length(rows) + 1L]] <- c("R-squared", vapply(mlist, function(m) sprintf(paste0("%.", digits, "f"), m$r2), character(1)))
  rows[[length(rows) + 1L]] <- c("Bounds F", vapply(mlist, function(m) sprintf("%.2f", m$bounds_F), character(1)))

  mat <- do.call(rbind, rows)
  colnames(mat) <- c("Term", mnames)
  df <- as.data.frame(mat, stringsAsFactors = FALSE)

  if (fmt == "csv") {
    out_lines <- character(0)
    tc <- textConnection("out_lines", "w", local = TRUE)
    utils::write.csv(df, tc, row.names = FALSE)
    close(tc)
    out <- paste(out_lines, collapse = "\n")
  } else if (fmt == "markdown") {
    hdr <- paste0("| ", paste(colnames(df), collapse = " | "), " |")
    sep <- paste0("| ", paste(rep("---", ncol(df)), collapse = " | "), " |")
    body <- apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
    out <- paste(c(paste0("### ", title), "", hdr, sep, body, "", "*Notes: * p<0.10, ** p<0.05, *** p<0.01.*"), collapse = "\n")
  } else if (fmt == "latex") {
    cspec <- paste0("l", strrep("c", length(mnames)))
    body <- apply(df, 1, function(r) {
      pref <- if (r[1] == "Observations") "\\midrule\n" else ""
      paste0(pref, paste(gsub("_", "\\\\_", r), collapse = " & "), " \\\\")
    })
    out <- paste(c(
      "\\begin{table}[htbp]\\centering",
      sprintf("\\caption{%s}", title),
      sprintf("\\begin{tabular}{%s}", cspec),
      "\\toprule",
      paste0(paste(colnames(df), collapse = " & "), " \\\\"),
      "\\midrule",
      body,
      "\\bottomrule",
      "\\end{tabular}",
      "\\end{table}"
    ), collapse = "\n")
  } else {
    hdr <- paste0("<tr>", paste0("<th>", colnames(df), "</th>", collapse = ""), "</tr>")
    body <- apply(df, 1, function(r) paste0("<tr>", paste0("<td>", r, "</td>", collapse = ""), "</tr>"))
    out <- paste0("<h3>", title, "</h3>\n<table>\n", hdr, "\n", paste(body, collapse = "\n"), "\n</table>\n")
  }

  if (!is.null(path)) writeLines(out, path, useBytes = TRUE)
  out
}
