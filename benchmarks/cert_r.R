pkg_root <- "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex-r"
source(file.path(pkg_root, "R", "core.R"))
source(file.path(pkg_root, "R", "forecast.R"))
df <- read.csv("C:/Users/asuma/.gemini/antigravity/scratch/ardlflex/benchmarks/data/lutkepohl2.csv")
df$t <- seq_len(nrow(df))
df <- df[complete.cases(df[, c("ln_consump", "ln_inc", "ln_inv")]), ]
res <- ardlflex(df, "ln_consump", c("ln_inc", "ln_inv"), timevar = "t", lags = 1, alags = 1, vce = "ols")
fc <- ardlflex_fcast(res, steps = 6, exog = "hold", ci_method = "analytic")
se <- sqrt(diag(res$V))
keys <- c(paste0("b_", seq_along(res$b)), paste0("se_", seq_along(res$b)),
          "phi", "phi_se", "theta_1", "theta_se_1", "theta_2", "theta_se_2",
          "bounds_F", "r2", "rmse",
          paste0("fc_yhat_", 1:6), paste0("fc_se_", 1:6))
vals <- c(as.numeric(res$b), as.numeric(se),
          res$phi, res$phi_se, res$theta[1], res$theta_se[1], res$theta[2], res$theta_se[2],
          res$bounds_F, res$r2, res$rmse,
          as.numeric(fc$yhat), as.numeric(fc$se))
write.csv(data.frame(key = keys, value = sprintf("%.14f", vals)),
          "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex/benchmarks/cert_r.csv", row.names = FALSE)
