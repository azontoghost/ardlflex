# Cross-language R verification on the same 4 published benchmark datasets
pkg_root <- "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex-r"
source(file.path(pkg_root, "R", "core.R"))
source(file.path(pkg_root, "R", "forecast.R"))
source(file.path(pkg_root, "R", "diagnostics.R"))
DATA_DIR <- "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex/benchmarks/data"

# 1. Lutkepohl (2005)
df1 <- read.csv(file.path(DATA_DIR, "lutkepohl2.csv"))
df1$t <- seq_len(nrow(df1))
df1 <- df1[complete.cases(df1[, c("ln_consump", "ln_inc", "ln_inv")]), ]
r1 <- ardlflex(df1, "ln_consump", c("ln_inc", "ln_inv"), timevar = "t", lags = 1, alags = 1, vce = "ols")
cat(sprintf("R_B1_Lutkepohl: N=%d, R2=%.4f, phi=%.4f, LR_inc=%.4f, LR_inv=%.4f, F=%.2f\n",
            r1$n_obs, r1$r2, r1$phi, r1$theta[1], r1$theta[2], r1$bounds_F))

# 2. Grunfeld (1958)
df2 <- read.csv(file.path(DATA_DIR, "grunfeld.csv"))
r2 <- ardlflex(df2, "invest", c("mvalue", "kstock"), timevar = "year", panelvar = "company", model_type = "dfe", lags = 1, alags = 0, vce = "cluster")
cat(sprintf("R_B2_Grunfeld : N=%d, R2=%.4f, phi=%.4f, LR_mv=%.4f, LR_ks=%.4f\n",
            r2$n_obs, r2$r2, r2$phi, r2$theta[1], r2$theta[2]))

# 3. Arellano & Bond (1991)
df3 <- read.csv(file.path(DATA_DIR, "abdata.csv"))
df3 <- df3[complete.cases(df3[, c("id", "year", "n", "w", "k", "ys")]), ]
r3 <- ardlflex(df3, "n", c("w", "k", "ys"), timevar = "year", panelvar = "id", model_type = "dfe", lags = 1, alags = 0,
               endog = "w", ivlags = c(1, 2), ivmethod = "2sls", vce = "cluster")
cat(sprintf("R_B3_AB1991   : N=%d, G=%d, L1n=%.4f, w=%.4f, k=%.4f, ys=%.4f, FS_F=%.2f\n",
            r3$n_obs, r3$n_panels, r3$b[1], r3$b[2], r3$b[3], r3$b[4], r3$iv_stats$iv_F))

# 4. Harvey & Durbin (1986)
df4 <- read.csv(file.path(DATA_DIR, "seatbelts.csv"))
df4$ln_dk <- log(df4$DriversKilled); df4$ln_kms <- log(df4$kms); df4$ln_pp <- log(df4$PetrolPrice)
r4 <- ardlflex(df4, "ln_dk", c("ln_kms", "ln_pp"), timevar = "t", lags = 1, alags = 1, breaks = 170, vce = "hac")
brk_i <- match("brk_1", r4$colnames)
cat(sprintf("R_B4_Seatbelts: N=%d, phi=%.4f, brk_1=%.4f (%.1f%%), LR_brk=%.4f (%.1f%%)\n",
            r4$n_obs, r4$phi, r4$b[brk_i], 100*(exp(r4$b[brk_i])-1), r4$b[brk_i]/(-r4$phi), 100*(exp(r4$b[brk_i]/(-r4$phi))-1)))
