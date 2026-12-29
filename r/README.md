# `ardlflex` for R

**Flexible Unified Time-Series, Panel, Nonlinear, IV, and Spatial ARDL Econometrics**

- **Author:** Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)
- **ORCID:** [https://orcid.org/0000-0001-5035-5983](https://orcid.org/0000-0001-5035-5983)
- **Email:** `samuel.sarkodie@el99link.com`
- **Web Hub:** [https://ardlflex.el99link.com](https://ardlflex.el99link.com) | [https://azontoghost.github.io/ardlflex/](https://azontoghost.github.io/ardlflex/)
- **Repository:** [https://github.com/azontoghost/ardlflex](https://github.com/azontoghost/ardlflex)
- **Zenodo DOI:** [https://doi.org/10.5281/zenodo.24721184](https://doi.org/10.5281/zenodo.24721184)

## Features

- **Zero External Dependencies:** Built purely on base R + `stats`, `graphics`, `grDevices`, and `utils` — installs cleanly anywhere.
- **Full Feature Parity with Stata & Python:** Time-Series OLS, Panel DFE, PMG, CS-ARDL, Elastic-Net + EBIC `autopen`, gap-safe lag builder, endogenous Sup-Wald breaks, 2-regime `asymmetric` & multi-threshold `qdecomp` + `lagselect`, Panel 2SLS & Post-Lasso IV, Dynamic Spatial SLX/SAR/SDM + Kelejian–Prucha IVs + Moran's $I$, Quantile ARDL, Kernel TVP-ARDL, AICc Model Averaging, exact ECM SR/LR + 3-standard `ardlflex_combined()`, conformal/bootstrap forecasting (`ardlflex_fcast`), policy & `nobreak` counterfactuals (`ardlflex_cf`), Rebound/Spillover/Displacement policy engines, journal-themed graphics (`ardlflex_plot`), and LaTeX/Markdown/CSV/HTML table export (`ardlflex_export`).

## Installation

```r
# From CRAN (once listed):
install.packages("ardlflex")

# Or directly from the project hub (zero external dependencies):
install.packages("https://ardlflex.el99link.com/dist/ardlflex_1.0.0.tar.gz", repos = NULL, type = "source")
```

## Citation

> Sarkodie, S. A. (2026). *ardlflex: A Unified Cross-Language Suite for Regularized, Nonlinear, Instrumental-Variable, and Spatial ARDL Econometrics* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24721184

## Quick Start

```r
library(ardlflex)

res <- ardlflex(df, depvar = "y", indepvars = c("x1", "x2"),
                timevar = "t", lags = 2, alags = 1, vce = "hac")
summary(res)

# Combined LR/SR/Impact effects (all 3 standards)
comb <- ardlflex_combined(res, vars = c("x1", "x2"))
print(comb$table)

# Dynamic forecast with conformal bands
fc <- ardlflex_fcast(res, steps = 8, exog = "drift", ci_method = "conformal")
```
