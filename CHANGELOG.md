# Changelog — `ardlflex`

## v1.0.0 (2026-11-24) — Initial Production Release
**Author:** Samuel Asumadu Sarkodie, Ph.D., Ph.D. (El99Link Research and Technologies LTD, Kumasi, Ghana)

### Core Estimation Engine (`lardlflex.mlib` — 40 Compiled Mata Functions)
- Unified Time-Series (`tsset`) and Panel (`xtset`) ARDL estimation (OLS, DFE, PMG, CS-ARDL).
- Lag-Elasticity Shrinkage (`penalize()`, `alpha()`, `autopen` EBIC) with lag-decay adaptive weighting.
- Break- and Gap-Aware estimation (`breaks(date|auto)`, `breakslope`, `gapmode(skip|regime|interpolate)`).
- Exact Error-Correction Short-Run (`e(sr)`) and Long-Run (`e(theta)`) output tables + Combined LR/SR/Impact (`combined` & 3-standard `estat combined`).
- Multi-Threshold Quantile-Decomposed Nonlinear ARDL (`qdecomp()`, `nq()`, `qcuts()`) + Individual-Regime AIC/BIC Lag Selection (`lagselect()`).
- Panel Instrumental Variables (`endog()`, `iv()`, `ivlags()`, `endog_ldv`, `ivmethod(2sls|lasso)`) with First-Stage F, Wu–Hausman, and Hansen J.
- Dynamic Spatial Panel ARDL (`wmat()`, `spatial(slx|sar|sdm)`) with automatic Kelejian–Prucha spatial IVs and Panel Moran's I (`estat moran`).
- Quantile ARDL (`quantile()`), Kernel Time-Varying Parameter ARDL (`tvp`), and AICc Model Averaging (`aicavg`).

### Post-Estimation, Policy Analytics & Publication Suite
- `ardlflex_uroot`: 4 unit root tests (Gap-Safe ADF, ZA Break, Shrinkage-ADF, Panel Pesaran CIPS).
- `ardlflex_fcast`: Multi-step scenario forecasting (`hold`, `drift`, `ar`, `frame()`, `var()`) with Analytic, Bootstrap, and Conformal CIs.
- `ardlflex_cf`: Policy shocks & historical `nobreak` counterfactual simulations with Monte Carlo CIs.
- `ardlflex_rebound`, `ardlflex_spillover`, `ardlflex_displace`: Rebound/Jevons, Direct/Indirect Spillover, and Replacement/Displacement MDR engines.
- `ardlflex_estat`: `cd` (4-test battery), `moran`, `cusum`, `verify`, `bounds` (PSS/KS + bootstrap), `asymmetry`, `combined` (all 3 standards), `hausman`, `backtest`, `dm`.
- `ardlflex_plot`: 11 publication figure types + 5 journal themes (`default`, `aer`, `nature`, `econometrica`, `bw`).
- `ardlflex_export`: Single-model & multi-model side-by-side export to LaTeX (`booktabs`), Word RTF, Markdown, and CSV.
- `ardlflex.dlg`, `ardlflex_report`, `ardlflex_demo`, and Vercel static web hub + Stata package host (`index.html`, `vercel.json`).
