# `ardlflex` — Flexible Unified Time-Series & Panel ARDL Package for Stata

`ardlflex` is a novel Stata 16+ / Mata econometric package for estimating Autoregressive Distributed Lag (ARDL) models seamlessly across **single time series** (`tsset`) and **balanced or unbalanced panels** (`xtset`), while directly solving practical real-world estimation, forecasting, and counterfactual policy-simulation challenges.

## Key Novel Contributions

1. **Lag-Elasticity Shrinkage (`penalize()`, `alpha()`, `autopen`)**
   - Coordinate-descent Elastic Net with **lag-decay adaptive weighting** ($w_l = 1 + 0.25(l - 1)$) that selectively regularizes noisy higher-order lags while leaving contemporaneous and first-lag levels unpenalized by default to preserve unbiased long-run equilibrium multipliers.
   - Includes `autopen` for automatic shrinkage tuning via Extended BIC (EBIC) and ridge-stabilized sandwich covariance estimation.
2. **Break- and Gap-Aware Estimation (`breaks()`, `breakslope`, `gapmode()`)**
   - Accepts explicit numeric breaks, Stata date literals (`2020q1`, `2020m3`), or **`breaks(auto)`** (trimmed interior Sup-Wald structural break scan).
   - Contiguous-spell Mata lag builder ensures lags never cross missing time gaps or panel boundaries, supporting `skip`, `regime` (post-gap reset indicator), and `interpolate` (linear single-gap bridging).
3. **Unified Time-Series & Panel Engine (`tsset` / `xtset`, `dfe`, `pmg`, `csa`, Panel IV)**
   - Automatically dispatches to Time-Series ARDL (OLS / Robust / Newey-West HAC), **Dynamic Fixed Effects (DFE)**, or **Pooled Mean Group (PMG)** via iterative concentrated profile Gauss-Newton estimation.
   - Supports **Cross-Sectional Averages (`csa`)** for CS-ARDL correction of unobserved common factors.
   - **Seamless Panel IV (`endog()`, `iv()`, `ivlags()`, `endog_ldv`)**: Supports external excluded instruments and gap-safe internal GMM-style lagged instruments across both **Within-2SLS / Regularized IV-DFE** and **Control-Function IV-PMG**, with automatic First-Stage F, Wu-Hausman endogeneity, and Hansen J / Sargan overidentification diagnostics.
4. **Asymmetric Partial-Sum Pass-Through (`asymmetric(varlist)`)**
   - Automatically decomposes specified regressors into positive and negative cumulative partial sums ($x_t^+, x_t^-$) to estimate distinct short-run and long-run pass-through multipliers.
5. **Dynamic Multi-Step Scenario Forecasting (`ardlflex_fcast`)**
   - Generates multi-step forecasts for both time-series and panel models with `exog(hold | drift | ar | frame(name) | var(spec))`, propagating active structural breaks and panel unit fixed effects with **analytic MA($\infty$)**, **empirical residual bootstrap**, or **distribution-free Conformal Prediction (`ci_method(conformal)`)** intervals.
6. **Dynamic Counterfactual & Policy Simulation Engine (`ardlflex_cf`)**
   - Evaluates **permanent or transitory level/% policy shocks** (`shock(x = #)`) and **historical no-break counterfactuals** (`nobreak`), reporting period-by-period treatment effects $\Delta \hat{y}_t = \hat{y}_t^{\text{cf}} - \hat{y}_t^{\text{base}}$, cumulative impacts, and parametric Monte Carlo confidence intervals drawn from $N(\hat{b}, \hat{V})$.
7. **Post-Lasso First-Stage IV (`ivmethod(lasso)`), Quantile ARDL (`quantile(#)`), Kernel TVP-ARDL (`tvp`), and AICc Model Averaging (`aicavg`)**
   - Solves many-weak-instruments proliferation in panels via Post-Lasso selection, estimates tail-specific dynamics via Quantile ARDL, traces smooth time-varying long-run elasticities via Gaussian-kernel TVP-ARDL, and hedges lag-specification uncertainty via Burnham-Anderson AICc model averaging.
8. **Built-In Diagnostics (`estat`), Publication Graphics (`ardlflex_plot`), and Table Export (`ardlflex_export`)**
   - `estat cd`, `estat asymmetry`, `estat hausman`, `estat backtest`, and `estat all`.
   - `ardlflex_plot` generates journal-ready figures (`multiplier`, `asymmetry`, `fcast` fan charts, `cf` dual-panel, `tvp`, `fit`) with direct `export()` to PDF/PNG/EPS/SVG.
   - `ardlflex_export` outputs complete 3-panel regression & diagnostics tables to LaTeX (`booktabs`), Word RTF, Markdown, or CSV.

## Package Structure

```text
ardlflex/
├── ardlflex.ado              # Main e-class estimation command & parser
├── ardlflex_p.ado            # Post-estimation predict handler (xb, residuals, lr_eq, cum_mult)
├── ardlflex_fcast.ado        # Dynamic multi-step scenario forecasting engine
├── ardlflex_cf.ado           # Counterfactual policy & no-break simulation engine
├── ardlflex_mata.mata        # Strict Mata engine (lag builder, E-Net, DFE/PMG, bootstrap, CF)
├── ardlflex_build.do         # Optional script to compile lardlflex.mlib
├── ardlflex.sthlp            # Main SMCL help file
├── ardlflex_fcast.sthlp      # Forecasting SMCL help file
├── ardlflex_cf.sthlp         # Counterfactual SMCL help file
├── ardlflex.pkg              # Stata net-install package descriptor
├── stata.toc                 # Stata repository table of contents
└── tests/
    ├── run_all_tests.do      # Master test runner
    ├── test_ts_basic.do      # Time-series ARDL, HAC SEs, predict tests
    ├── test_shrinkage.do     # Elastic-net & EBIC shrinkage tests
    ├── test_breaks_gaps.do   # Explicit/auto breaks, gap modes, asymmetry tests
    ├── test_panel_pmg_dfe.do # Unbalanced panel DFE, PMG, CS-ARDL tests
    └── test_fcast_cf.do      # Scenario forecasting & counterfactual tests
```

## Installation (Local)

In Stata:
```stata
net install ardlflex, from("C:/Users/asuma/.gemini/antigravity/scratch/ardlflex") replace
```
Or simply add the folder to your `adopath`:
```stata
adopath ++ "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex"
```
(Optional: run `do ardlflex_build.do` once to pre-compile `lardlflex.mlib` for instant startup.)

## Quick-Start Examples

```stata
* 1. Time-series ARDL with structural break, HAC SEs, forecasting & no-break counterfactual
tsset date
ardlflex y x1 x2, lags(2) alags(1 2) breaks(2020q1) gapmode(skip) vce(hac nw 4)
predict y_hat, xb
predict ect, lr_eq
predict cm_x1, cum_mult horizon(16) var(x1)
ardlflex_fcast, steps(8) exog(drift) ci_method(bootstrap) reps(500)
ardlflex_cf, nobreak horizon(8) reps(500)
ardlflex_cf, shock(x1 = 10) pct duration(3) horizon(12) reps(500)

* 2. Panel ARDL with Pooled Mean Group & Cross-Sectional Averages
xtset id period
ardlflex y x1 x2, lags(2) alags(1) pmg csa gapmode(skip)
ardlflex_fcast, steps(6) exog(hold) ci_method(analytic)
```

## Running the Unit Test Suite

```stata
cd "C:/Users/asuma/.gemini/antigravity/scratch/ardlflex/tests"
do run_all_tests.do
```

## Author

**Samuel Asumadu Sarkodie, Ph.D., Ph.D.**  
Independent Researcher  
Email: asumadusarkodiesamuel@yahoo.com

