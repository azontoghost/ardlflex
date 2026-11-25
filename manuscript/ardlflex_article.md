# `ardlflex`: A Unified Framework for Regularized, Break-Aware, Nonlinear, Instrumental-Variable, and Spatial ARDL Modeling Across Stata, Python, and R

**Samuel Asumadu Sarkodie, Ph.D., Ph.D.**  
*Independent Researcher*  
*ORCID:* [https://orcid.org/0000-0001-5035-5983](https://orcid.org/0000-0001-5035-5983)  
*Correspondence:* `asumadusarkodiesamuel@yahoo.com`  
*Software Distribution & Documentation:* [https://ardlflex.vercel.app](https://ardlflex.vercel.app)

---

## Abstract

Autoregressive Distributed Lag (ARDL) and equilibrium correction models (ECMs) are among the most widely used empirical frameworks in macroeconomics, energy economics, finance, and regional science due to their ability to jointly estimate short-run dynamics and long-run cointegrating relationships under mixed $I(0)/I(1)$ integration orders. Despite their popularity, applied researchers face severe software fragmentation: time-series bounds testing, heterogeneous panel estimation (DFE, PMG, CS-ARDL), nonlinear partial-sum decompositions, high-dimensional lag regularization, structural break detection, panel instrumental variables, spatial spillovers, distribution-free forecasting, and policy transmission diagnostics are scattered across incompatible packages and programming languages. This paper introduces `ardlflex`, a unified, open-source computational econometric suite implemented with full methodological parity across **Stata 16+ (compiled Mata)**, **Python 3.9+**, and **R 4.x (zero external dependencies)**. `ardlflex` integrates (i) lag-elasticity shrinkage via coordinate-descent Elastic Net with Extended Bayesian Information Criterion (EBIC) auto-tuning; (ii) gap-safe lag construction and endogenous Sup-Wald structural break scanning; (iii) multi-threshold quantile-decomposed nonlinear ARDL with per-regime AIC/BIC lag selection, Quantile ARDL, Kernel Time-Varying Parameter ARDL, and $\text{AIC}_c$ model averaging; (iv) Panel 2SLS and Post-Lasso IV estimation alongside Dynamic Spatial Panel ARDL (SLX, SAR, SDM) with automated Kelejian–Prucha spatial instruments and Panel Moran's $I$; (v) exact ECM short-run and long-run inference paired with a three-standard combined-effects framework (Joint Wald $\chi^2$, Net Sum, and 1-SD Standardized); and (vi) dynamic conformal/bootstrap forecasting, policy counterfactuals, and dedicated engines for Rebound/Jevons, Spillover, and Displacement analysis. All three implementations pass 30/30 automated Monte Carlo and unit verification suites across Stata 17.0 MP, Python 3.10.8, and R 4.5.2.

**Keywords:** Autoregressive Distributed Lag (ARDL); Error-Correction Model; Panel Econometrics; Spatial Durbin Model; Nonlinear Quantile Decomposition; Elastic Net; Conformal Forecasting; Stata; Python; R.  
**JEL Classification:** C13, C22, C23, C31, C52, C87, Q43.

---

## 1. Introduction

Since the seminal bounds-testing framework of Pesaran, Shin, and Smith (2001), the Autoregressive Distributed Lag (ARDL) model and its error-correction representation have become foundational workhorses in applied time-series and panel econometrics. By permitting consistent estimation of long-run level relationships regardless of whether regressors are stationary $I(0)$, integrated of order one $I(1)$, or mutually cointegrated, ARDL avoids the pre-testing fragility associated with purely $I(1)$ cointegration frameworks. Subsequent theoretical advances extended the ARDL paradigm to heterogeneous dynamic panels via Pooled Mean Group (PMG) estimation (Pesaran, Shin, & Smith, 1999), cross-sectionally augmented ARDL (CS-ARDL) under unobserved common factors (Chudik & Pesaran, 2015), asymmetric nonlinear partial-sum decompositions (NARDL; Shin, Yu, & Greenwood-Nimmo, 2014), quantile cointegration (QARDL; Cho, Kim, & Shin, 2015), and refined response-surface bounds critical values (Kripfganz & Schneider, 2020, 2023).

Nevertheless, a persistent gap exists between modern econometric theory and practical software tooling. Applied empirical workflows routinely confront six interconnected challenges that existing single-purpose packages address only in isolation:

1. **Lag Proliferation and Overfitting:** In moderate samples ($T \in [30, 150]$) with multiple regressors or nonlinear regime splits, unrestricted distributed lags rapidly exhaust degrees of freedom and inflate variance.
2. **Irregular Sampling, Gaps, and Structural Breaks:** Real-world macro, energy, and regional panels frequently contain missing periods and regime shifts; naive lag operators silently difference across non-consecutive timestamps or confound structural breaks with persistence.
3. **Endogeneity and Spatial Interdependence in Dynamic Panels:** Regressors and spatially lagged outcomes ($W y_{it}$) are rarely strictly exogenous, yet standard panel ARDL implementations omit internal/external instrumental variables, Post-Lasso first-stage selection, and Kelejian–Prucha spatial IVs.
4. **Ambiguity in Combined Multi-Regressor Inference:** Policy interventions frequently move multiple covariates simultaneously. Simply summing estimated elasticities can mask offsetting signs or combine incommensurable measurement units without appropriate joint Wald or standardized-effect diagnostics.
5. **Fragile Forecast Uncertainty and Counterfactual Evaluation:** Parametric forecast intervals rely heavily on Gaussian i.i.d. innovation assumptions, whereas applied policy research increasingly demands distribution-free conformal prediction intervals and dynamic "no-break" or shock counterfactuals.
6. **Cross-Language Reproducibility Barriers:** Empirical teams often collaborate across Stata, Python, and R, yet translating a complex nonlinear, IV, or spatial ARDL workflow between ecosystems typically yields divergent numerical conventions and post-estimation definitions.

To bridge these gaps, this paper presents **`ardlflex`** (Version 1.0.0), a unified econometric software suite engineered from first principles with exact methodological parity across **Stata 16+ / Mata**, **Python 3.9+**, and **R 4.x**. Rather than wrapping disparate third-party routines, `ardlflex` implements a cohesive mathematical architecture spanning pre-estimation unit root testing, unified time-series and panel estimation, regularization, nonlinear decomposition, instrumental variables, spatial econometrics, forecasting, counterfactual simulation, policy transmission diagnostics, journal-themed visualization, and publication-ready table export.

---

## 2. Econometric Methodology and Mathematical Foundations

### 2.1 Unified Time-Series and Panel ARDL / ECM Representation

For a panel of cross-sectional units $i = 1, \dots, N$ (reducing to a single time series when $N = 1$) observed over time periods $t = 1, \dots, T_i$, `ardlflex` estimates the general $\text{ARDL}(p, q_1, \dots, q_K)$ specification:

$$
y_{it} = \alpha_i + \sum_{j=1}^{p} \lambda_j y_{i,t-j} + \sum_{k=1}^{K} \sum_{\ell=0}^{q_k} \delta_{k\ell} x_{k,i,t-\ell} + \boldsymbol{\gamma}' \mathbf{d}_{it} + \varepsilon_{it},
$$

where $\alpha_i$ denotes unit-specific fixed effects (or a scalar intercept $\alpha$ when $N=1$), $\mathbf{d}_{it}$ captures optional structural break dummies, slope-break interactions, gap-reset indicators, or cross-sectional averages $(\bar{y}_t, \bar{\mathbf{x}}_t)$ in CS-ARDL (Chudik & Pesaran, 2015), and $\varepsilon_{it}$ is an idiosyncratic disturbance.

Subtracting $y_{i,t-1}$ from both sides yields the exact Error-Correction Model (ECM) representation:

$$
\Delta y_{it} = \alpha_i + \phi \left( y_{i,t-1} - \sum_{k=1}^{K} \theta_k x_{k,i,t-1} \right) + \sum_{j=1}^{p-1} \psi_j \Delta y_{i,t-j} + \sum_{k=1}^{K} \delta_{k0} \Delta x_{k,it} + \sum_{k=1}^{K} \sum_{\ell=1}^{q_k-1} \omega_{k\ell} \Delta x_{k,i,t-\ell} + \boldsymbol{\gamma}' \mathbf{d}_{it} + \varepsilon_{it},
$$

where the exact algebraic mapping from levels to ECM parameters is:
- **Error-correction (speed of adjustment) coefficient:** $\phi = \sum_{j=1}^{p} \lambda_j - 1$, with adjustment half-life $h_{1/2} = -\ln(2) / \ln(1 + \phi)$ for $\phi \in (-1, 0)$ and autoregressive stability verified via the companion-matrix spectral radius $\rho(\mathbf{F}) < 1$.
- **Long-run equilibrium multipliers:** $\theta_k = -\left(\sum_{\ell=0}^{q_k} \delta_{k\ell}\right) / \phi$ for $k = 1, \dots, K$.
- **Exact short-run dynamics:** $\psi_j = -\sum_{m=j+1}^{p} \lambda_m$ ($j=1,\dots,p-1$), impact multiplier $\delta_{k0}$, and lagged short-run differences $\omega_{k\ell} = -\sum_{m=\ell+1}^{q_k} \delta_{km}$ ($\ell=1,\dots,q_k-1$).

Standard errors for $\hat{\phi}$, $\hat{\theta}_k$, $\hat{\psi}_j$, and $\hat{\omega}_{k\ell}$ are computed analytically via the multivariate Delta method using the estimated parameter covariance matrix $\widehat{\mathbf{V}}$ (supporting conventional OLS, Huber–White robust, Newey–West HAC, and unit-clustered VCEs). For panel data, `ardlflex` supports Dynamic Fixed Effects (DFE), Pooled Mean Group / Mean Group (PMG; Pesaran et al., 1999), and Cross-Sectionally Augmented ARDL (CS-ARDL; Chudik & Pesaran, 2015). Existence of a long-run level relationship is evaluated via the Pesaran–Shin–Smith (2001) and Kripfganz–Schneider (2020) bounds Wald $F$-statistic on $H_0: \phi = 0 \cap \sum_{\ell=0}^{q_k} \delta_{k\ell} = 0\ \forall k$, augmented with optional residual-bootstrap $p$-values.

### 2.2 Lag-Elasticity Shrinkage via Adaptive Elastic Net and EBIC

To mitigate lag overfitting in finite samples without distorting contemporaneous or long-run equilibrium estimates, `ardlflex` implements a coordinate-descent Elastic Net estimator (Zou & Hastie, 2005) with lag-decay adaptive penalty weights:

$$
\hat{\boldsymbol{\beta}}_{\text{EN}} = \arg\min_{\boldsymbol{\beta}} \left\{ \frac{1}{2n} \left\| \mathbf{y} - \mathbf{X}\boldsymbol{\beta} \right\|_2^2 + \lambda \sum_{r} w_r \left[ \alpha |\beta_r| + \frac{1-\alpha}{2} \beta_r^2 \right] \right\},
$$

where $\alpha \in [0,1]$ balances $L_1$ sparsity and $L_2$ ridge stabilization. By default (`pen_all = FALSE`), contemporaneous terms ($l=0$), lag-1 terms, break indicators, and constants receive $w_r = 0$ (unpenalized), while higher-order lags $l \ge 2$ receive monotonically increasing weights $w_r = 1 + 0.25(l - 1)$. When `autopen` is enabled, $\lambda$ is selected automatically over a data-scaled grid by minimizing the Extended Bayesian Information Criterion (EBIC; Chen & Chen, 2008):

$$
\text{EBIC}(\lambda) = n \ln\left(\frac{\text{RSS}(\lambda)}{n}\right) + \text{df}(\lambda)\ln(n) + 0.5\,\text{df}(\lambda)\ln(p_{\text{col}}),
$$

which controls false-discovery lag selection in high-dimensional parameter spaces.

### 2.3 Gap-Safe Lag Construction and Structural Break Detection

Before forming any lag or first difference, `ardlflex` partitions each unit's timeline into contiguous spells defined by $|(t_i - t_{i-1}) - \Delta t| \le 10^{-8}$. Three gap-handling modes are provided:
- `skip` (default): prevents lagging across non-consecutive timestamps, eliminating silent gap distortion;
- `regime`: retains post-gap spell re-entries while augmenting the design matrix with a `gap_reset` level shift;
- `interpolate`: performs interior linear interpolation across isolated missing observations prior to lag construction.

For structural breaks, users may specify explicit break dates or invoke `breaks="auto"`, which executes an endogenous Andrews (1993) Sup-Wald scan across the central 70% trimming interval $[0.15T, 0.85T]$, selecting the break date $\hat{\tau}$ maximizing the break-$F$ statistic, with optional slope-break interactions (`breakslope`). Prior to estimation, pre-testing for integration order $I(0)/I(1)$ (and ruling out $I(2)$ series) is supported by a unified gap-safe unit root battery (`uroot`) combining gap-safe ADF, endogenous single-break Zivot–Andrews tests (Zivot & Andrews, 1992), Elastic-Net regularized ADF, and cross-sectionally augmented panel CIPS tests (Pesaran, 2007).

### 2.4 Nonlinear Quantile Decomposition, QARDL, TVP-ARDL, and $\text{AIC}_c$ Averaging

Beyond standard two-regime asymmetric NARDL ($x_{it}^+, x_{it}^-$; Shin et al., 2014), `ardlflex` introduces multi-threshold **Quantile-Decomposed ARDL (`qdecomp`)**. For any designated regressor $x_{it}$, first differences $\Delta x_{it}$ are partitioned into $R$ mutually exclusive regimes bounded by empirical quantiles (e.g., quartiles `nq=4`, quintiles `nq=5`, or custom `qcuts`):

$$
x_{it}^{(r)} = \sum_{s=1}^{t} \Delta x_{is} \cdot \mathbf{1}\!\left(\tau_{r-1} \le \Delta x_{is} < \tau_r\right), \quad r = 1, \dots, R.
$$

Each regime component $x_{it}^{(r)}$ can receive its own automatically selected lag length $q_r \in \{0,\dots,q_{\max}\}$ via `lagselect="aic"` or `"bic"`, followed by joint and pairwise Long-Run and Short-Run Symmetry Wald tests and elasticity ratios ($\hat{\theta}_r / \hat{\theta}_s$).

In addition, `ardlflex` natively provides:
- **Quantile ARDL (`quantile`):** Check-loss minimization at arbitrary conditional quantiles $\tau \in (0,1)$ via iteratively reweighted least squares (IRLS), following Cho et al. (2015).
- **Kernel Time-Varying Parameter ARDL (`tvp`):** Local-linear Gaussian kernel-weighted estimation tracing smooth time-varying long-run elasticities $\hat{\theta}_k(t)$.
- **$\text{AIC}_c$ Model Averaging (`aicavg`):** Smooth Akaike-weighted parameter combination across candidate lag orders using finite-sample corrected $\text{AIC}_c$ weights $w_m \propto \exp(-\frac{1}{2}\Delta \text{AIC}_{c,m})$ (Burnham & Anderson, 2002).

### 2.5 Panel Instrumental Variables and Dynamic Spatial Panel ARDL

When regressors are endogenous, `ardlflex` estimates within-transformed Panel 2SLS (`ivmethod="2sls"`) or **Post-Lasso IV** (`ivmethod="lasso"`), where an EBIC-tuned $L_1$ first stage screens optimal instruments from a potentially high-dimensional pool of external (`iv`) and internal lagged (`ivlags`) instruments prior to second-stage estimation (Belloni, Chen, Chernozhukov, & Hansen, 2012). Diagnostic output automatically reports the first-stage $F$-statistic, Wu–Hausman endogeneity test, and Hansen $J$ overidentification test.

For spatially interdependent panels with a row-normalized $N \times N$ spatial weight matrix $\mathbf{W}$ ($w_{ii} = 0$, $\sum_j w_{ij} = 1$), `ardlflex` supports three dynamic spatial specifications:
- **SLX (Spatial Lag of X):** augments $\mathbf{X}_{it}$ with $\mathbf{W}\mathbf{X}_{it}$;
- **SAR (Spatial Autoregressive):** adds the endogenous contemporaneous spatial lag $\rho \mathbf{W} y_{it}$;
- **SDM (Spatial Durbin Model):** includes both $\rho \mathbf{W} y_{it}$ and $\mathbf{W}\mathbf{X}_{it}$.

To eliminate simultaneity bias in $\mathbf{W} y_{it}$ under SAR and SDM, `ardlflex` automatically constructs Kelejian–Prucha (1998) spatial instruments $(\mathbf{W}\mathbf{X}_{it}, \mathbf{W}^2\mathbf{X}_{it}, \mathbf{W}^3\mathbf{X}_{it})$ period-by-period (accommodating unbalanced panels) and validates residual spatial independence via Panel Moran's $I$ alongside a four-test cross-sectional dependence (CD) battery: Pesaran CD (Pesaran, 2021), bias-adjusted $\text{LM}_{\text{adj}}$ (Pesaran, Ullah, & Yamagata, 2008), power-enhanced $\text{CD}_{w+}$ (Juodis & Reese, 2022), and the cross-sectional dependence exponent $\hat{\alpha}$ (Bailey, Kapetanios, & Pesaran, 2016).

### 2.6 Three-Standard Combined Effects Inference

When evaluating the joint effect of a subset of regressors $\mathcal{S} \subseteq \{1, \dots, K\}$ (with $|\mathcal{S}| = m$) on long-run equilibrium ($\boldsymbol{\theta}_{\mathcal{S}}$), cumulative short-run ($\mathbf{s}_{\mathcal{S}}$), or impact ($\boldsymbol{\delta}_{0,\mathcal{S}}$) margins, relying on a single scalar sum can be econometrically misleading if covariates carry opposing signs or different units. Accordingly, `ardlflex` reports **all three econometric standards simultaneously** using the exact Delta-method Jacobian $\mathbf{J}_{\mathcal{S}}$ and sub-covariance $\widehat{\mathbf{V}}_{\mathcal{S}} = \mathbf{J}_{\mathcal{S}} \widehat{\mathbf{V}} \mathbf{J}_{\mathcal{S}}'$:

1. **Joint Wald Test (Scale-Invariant, Immune to Sign Cancellation):**
   $$W_{\mathcal{S}} = \hat{\boldsymbol{\eta}}_{\mathcal{S}}' \widehat{\mathbf{V}}_{\mathcal{S}}^{-1} \hat{\boldsymbol{\eta}}_{\mathcal{S}} \sim \chi^2(m).$$
2. **Net Sum Effect (Exact for Log–Log or Common-Unit Elasticities):**
   $$\hat{\eta}_{\text{net}} = \mathbf{1}_m' \hat{\boldsymbol{\eta}}_{\mathcal{S}}, \qquad \text{SE}(\hat{\eta}_{\text{net}}) = \sqrt{\mathbf{1}_m' \widehat{\mathbf{V}}_{\mathcal{S}} \mathbf{1}_m}.$$
3. **1-SD Standardized (or Custom-Weighted) Combined Effect (Valid for Mixed Units):**
   $$\hat{\eta}_{\text{std}} = \mathbf{w}' \hat{\boldsymbol{\eta}}_{\mathcal{S}}, \qquad \text{SE}(\hat{\eta}_{\text{std}}) = \sqrt{\mathbf{w}' \widehat{\mathbf{V}}_{\mathcal{S}} \mathbf{w}},$$
   where $w_k = \hat{\sigma}_{x_k}$ by default or user-supplied policy weights.

### 2.7 Dynamic Forecasting, Counterfactuals, and Policy Transmission Engines

- **Multi-Step Forecasting (`fcast`):** Recursively simulates $h = 1, \dots, H$ steps under `hold`, `drift`, `ar`, or user-defined exogenous scenarios, offering three prediction-interval methods: (a) Analytic $\text{MA}(\infty)$ recursion $\hat{\sigma}\sqrt{\sum_{s=0}^{h-1}\psi_s^2}$, (b) Residual Bootstrap, and (c) **Distribution-Free Conformal Prediction** (Lei et al., 2018), calibrated to the finite-sample $\lceil (1-\alpha)(n+1) \rceil / n$ quantile of absolute residuals scaled by the dynamic impulse propagation norm.
- **Dynamic Counterfactuals (`cf`):** Computes baseline vs. counterfactual paths and Monte Carlo parameter-uncertainty confidence bands for permanent/transitory level or percentage shocks as well as historical `nobreak` counterfactuals shutting off estimated structural breaks.
- **Policy Transmission Engines:** Built-in dynamic cumulative multiplier trajectories for:
  - *Rebound / Jevons Paradox (`rebound`):* $R(h) = 1 - \hat{\theta}(h)/\eta_{\text{eng}}$ (Sorrell, Dimitropoulos, & Sommerville, 2009), classifying Super-Conservation ($R<0\%$), Partial Rebound ($0\% \le R < 100\%$), and Backfire ($R \ge 100\%$);
  - *Direct vs. Indirect Spillover (`spillover`):* decomposes total multipliers into direct, indirect (e.g., $\mathbf{W}\mathbf{X}$), and indirect share (%);
  - *Marginal Displacement Ratio (`displace`):* quantifies clean-to-incumbent replacement (York, 2012), distinguishing Full/Over-Displacement ($\text{MDR} \le -1$), Partial Displacement ($-1 < \text{MDR} < 0$), and Additive Lock-in ($\text{MDR} \ge 0$).

---

## 3. Software Architecture and Cross-Language Parity

`ardlflex` is distributed as three idiomatic, self-contained packages sharing identical mathematical definitions and naming conventions:

1. **Stata 16+ / Mata (`ardlflex`):** 40 compiled Mata functions (`lardlflex.mlib`) compiled under `matastrict on`, 14 `.ado` commands, a native GUI dialog (`ardlflex.dlg`), 10 SMCL help files, and one-line direct installation via `net install ardlflex, from("https://ardlflex.vercel.app") replace`.
2. **Python 3.9+ (`ardlflex-python`):** Modular package (`core.py`, `forecast.py`, `diagnostics.py`, `plotting.py`) depending only on standard scientific Python libraries (`numpy`, `scipy`, `pandas`, `matplotlib`).
3. **R 4.x (`ardlflex-r`):** CRAN-ready S3 package (`R/core.R`, `R/forecast.R`, `R/diagnostics.R`, `R/plotting.R`) built purely on base R (`stats`, `graphics`, `grDevices`, `utils`) with **zero external package dependencies**.

### Table 1. Feature Comparison Against Existing ARDL Implementations

| Capability | `ardl` (Stata; Kripfganz & Schneider, 2023) | `xtpmg` / `xtdcce2` (Stata) | `nardl` / `dLagM` (R) | **`ardlflex` (Stata, Python, R)** |
| :--- | :---: | :---: | :---: | :---: |
| Time-Series ARDL & Exact ECM (LR + SR) | Yes | No | Partial | **Yes** |
| Panel DFE, PMG & CS-ARDL | No | Yes | No | **Yes** |
| Elastic-Net Lag Shrinkage + EBIC `autopen` | No | No | No | **Yes** |
| Gap-Safe Lags & Endogenous Sup-Wald Breaks | No | No | No | **Yes** |
| Multi-Threshold `qdecomp` + Per-Regime Lags | No | No | 2-Regime Only | **Yes** |
| Quantile ARDL, Kernel TVP & $\text{AIC}_c$ Averaging | No | No | No | **Yes** |
| Panel 2SLS & Post-Lasso IV Diagnostics | No | No | No | **Yes** |
| Dynamic Spatial Panel (SLX/SAR/SDM + KP-IVs) | No | No | No | **Yes** |
| 3-Standard Combined Effects (Wald/Net/1-SD) | No | No | No | **Yes** |
| Conformal Forecasting & `nobreak` Counterfactuals | No | No | No | **Yes** |
| Rebound, Spillover & Displacement Modules | No | No | No | **Yes** |
| Unified Stata + Python + R Parity | Stata Only | Stata Only | R Only | **All 3** |

---

## 4. Applied Cross-Language Workflows

To illustrate API consistency across ecosystems, the following concise workflows demonstrate Dynamic Spatial Durbin Panel ARDL estimation with Kelejian–Prucha spatial IVs, Panel Moran's $I$, 4-test CD diagnostics, 3-standard combined effects, conformal forecasting, and LaTeX table export.

### 4.1 Stata
```stata
xtset region year
ardlflex_uroot co2 gdp renewables, lags(2)
ardlflex co2 gdp renewables, lags(1) alags(1) dfe ///
    wmat(W_contiguity) spatial(sdm) vce(cluster region)
estat moran
estat cd
estat combined gdp renewables
ardlflex_fcast, steps(8) exog(drift) ci_method(conformal)
ardlflex_plot, type(spillover) var(renewables) style(aer) export("fig_spill.pdf, replace")
ardlflex_export using "Table1.tex", title("Spatial Durbin Panel ARDL") replace
```

### 4.2 Python
```python
import ardlflex as af

ur  = af.uroot(df, "co2", time="year", panel="region", method="cips")
res = af.ARDLFlex("co2", ["gdp", "renewables"], timevar="year", panelvar="region",
                  model_type="dfe", lags=1, alags=1, wmat=W_contiguity,
                  spatial="sdm", vce="cluster").fit(df)
mor = af.moran_test(res)
cd  = af.cd_test(res)
cmb = af.combined_effects(res, vars=["gdp", "renewables"])
fc  = af.forecast(res, steps=8, exog="drift", ci_method="conformal")
spi = af.spillover_effect(res, "renewables", "_ardl_wx_renewables", horizon=10)
af.plot_spillover(spi, theme="aer", save="fig_spill.pdf")
af.export_table(res, fmt="latex", path="Table1.tex", title="Spatial Durbin Panel ARDL")
```

### 4.3 R
```r
library(ardlflex)

ur  <- ardlflex_uroot(df, "co2", timevar = "year", panelvar = "region", method = "cips")
res <- ardlflex(df, "co2", c("gdp", "renewables"), timevar = "year", panelvar = "region",
                model_type = "dfe", lags = 1, alags = 1, wmat = W_contiguity,
                spatial = "sdm", vce = "cluster")
mor <- ardlflex_moran(res)
cd  <- ardlflex_cd(res)
cmb <- ardlflex_combined(res, vars = c("gdp", "renewables"))
fc  <- ardlflex_fcast(res, steps = 8, exog = "drift", ci_method = "conformal")
spi <- ardlflex_spillover(res, "renewables", "_ardl_wx_renewables", horizon = 10)
ardlflex_plot(spi, "spillover", theme = "aer", save = "fig_spill.pdf")
ardlflex_export(res, fmt = "latex", path = "Table1.tex", title = "Spatial Durbin Panel ARDL")
```

---

## 5. Computational Verification and Validation

All three implementations were validated against a standardized 10-suite Monte Carlo and functional test battery covering synthetic Data Generating Processes (DGPs) with known true parameters, structural breaks, missing-period gaps, endogenous regressors, and ring-contiguity spatial weight matrices.

### Table 2. Automated Verification Summary Across Environments

| Test Suite | Econometric Scope Validated | Stata 17.0 MP | Python 3.10.8 | R 4.5.2 |
| :--- | :--- | :---: | :---: | :---: |
| Suite 1 | Time-Series ARDL, Exact ECM (LR + SR), 3-Standard Combined Effects, `predict` | PASS | PASS | PASS |
| Suite 2 | Elastic-Net Shrinkage, EBIC `autopen`, Gap Detection (`skip`), Sup-Wald Auto Break | PASS | PASS | PASS |
| Suite 3 | Multi-Threshold `qdecomp` ($R=3,4$), Per-Regime BIC `lagselect`, Symmetry Wald | PASS | PASS | PASS |
| Suite 4 | Panel DFE, PMG, CS-ARDL & 4-Test CD Battery (CD, $\text{LM}_{\text{adj}}$, $\text{CD}_{w+}$, $\hat{\alpha}$) | PASS | PASS | PASS |
| Suite 5 | Panel IV (2SLS & Post-Lasso IV), First-Stage $F$, Wu–Hausman, Hansen $J$ | PASS | PASS | PASS |
| Suite 6 | Dynamic Spatial Panel ARDL (SLX, SAR, SDM), Kelejian–Prucha IVs, Panel Moran's $I$ | PASS | PASS | PASS |
| Suite 7 | Quantile ARDL ($\tau=0.5$), Kernel TVP-ARDL, $\text{AIC}_c$ Model Averaging ($\sum w_m = 1$) | PASS | PASS | PASS |
| Suite 8 | Dynamic Forecasts (`analytic`, `bootstrap`, `conformal`) & Counterfactuals (`shock`, `nobreak`) | PASS | PASS | PASS |
| Suite 9 | Unit Roots (ADF, ZA, ENET-ADF, CIPS), Bounds, Verify (AR1/ARCH1/JB/RESET), CUSUM, Rebound/Spillover/MDR | PASS | PASS | PASS |
| Suite 10 | Publication Graphics (Journal Themes, PNG/PDF) & Multi-Model Export (LaTeX/MD/CSV/HTML) | PASS | PASS | PASS |
| **Total** | **Full End-to-End Parity** | **10/10** | **10/10** | **10/10** |

---

## 6. Discussion, Limitations, and Future Extensions

`ardlflex` demonstrates that advanced dynamic time-series, panel, nonlinear, instrumental-variable, and spatial econometric methods can coexist inside a single, transparent, and dependency-light codebase across Stata, Python, and R. By enforcing gap-safe spell indexing, exact ECM short-run/long-run reparameterizations, and three-standard combined-effects reporting by default, the package directly addresses common empirical pitfalls that frequently undermine reproducibility in applied economics.

Several avenues remain open for future releases (v1.1+):
1. **Dynamic Spatial Panel Maximum Likelihood (QML) and Time-Varying $\mathbf{W}_t$:** Extending the current Kelejian–Prucha IV estimator for SAR/SDM to quasi-maximum likelihood and period-specific spatial weight matrices.
2. **Multiple Endogenous Structural Breaks:** Generalizing the single-break Andrews Sup-Wald scan to sequential Bai–Perron multi-break estimation inside nonlinear and panel ARDL specifications.
3. **Bayesian Shrinkage Priors:** Complementing frequentist Elastic-Net lag decay with Minnesota-style hierarchical Bayesian shrinkage for small-$T$ macroeconomic panels.

---

## 7. Conclusion

This article introduced `ardlflex`, a comprehensive computational econometric suite for unified time-series, panel, nonlinear, instrumental-variable, and spatial ARDL modeling implemented with full parity across Stata, Python, and R. By integrating regularized lag selection, gap- and break-aware estimation, quantile partial-sum decompositions, Post-Lasso Panel IV, Kelejian–Prucha spatial panel dynamics, three-standard combined effects, conformal forecasting, counterfactual simulation, and policy transmission diagnostics into one coherent ecosystem, `ardlflex` lowers the barrier to rigorous, transparent, and reproducible dynamic econometric research.

---

## Declarations

- **Software Availability:** Source code, compiled Stata Mata libraries, interactive command builder, and documentation are publicly hosted at [https://ardlflex.vercel.app](https://ardlflex.vercel.app) under the MIT License.
- **Competing Interests:** The author declares no competing financial or non-financial interests.
- **Funding:** This research received no specific grant from funding agencies in the public, commercial, or not-for-profit sectors.

---

## References (Verified & Validated)

1. Andrews, D. W. K. (1993). Tests for parameter instability and structural change with unknown change point. *Econometrica*, 61(4), 821–856. https://doi.org/10.2307/2951764
2. Bailey, N., Kapetanios, G., & Pesaran, M. H. (2016). Exponent of cross-sectional dependence: Estimation and inference. *Journal of Applied Econometrics*, 31(6), 929–960. https://doi.org/10.1002/jae.2476
3. Belloni, A., Chen, D., Chernozhukov, V., & Hansen, C. (2012). Sparse models and methods for optimal instruments with an application to eminent domain. *Econometrica*, 80(6), 2369–2429. https://doi.org/10.3982/ECTA9626
4. Burnham, K. P., & Anderson, D. R. (2002). *Model selection and multimodel inference: A practical information-theoretic approach* (2nd ed.). Springer-Verlag. https://doi.org/10.1007/b97636
5. Chen, J., & Chen, Z. (2008). Extended Bayesian information criteria for model selection with large model spaces. *Biometrika*, 95(3), 759–771. https://doi.org/10.1093/biomet/asn034
6. Cho, J. S., Kim, T.-H., & Shin, Y. (2015). Quantile cointegration in the autoregressive distributed-lag modeling framework. *Journal of Econometrics*, 188(1), 281–300. https://doi.org/10.1016/j.jeconom.2015.05.003
7. Chudik, A., & Pesaran, M. H. (2015). Common correlated effects estimation of heterogeneous dynamic panel data models with weakly exogenous regressors. *Journal of Econometrics*, 188(2), 393–420. https://doi.org/10.1016/j.jeconom.2015.03.007
8. Juodis, A., & Reese, S. (2022). The incidental parameters problem in testing for remaining cross-section correlation. *Journal of Business & Economic Statistics*, 40(3), 1191–1203. https://doi.org/10.1080/07350015.2021.1906687
9. Kelejian, H. H., & Prucha, I. R. (1998). A generalized spatial two-stage least squares procedure for estimating a spatial autoregressive model with autoregressive disturbances. *The Journal of Real Estate Finance and Economics*, 17(1), 99–121. https://doi.org/10.1023/A:1007707430416
10. Kripfganz, S., & Schneider, D. C. (2020). Response surface regressions for critical value bounds and approximate *p*-values in equilibrium correction models. *Oxford Bulletin of Economics and Statistics*, 82(6), 1456–1481. https://doi.org/10.1111/obes.12377
11. Kripfganz, S., & Schneider, D. C. (2023). `ardl`: Estimating autoregressive distributed lag and equilibrium correction models. *The Stata Journal*, 23(4), 983–1019. https://doi.org/10.1177/1536867X231212434
12. Lei, J., G'Sell, M., Rinaldo, A., Tibshirani, R. J., & Wasserman, L. (2018). Distribution-free predictive inference for regression. *Journal of the American Statistical Association*, 113(523), 1094–1111. https://doi.org/10.1080/01621459.2017.1307116
13. Pesaran, M. H. (2007). A simple panel unit root test in the presence of cross-section dependence. *Journal of Applied Econometrics*, 22(2), 265–312. https://doi.org/10.1002/jae.951
14. Pesaran, M. H. (2021). General diagnostic tests for cross-sectional dependence in panels. *Empirical Economics*, 60(1), 13–50. https://doi.org/10.1007/s00181-020-01875-7
15. Pesaran, M. H., Shin, Y., & Smith, R. P. (1999). Pooled mean group estimation of dynamic heterogeneous panels. *Journal of the American Statistical Association*, 94(446), 621–634. https://doi.org/10.1080/01621459.1999.10474156
16. Pesaran, M. H., Shin, Y., & Smith, R. J. (2001). Bounds testing approaches to the analysis of level relationships. *Journal of Applied Econometrics*, 16(3), 289–326. https://doi.org/10.1002/jae.616
17. Pesaran, M. H., Ullah, A., & Yamagata, T. (2008). A bias-adjusted LM test of error cross-section independence. *The Econometrics Journal*, 11(1), 105–127. https://doi.org/10.1111/j.1368-423X.2007.00227.x
18. Shin, Y., Yu, B., & Greenwood-Nimmo, M. (2014). Modelling asymmetric cointegration and dynamic multipliers in a nonlinear ARDL framework. In R. C. Sickles & W. C. Horrace (Eds.), *Festschrift in Honor of Peter Schmidt: Econometric Methods and Applications* (pp. 281–314). Springer. https://doi.org/10.1007/978-1-4899-8008-3_9
19. Sorrell, S., Dimitropoulos, J., & Sommerville, M. (2009). Empirical estimates of the direct rebound effect: A review. *Energy Policy*, 37(4), 1356–1371. https://doi.org/10.1016/j.enpol.2008.11.026
20. York, R. (2012). Do alternative energy sources displace fossil fuels? *Nature Climate Change*, 2(6), 441–443. https://doi.org/10.1038/nclimate1451
21. Zivot, E., & Andrews, D. W. K. (1992). Further evidence on the great crash, the oil-price shock, and the unit-root hypothesis. *Journal of Business & Economic Statistics*, 10(3), 251–270. https://doi.org/10.1080/07350015.1992.10509904
22. Zou, H., & Hastie, T. (2005). Regularization and variable selection via the elastic net. *Journal of the Royal Statistical Society: Series B (Statistical Methodology)*, 67(2), 301–320. https://doi.org/10.1111/j.1467-9868.2005.00503.x
