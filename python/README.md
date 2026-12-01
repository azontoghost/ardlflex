# `ardlflex` for Python

**Flexible Unified Time-Series, Panel, Nonlinear, IV, and Spatial ARDL Econometrics**

- **Author:** Samuel Asumadu Sarkodie, Ph.D., Ph.D. (Independent Researcher)
- **ORCID:** [https://orcid.org/0000-0001-5035-5983](https://orcid.org/0000-0001-5035-5983)
- **Email:** `asumadusarkodiesamuel@yahoo.com`
- **Web Hub:** [https://ardlflex.vercel.app](https://ardlflex.vercel.app)

## Features

- **Unified Time-Series & Panel Engine:** OLS, Dynamic Fixed Effects (`dfe`), Pooled Mean Group (`pmg`), and Cross-Sectional Averages (`csardl`).
- **Lag-Elasticity Shrinkage:** Coordinate-descent Elastic Net with lag-decay adaptive weights and automatic EBIC tuning (`autopen=True`).
- **Break- & Gap-Aware Estimation:** Explicit or automatic Sup-Wald break detection (`breaks="auto"`, `breakslope=True`) and safe gap handling (`gapmode="skip"|"regime"|"interpolate"`).
- **Nonlinear & Quantile ARDL:** 2-regime NARDL (`asymmetric`), Multi-Threshold Quantile-Decomposed ARDL (`qdecomp`, `nq`, `qcuts`), automatic individual-regime AIC/BIC lag selection (`lagselect`), Quantile ARDL (`quantile`), Kernel TVP-ARDL (`tvp=True`), and AICc Model Averaging (`aicavg=True`).
- **Panel IV & Spatial Panel ARDL:** 2SLS and Post-Lasso IV (`endog`, `iv`, `ivlags`, `endog_ldv`, `ivmethod="2sls"|"lasso"`) with First-Stage F, Wu–Hausman, and Hansen J; Dynamic Spatial SLX, SAR, and SDM (`wmat`, `spatial="slx"|"sar"|"sdm"`) with automatic Kelejian–Prucha spatial IVs ($WX, W^2X, W^3X$) and Panel Moran's $I$.
- **Exact ECM & Combined Effects:** Long-run equilibrium multipliers, exact ECM short-run coefficients (`LD.y`, `D.x`, `LD.x`), and `combined_effects()` reporting all 3 econometric standards (Joint Wald $\chi^2$, Net Sum, 1-SD Standardized / custom weights).
- **Forecasting, Counterfactuals & Policy Engines:** Dynamic multi-step forecasts (`analytic`, `bootstrap`, `conformal` CIs), policy shocks & `nobreak` counterfactuals, Rebound/Jevons (`rebound_effect`), Direct/Indirect Spillover (`spillover_effect`), Replacement/Displacement MDR (`displace_effect`), publication graphics (`aer`, `nature`, `econometrica`, `bw`), and LaTeX/Markdown/CSV/HTML table export.

## Installation

```bash
pip install -e .
```

## Quick Start

```python
import pandas as pd
from ardlflex import ARDLFlex, combined_effects, forecast, counterfactual, export_table

model = ARDLFlex(
    depvar="y",
    indepvars=["x1", "x2"],
    timevar="t",
    lags=2,
    alags=2,
    vce="hac",
)
res = model.fit(df)
print(res.summary())

# Combined LR/SR/Impact effects (all 3 standards)
comb = combined_effects(res, vars=["x1", "x2"])
print(comb["table"])

# Dynamic forecast with distribution-free conformal bands
fc = forecast(res, steps=8, exog="drift", ci_method="conformal")
```
