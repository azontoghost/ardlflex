# `ardlflex` Applied Replication Cookbook: Step-by-Step Guide for Every Module

**Author:** Samuel Asumadu Sarkodie, Ph.D., Ph.D.  
**ORCID:** [https://orcid.org/0000-0001-5035-5983](https://orcid.org/0000-0001-5035-5983)  
**Web Hub:** [https://ardlflex.el99link.com](https://ardlflex.el99link.com)

> **How to use this cookbook:** Every module below is designed so a researcher with minimal prior econometric background can run it immediately. Each section gives: **(1) When to use it**, **(2) Copy-paste code in Stata, Python, and R**, and **(3) Plain-English guide to reading the output**.

---

## Module 1: Pre-Estimation Unit Root Testing (`uroot`)

**When to use it:** Always run this **first**. ARDL works for stationary $I(0)$ and first-difference stationary $I(1)$ variables, but **not** for $I(2)$ variables. `uroot` safely handles timestamp gaps and checks both time-series and panels.

```stata
* Stata
tsset date
ardlflex_uroot y x1 x2, lags(2)           // Gap-safe ADF
ardlflex_uroot y, lags(2) method(za)      // Zivot-Andrews (allows 1 structural break)

xtset id year
ardlflex_uroot y x1 x2, lags(2)           // Panel Pesaran CIPS (automatically detected)
```

```python
# Python
import ardlflex as af

ur_adf  = af.uroot(df, "y", time="date", maxlags=2, method="adf")
ur_za   = af.uroot(df, "y", time="date", maxlags=2, method="za")
ur_enet = af.uroot(df, "y", time="date", maxlags=4, method="enet")
ur_cips = af.uroot(panel_df, "y", time="year", panel="id", method="cips")
print(ur_adf["stat"], ur_adf["cv_5pct"], ur_adf["decision"])
```

```r
# R
library(ardlflex)

ur_adf  <- ardlflex_uroot(df, "y", timevar = "date", maxlags = 2, method = "adf")
ur_za   <- ardlflex_uroot(df, "y", timevar = "date", maxlags = 2, method = "za")
ur_cips <- ardlflex_uroot(panel_df, "y", timevar = "year", panelvar = "id", method = "cips")
cat(ur_adf$stat, ur_adf$decision, "\n")
```

**How to read the output:** If `stat < cv_5pct` (more negative than the 5% critical value), the series is stationary $I(0)$. If not, take the first difference (`D.y`) and re-test; if `D.y` is stationary, your series is $I(1)$ and safe for ARDL.

---

## Module 2: Baseline Time-Series ARDL & Exact ECM (Long-Run + Short-Run)

**When to use it:** When you have a single time series (e.g., one country over time) and want to separate **immediate/short-run** effects from **long-run equilibrium** effects.

```stata
* Stata
tsset date
ardlflex y x1 x2, lags(2) alags(1 1) vce(hac nw 4)
predict yhat, xb
predict uhat, residuals
```

```python
# Python
res = af.ARDLFlex("y", ["x1", "x2"], timevar="date", lags=2, alags=[1, 1], vce="hac").fit(df)
print(res.summary())
yhat = res.predict("xb")
uhat = res.predict("residuals")
```

```r
# R
res <- ardlflex(df, "y", c("x1", "x2"), timevar = "date", lags = 2, alags = c(1, 1), vce = "hac")
summary(res)
yhat <- predict(res, type = "xb")
uhat <- predict(res, type = "residuals")
```

**How to read the output:**
- **EC Speed (`phi`):** Must be **negative and significant** (typically between $-1$ and $0$). For example, $\phi = -0.30$ means 30% of any disequilibrium is corrected each period.
- **Half-Life:** Number of periods needed to close 50% of a shock.
- **LR (`theta`):** Permanent long-run effect of a 1-unit (or 1% in log–log models) sustained increase in `x1`.
- **SR (`D.x1`, `L1D.x1`):** Immediate and short-run dynamic adjustments.

---

## Module 3: Lag-Elasticity Shrinkage (Elastic Net + EBIC `autopen`)

**When to use it:** When you want to allow generous lags (e.g., `lags=3, alags=3`) in a small or medium sample without overfitting. `ardlflex` automatically shrinks noisy higher-order lags while leaving contemporaneous and lag-1 terms unbiased.

```stata
* Stata
ardlflex y x1 x2, lags(3) alags(3) autopen alpha(0.5) vce(hac nw 4)
```

```python
# Python
res_en = af.ARDLFlex("y", ["x1", "x2"], timevar="date", lags=3, alags=3,
                     autopen=True, alpha=0.5, vce="hac").fit(df)
print("EBIC-selected lambda:", res_en.penalize)
```

```r
# R
res_en <- ardlflex(df, "y", c("x1", "x2"), timevar = "date", lags = 3, alags = 3,
                   autopen = TRUE, alpha = 0.5, vce = "hac")
cat("EBIC-selected lambda:", res_en$penalize, "\n")
```

**How to read the output:** `alpha=0.5` blends Lasso ($L_1$) and Ridge ($L_2$); `autopen` picks the optimal penalty $\lambda$ using EBIC. Compare `LR` elasticities against the unpenalized model — they remain stable while noisy lag variance drops.

---

## Module 4: Gap-Safe Estimation & Endogenous Structural Breaks

**When to use it:** When your dataset has **missing years/months** (e.g., war, COVID-19 reporting gaps) or a **major policy/crisis shift** whose exact date you know (`breaks(2020)`) or want the data to detect automatically (`breaks(auto)`).

```stata
* Stata
ardlflex y x1 x2, lags(1) alags(1) gapmode(skip) breaks(auto) breakslope vce(hac nw 4)
```

```python
# Python
res_brk = af.ARDLFlex("y", ["x1", "x2"], timevar="date", lags=1, alags=1,
                      gapmode="skip", breaks="auto", breakslope=True, vce="hac").fit(df)
print("Detected break:", res_brk.breaks, "Sup-Wald F:", res_brk.supwald_F)
```

```r
# R
res_brk <- ardlflex(df, "y", c("x1", "x2"), timevar = "date", lags = 1, alags = 1,
                    gapmode = "skip", breaks = "auto", breakslope = TRUE, vce = "hac")
cat("Detected break:", res_brk$breaks, "Sup-Wald F:", res_brk$supwald_F, "\n")
```

**How to read the output:** `gapmode="skip"` never lags across missing dates (use `"regime"` to add a post-gap level dummy, or `"interpolate"` to fill isolated 1-period gaps). `breaks="auto"` scans the central 70% of your sample and reports the most significant break date and Sup-Wald $F$-statistic.

---

## Module 5: Nonlinear Asymmetric NARDL & Quantile Decomposition (`qdecomp`)

**When to use it:** When you suspect **increases and decreases** in `x1` have different effects (`asymmetric`), or **small, medium, and large shocks** behave differently (`qdecomp` into quartiles `nq=4` or terciles `nq=3`).

```stata
* Stata
* 2-regime Asymmetric NARDL (positive vs. negative partial sums)
ardlflex y x1 x2, lags(1) alags(2) asymmetric(x1) lagselect(bic) maxlags(3)
estat asymmetry

* 4-regime Quartile-Decomposed ARDL (Q1..Q4)
ardlflex y x1 x2, lags(1) alags(2) qdecomp(x1) nq(4) lagselect(bic) maxlags(3)
estat asymmetry
```

```python
# Python
res_qd = af.ARDLFlex("y", ["x1", "x2"], timevar="date", lags=1, alags=2,
                     qdecomp=["x1"], nq=4, lagselect="bic", maxlags=3).fit(df)
sym = af.symmetry_test(res_qd, "x1")
print("LR Symmetry p-value:", sym["lr_p"])
print(sym["pairwise"])
```

```r
# R
res_qd <- ardlflex(df, "y", c("x1", "x2"), timevar = "date", lags = 1, alags = 2,
                   qdecomp = "x1", nq = 4, lagselect = "bic", maxlags = 3)
sym <- ardlflex_symmetry(res_qd, "x1")
cat("LR Symmetry p-value:", sym$lr_p, "\n")
print(sym$pairwise)
```

**How to read the output:** If `lr_p < 0.05` (or `sr_p < 0.05`), you reject symmetry — meaning the effect of `x1` truly differs across regimes (e.g., large positive shocks have a stronger impact than small drops). Check `pairwise` to see which specific regimes differ and their elasticity ratio.

---

## Module 6: Quantile ARDL, Kernel TVP-ARDL, & $\text{AIC}_c$ Model Averaging

**When to use it:**
- **Quantile ARDL (`quantile=0.9`):** Does `x1` affect extreme high values (90th percentile) of `y` differently than median values (50th percentile)?
- **Kernel TVP-ARDL (`tvp`):** Has the long-run elasticity changed gradually over decades?
- **$\text{AIC}_c$ Averaging (`aicavg`):** Unsure whether ARDL(1) or ARDL(2) is best? Combine them smoothly using Akaike weights.

```stata
* Stata
ardlflex y x1 x2, lags(1) alags(1) quantile(0.90)
ardlflex y x1 x2, lags(1) alags(1) tvp
ardlflex y x1 x2, lags(3) alags(1) aicavg
```

```python
# Python
r_q90 = af.ARDLFlex("y", ["x1", "x2"], timevar="date", lags=1, alags=1, quantile=0.90).fit(df)
r_tvp = af.ARDLFlex("y", ["x1", "x2"], timevar="date", lags=1, alags=1, tvp=True).fit(df)
r_mma = af.ARDLFlex("y", ["x1", "x2"], timevar="date", lags=3, alags=1, aicavg=True).fit(df)
print(r_tvp.tvp_theta.head())   # Time-varying LR elasticities
print(r_mma.mma_weights)        # AICc model weights summing to 1
```

```r
# R
r_q90 <- ardlflex(df, "y", c("x1", "x2"), timevar = "date", lags = 1, alags = 1, quantile = 0.90)
r_tvp <- ardlflex(df, "y", c("x1", "x2"), timevar = "date", lags = 1, alags = 1, tvp = TRUE)
r_mma <- ardlflex(df, "y", c("x1", "x2"), timevar = "date", lags = 3, alags = 1, aicavg = TRUE)
head(r_tvp$tvp_theta)
print(r_mma$mma_weights)
```

---

## Module 7: Panel ARDL (DFE, PMG, CS-ARDL) & 4-Test CD Battery

**When to use it:** When you have multiple countries, regions, or firms observed over time (`id` and `year`). Start with DFE, check `cd` (cross-sectional dependence), and if CD is strong ($p < 0.05$ and $\hat{\alpha} > 0.5$), switch to **CS-ARDL**!

```stata
* Stata
xtset id year
ardlflex y x1 x2, lags(1) alags(1) dfe vce(cluster id)
estat cd
ardlflex y x1 x2, lags(1) alags(1) pmg
ardlflex y x1 x2, lags(1) alags(1) csardl vce(cluster id)
estat cd
```

```python
# Python
m_dfe = af.ARDLFlex("y", ["x1", "x2"], timevar="year", panelvar="id", model_type="dfe", lags=1, alags=1).fit(panel_df)
m_pmg = af.ARDLFlex("y", ["x1", "x2"], timevar="year", panelvar="id", model_type="pmg", lags=1, alags=1).fit(panel_df)
m_csa = af.ARDLFlex("y", ["x1", "x2"], timevar="year", panelvar="id", model_type="csardl", lags=1, alags=1).fit(panel_df)
print(af.cd_test(m_dfe))   # Check CD, LM_adj, CD_w+, and BKP alpha_hat
```

```r
# R
m_dfe <- ardlflex(panel_df, "y", c("x1", "x2"), timevar = "year", panelvar = "id", model_type = "dfe", lags = 1, alags = 1)
m_pmg <- ardlflex(panel_df, "y", c("x1", "x2"), timevar = "year", panelvar = "id", model_type = "pmg", lags = 1, alags = 1)
m_csa <- ardlflex(panel_df, "y", c("x1", "x2"), timevar = "year", panelvar = "id", model_type = "csardl", lags = 1, alags = 1)
print(ardlflex_cd(m_dfe))
```

**How to read `cd`:** `alpha_hat` near $0.5$ means weak dependence; `alpha_hat` near $0.8$–$1.0$ means strong common global shocks — use `csardl`!

---

## Module 8: Panel Instrumental Variables (2SLS & Post-Lasso IV)

**When to use it:** When a regressor (`x1`) suffers from **reverse causality** or omitted-variable bias. Supply external instruments (`iv`), internal lagged instruments (`ivlags`), or both. Use `ivmethod="lasso"` when you have many candidate instruments to automatically drop weak ones.

```stata
* Stata
xtset id year
ardlflex y x1 x2, lags(1) alags(0) dfe endog(x1) iv(z1 z2) ivlags(1 2) ivmethod(lasso) vce(cluster id)
```

```python
# Python
m_iv = af.ARDLFlex("y", ["x1", "x2"], timevar="year", panelvar="id", model_type="dfe",
                   lags=1, alags=0, endog=["x1"], iv=["z1", "z2"], ivlags=[1, 2],
                   ivmethod="lasso", vce="cluster").fit(panel_df)
print(m_iv.iv_stats)  # iv_F (want > 10), iv_whp (<0.05 confirms endogeneity), iv_Jp (>0.05 valid IVs)
```

```r
# R
m_iv <- ardlflex(panel_df, "y", c("x1", "x2"), timevar = "year", panelvar = "id", model_type = "dfe",
                 lags = 1, alags = 0, endog = "x1", iv = c("z1", "z2"), ivlags = c(1, 2),
                 ivmethod = "lasso", vce = "cluster")
print(m_iv$iv_stats)
```

**Rule of thumb for IV diagnostics:**
- **First-Stage $F$ (`iv_F`):** Higher is better (rule of thumb $> 10$).
- **Wu–Hausman $p$ (`iv_whp`):** If $< 0.05$, OLS is biased and IV is needed.
- **Hansen $J$ $p$ (`iv_Jp`):** If $> 0.05$, your instruments pass the overidentification validity check.

---

## Module 9: Dynamic Spatial Panel ARDL (SLX, SAR, SDM) & Moran's $I$

**When to use it:** When neighboring regions/countries influence each other (e.g., air pollution, trade, technology adoption). Provide an $N \times N$ contiguity or inverse-distance matrix `W`. `ardlflex` automatically row-normalizes `W` and builds Kelejian–Prucha spatial IVs for SAR and SDM.

```stata
* Stata
xtset region year
ardlflex co2 gdp renewables, lags(1) alags(0) dfe wmat(W) spatial(sdm) vce(cluster region)
estat moran
```

```python
# Python
m_sdm = af.ARDLFlex("co2", ["gdp", "renewables"], timevar="year", panelvar="region",
                    model_type="dfe", lags=1, alags=0, wmat=W, spatial="sdm", vce="cluster").fit(panel_df)
print(af.moran_test(m_sdm))
```

```r
# R
m_sdm <- ardlflex(panel_df, "co2", c("gdp", "renewables"), timevar = "year", panelvar = "region",
                  model_type = "dfe", lags = 1, alags = 0, wmat = W, spatial = "sdm", vce = "cluster")
print(ardlflex_moran(m_sdm))
```

**Choosing spatial mode:** `slx` = neighbor `X` affects my `y`; `sar` = neighbor `y` affects my `y`; `sdm` (most general) = both neighbor `y` and neighbor `X` affect my `y`. If Moran's $I$ on residuals has $p > 0.05$, spatial autocorrelation has been successfully absorbed!

---

## Module 10: Three-Standard Combined Effects (`combined`)

**When to use it:** Whenever you want to know the **combined effect** of two or more variables (e.g., `x1` + `x2`) in the Long-Run, Short-Run, and Impact horizons — without making the rookie mistake of simply adding coefficients with opposite signs or different units.

```stata
* Stata
estat combined x1 x2
```

```python
# Python
comb = af.combined_effects(res, vars=["x1", "x2"])
print(comb["table"])
```

```r
# R
comb <- ardlflex_combined(res, vars = c("x1", "x2"))
print(comb$table)
```

**How to read the 3 standards:**
1. **Joint Wald $\chi^2$ (`wald_p`):** Always valid; tests if the group is jointly significant even if one variable is positive and one is negative.
2. **Net Sum (`net_sum`):** Use when all variables are in the **same units** (especially log–log elasticities).
3. **1-SD Standardized (`std_est`):** Use when variables are in **different units** (e.g., dollars + temperature); measures the combined effect of a simultaneous 1-SD increase in each variable (or pass custom `weights`).

---

## Module 11: Cointegration Bounds & Residual Verification (`bounds`, `verify`, `cusum`)

**When to use it:** Right after estimation, to prove your model has a genuine long-run equilibrium and well-behaved, stable residuals.

```stata
* Stata
estat bounds, reps(500)
estat verify
estat cusum
```

```python
# Python
print(af.bounds_test(res, bootstrap=True, reps=500))
print(af.verify_diagnostics(res))
cus = af.cusum_test(res)
print("CUSUM stable:", cus["stable_cusum"], "| CUSUMSQ stable:", cus["stable_cusumsq"])
```

```r
# R
print(ardlflex_bounds(res, bootstrap = TRUE, reps = 500))
print(ardlflex_verify(res))
cus <- ardlflex_cusum(res)
cat("CUSUM stable:", cus$stable_cusum, "| CUSUMSQ stable:", cus$stable_cusumsq, "\n")
```

**How to read:** In `bounds`, if `F_stat > I1_5pct`, cointegration is confirmed. In `verify`, you want `PASS` ($p \ge 0.05$) on AR(1), ARCH(1), Jarque–Bera, and RESET (if AR(1) or ARCH(1) fails, re-estimate with `vce="hac"`!).

---

## Module 12: Dynamic Multi-Step Forecasting (`fcast`)

**When to use it:** To forecast $h$ periods into the future under `hold` (flat regressors), `drift` (linear trend), `ar` (AR(1) regressors), or a custom scenario DataFrame. Use `ci_method="conformal"` when residuals are non-normal!

```stata
* Stata
ardlflex_fcast, steps(8) exog(drift) ci_method(conformal)
```

```python
# Python
fc = af.forecast(res, steps=8, exog="drift", ci_method="conformal")
print(fc)
```

```r
# R
fc <- ardlflex_fcast(res, steps = 8, exog = "drift", ci_method = "conformal")
print(fc)
```

---

## Module 13: Dynamic Policy & No-Break Counterfactuals (`cf`)

**When to use it:** To answer causal **"What if?"** questions: (a) What happens to `y` over the next 12 periods if `x1` increases by +10% (`shock`, `pct=True`)? (b) What would have happened historically if a structural break/law had **never occurred** (`nobreak=True`)?

```stata
* Stata
ardlflex_cf, shock(x1=10) pct horizon(12) reps(400)
ardlflex_cf, nobreak horizon(12) reps(400)
```

```python
# Python
cf_policy  = af.counterfactual(res, shock={"x1": 10.0}, pct=True, horizon=12, reps=400)
cf_nobreak = af.counterfactual(res_brk, nobreak=True, horizon=12, reps=400)
print(cf_policy[["horizon", "baseline", "counterfactual", "diff", "diff_lo", "diff_hi"]])
```

```r
# R
cf_policy  <- ardlflex_cf(res, shock = c(x1 = 10), pct = TRUE, horizon = 12, reps = 400)
cf_nobreak <- ardlflex_cf(res_brk, nobreak = TRUE, horizon = 12, reps = 400)
print(cf_policy)
```

**How to read:** `diff` is the causal gap (`counterfactual - baseline`). Wherever `diff_lo` and `diff_hi` do not cross zero, the policy effect is statistically significant at the 95% level.

---

## Module 14: Policy Transmission Engines (`rebound`, `spillover`, `displace`)

**When to use them:** Ready-made structural policy calculators for energy, climate, and regional economics:
- **`rebound`:** Measures whether efficiency gains save energy ($R < 100\%$) or trigger Jevons Paradox backfire ($R \ge 100\%$).
- **`spillover`:** Splits total dynamic effect into Direct (`renewables`) vs. Indirect (`_ardl_wx_renewables`) + Indirect Share (%).
- **`displace`:** Measures how much 1 unit of clean energy displaces fossil fuel ($\text{MDR} \le -1$ = full displacement; $-1 < \text{MDR} < 0$ = partial; $\text{MDR} \ge 0$ = additive lock-in).

```stata
* Stata
ardlflex_rebound, var(efficiency) bench(1.0) horizon(12) reps(400)
ardlflex_spillover, var(renewables) horizon(10) reps(400)
ardlflex_displace, new(clean_en) old(fossil_en) horizon(12) reps(400)
```

```python
# Python
reb = af.rebound_effect(res, var="efficiency", horizon=12, engineering_elasticity=-1.0)
spi = af.spillover_effect(m_sdm, direct_var="renewables", indirect_var="_ardl_wx_renewables", horizon=10)
dis = af.displace_effect(res, var="clean_en", horizon=12)
print(reb["regime"], f"| Indirect Share: {spi['lr_indirect_share_pct']:.1f}% |", dis["regime"])
```

```r
# R
reb <- ardlflex_rebound(res, var = "efficiency", horizon = 12, engineering_elasticity = -1.0)
spi <- ardlflex_spillover(m_sdm, direct_var = "renewables", indirect_var = "_ardl_wx_renewables", horizon = 10)
dis <- ardlflex_displace(res, var = "clean_en", horizon = 12)
cat(reb$regime, "|", dis$regime, "\n")
```

---

## Module 15: Publication-Quality Graphics & Table Export (`plot`, `export`)

**When to use it:** To turn your fitted models directly into journal-ready figures (themes: `default`, `aer`, `nature`, `econometrica`, `bw`) and side-by-side regression tables (`latex`, `markdown`, `csv`, `html`/`rtf`).

```stata
* Stata
ardlflex_plot, type(fcast) steps(8) exog(drift) ci_method(conformal) style(aer) export("fig1.pdf, replace")
ardlflex_plot, type(cf) nobreak horizon(12) style(nature) export("fig2.pdf, replace")
ardlflex_export M1 M2 M3 using "Table1.tex", title("Main ARDL Estimates") replace
```

```python
# Python
af.plot_fcast(fc, theme="aer", save="fig1.pdf")
af.plot_counterfactual(cf_policy, theme="nature", save="fig2.pdf")
af.export_table([m_dfe, m_pmg, m_csa], names=["(1) DFE", "(2) PMG", "(3) CS-ARDL"],
                fmt="latex", path="Table1.tex", title="Main Panel ARDL Estimates")
```

```r
# R
ardlflex_plot(fc, "fcast", theme = "aer", save = "fig1.pdf")
ardlflex_plot(cf_policy, "counterfactual", theme = "nature", save = "fig2.pdf")
ardlflex_export(list(m_dfe, m_pmg, m_csa), names = c("(1) DFE", "(2) PMG", "(3) CS-ARDL"),
                fmt = "latex", path = "Table1.tex", title = "Main Panel ARDL Estimates")
```
