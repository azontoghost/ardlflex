{smcl}
{* *! version 1.0.0  24nov2026}{...}
{viewerjumpto "Syntax" "ardlflex##syntax"}{...}
{viewerjumpto "Description" "ardlflex##description"}{...}
{viewerjumpto "Options" "ardlflex##options"}{...}
{viewerjumpto "Postestimation" "ardlflex##postest"}{...}
{viewerjumpto "Examples" "ardlflex##examples"}{...}
{viewerjumpto "Stored results" "ardlflex##results"}{...}
{title:Title}

{phang}
{bf:ardlflex} {hline 2} Flexible Unified Time-Series and Panel ARDL Estimator with Lag-Elasticity Shrinkage, Structural Breaks, Gap Awareness, and Asymmetric Pass-Through


{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmd:ardlflex} {depvar} [{indepvars}] {ifin} [{cmd:,} {it:options}]

{synoptset 26 tabbed}{...}
{synopthdr}
{synoptline}
{syntab:Lag Structure}
{synopt:{opt l:ags(#)}}autoregressive lag order {it:p} for {depvar}; default is {cmd:lags(1)}{p_end}
{synopt:{opt al:ags(numlist)}}distributed lag order(s) {it:q} for {indepvars}; scalar or one per regressor{p_end}

{syntab:Lag-Elasticity Shrinkage}
{synopt:{opt pen:alize(#)}}shrinkage intensity (lambda >= 0); default is {cmd:0} (unpenalized){p_end}
{synopt:{opt alph:a(#)}}elastic-net L1/L2 mixing weight in [0, 1]; default is {cmd:0.5}{p_end}
{synopt:{opt autop:en}}automatically tune shrinkage lambda via Extended BIC (EBIC){p_end}
{synopt:{opt pena:ll}}penalize contemporaneous and first-lag terms as well as higher lags{p_end}

{syntab:Breaks & Time-Gap Handling}
{synopt:{opt br:eaks(spec)}}structural break date(s) (e.g., {cmd:2020q1}), period numbers, or {cmd:auto} (Sup-Wald scan){p_end}
{synopt:{opt breaks:lope}}interact break indicators with contemporaneous regressors{p_end}
{synopt:{opt gap:mode(mode)}}non-contiguous time-gap rule: {cmd:skip} (default), {cmd:regime}, or {cmd:interpolate}{p_end}

{syntab:Panel, IV & Novel Extensions}
{synopt:{opt dfe}}Dynamic Fixed Effects panel estimator (default for {cmd:xtset} data){p_end}
{synopt:{opt pmg}}Pooled Mean Group panel estimator (common long-run, heterogeneous short-run){p_end}
{synopt:{opt csa}}augment panel model with cross-sectional averages (CS-ARDL){p_end}
{synopt:{opt wm:at(matname)}}G x G spatial/connectivity weight matrix W for spatial panel ARDL{p_end}
{synopt:{opt sp:atial(slx|sar|sdm)}}spatial panel model: {cmd:slx} (W*X), {cmd:sar} (W*y with KP-IVs), or {cmd:sdm} (default: W*y + W*X with KP-IVs){p_end}
{synopt:{opt endog(varlist)}}endogenous contemporaneous regressor(s) for panel IV estimation{p_end}
{synopt:{opt iv(varlist)}}external excluded instrument(s) for panel IV-DFE or Control-Function IV-PMG{p_end}
{synopt:{opt ivl:ags(numlist)}}gap-safe internal GMM-style lagged instruments (e.g., {cmd:ivlags(2 3)}){p_end}
{synopt:{opt endog_ldv}}also treat lagged dependent variable L1.{depvar} as endogenous (Nickell bias){p_end}
{synopt:{opt ivm:ethod(2sls|lasso)}}first-stage method: standard {cmd:2sls} or Post-Lasso instrument selection ({cmd:lasso}){p_end}
{synopt:{opt q:uantile(#)}}estimate Quantile ARDL at quantile tau in (0, 1) (e.g., {cmd:quantile(0.1)}){p_end}
{synopt:{opt tvp}}estimate kernel-weighted Time-Varying Parameter long-run trajectory{p_end}
{synopt:{opt bw(#)}}bandwidth for {cmd:tvp} Gaussian kernel in normalized [0, 1] time{p_end}
{synopt:{opt aica:vg}}AICc Mallows Model Averaging across candidate lag structures{p_end}
{synopt:{opt asym:metric(varlist)}}2-regime positive/negative partial-sum decomposition for asymmetric pass-through{p_end}
{synopt:{opt qd:ecomp(varlist)}}multi-threshold quantile partial-sum decomposition (quartiles, quintiles, deciles, custom){p_end}
{synopt:{opt nq(#)}}number of quantile regimes for {cmd:qdecomp()} (e.g., 4=quartiles, 5=quintiles, 10=deciles){p_end}
{synopt:{opt qc:uts(numlist)}}custom ascending cutpoints on delta-x for {cmd:qdecomp()} (overrides {cmd:nq()}){p_end}
{synopt:{opt lags:elect(aic|bic)}}automatic individual lag selection per variable/regime via AIC or BIC{p_end}
{synopt:{opt maxl:ags(#)}}maximum lag order searched by {cmd:lagselect()}; default is {cmd:4}{p_end}

{syntab:Inference & Reporting}
{synopt:{opt vce(vcetype)}}variance estimator: {cmd:ols}, {cmd:robust}, {cmd:hac nw #}, or {cmd:cluster}{p_end}
{synopt:{opt l:evel(#)}}confidence level; default is {cmd:level(95)}{p_end}
{synopt:{opt com:bined}}display combined (total) Long-Run, Net Short-Run (ECM), and Impact effects with exact Delta-method SEs{p_end}
{synopt:{opt noheader}}suppress header display{p_end}
{synoptline}
{p 4 6 2}
Data must be {helpb tsset} (time series) or {helpb xtset} (panel) before running {cmd:ardlflex}.{p_end}


{marker description}{...}
{title:Description}

{pstd}
{cmd:ardlflex} estimates Autoregressive Distributed Lag (ARDL) models seamlessly across single time series and balanced or unbalanced panels while solving four pervasive real-world econometric bottlenecks:

{phang2}
1. {bf:Lag-Space Overfitting}: Coordinate-descent elastic-net regularization ({opt penalize()}, {opt alpha()}, {opt autopen}) with lag-decay adaptive weighting shrinks noisy higher-order lags while preserving unbiased long-run equilibrium multipliers.

{phang2}
2. {bf:Structural Breaks}: Explicit break dates or automatic Sup-Wald break detection ({cmd:breaks(auto)}) capture intercept and optional slope regime shifts and propagate active break states into dynamic forecasts and counterfactuals.

{phang2}
3. {bf:Irregular Gaps & Unbalanced Spells}: A contiguous-spell Mata lag builder ({opt gapmode()}) prevents cross-gap and cross-panel lag contamination, optionally modeling post-gap resets ({cmd:regime}) or bridging single interior missing observations ({cmd:interpolate}).

{phang2}
4. {bf:Panel Heterogeneity & Cross-Sectional Dependence}: Automatically detects {cmd:xtset} panels and supports Dynamic Fixed Effects ({opt dfe}), Pooled Mean Group ({opt pmg}), and Cross-Sectional Averages ({opt csa}).


{marker options}{...}
{title:Options}

{phang}
{opt lags(#)} specifies the autoregressive lag order {it:p} >= 1 for {depvar}.

{phang}
{opt alags(numlist)} specifies the distributed lag order(s) {it:q} >= 0 for {indepvars}. Provide either a single integer applied to all regressors or one integer per regressor.

{phang}
{opt penalize(#)} sets the elastic-net shrinkage penalty lambda. When {cmd:penalize(0)}, unpenalized OLS/DFE/PMG is estimated. Higher-order lags receive gently increasing adaptive weights {it:w_l = 1 + 0.25*(l - 1)}.

{phang}
{opt alpha(#)} sets the L1/L2 mixing weight ({cmd:1} = Lasso, {cmd:0} = Ridge, {cmd:0.5} = Elastic Net).

{phang}
{opt autopen} selects the optimal shrinkage lambda over a log-spaced grid minimizing Extended BIC (EBIC).

{phang}
{opt breaks(spec)} accepts numeric period values, Stata date literals (e.g., {cmd:2020q1}, {cmd:2020m3}), or {cmd:auto} to run a trimmed interior Sup-Wald structural break scan.

{phang}
{opt gapmode(skip|regime|interpolate)} controls handling of non-contiguous time indices. {cmd:skip} isolates disjoint contiguous spells; {cmd:regime} additionally includes a post-gap recovery indicator; {cmd:interpolate} linearly bridges interior single-step missing values.

{phang}
{opt asymmetric(varlist)} decomposes specified regressors into positive and negative cumulative partial sums ({it:_ardl_var_pos}, {it:_ardl_var_neg}) to capture asymmetric short-run and long-run pass-through.


{marker postest}{...}
{title:Postestimation}

{pstd}
The following postestimation commands are available after {cmd:ardlflex}:

{synoptset 24 tabbed}{...}
{synopt:{helpb predict}}compute {cmd:xb} (fitted values), {cmd:residuals}, {cmd:lr_eq} (long-run disequilibrium term), or {cmd:cum_mult} (cumulative dynamic multiplier path with {opt horizon(#)} and {opt var(varname)}){p_end}
{synopt:{helpb ardlflex_fcast}}multi-step dynamic scenario forecasting with {cmd:hold}, {cmd:drift}, {cmd:ar}, or custom {cmd:frame()} exogenous paths and analytic or bootstrap intervals{p_end}
{synopt:{helpb ardlflex_cf}}dynamic counterfactual policy shock and structural-break removal ({cmd:nobreak}) simulations with Monte Carlo confidence bands{p_end}
{synopt:{helpb ardlflex_estat}}diagnostics suite: {cmd:estat cd}, {cmd:estat asymmetry}, {cmd:estat hausman}, and {cmd:estat backtest}{p_end}
{synopt:{helpb ardlflex_plot}}publication-quality graphics: {cmd:multiplier}, {cmd:asymmetry}, {cmd:fcast} fan-charts, {cmd:cf} dual-panel, {cmd:tvp}, and {cmd:fit}{p_end}
{synopt:{helpb ardlflex_export}}export complete 3-panel publication tables to LaTeX ({cmd:booktabs}), Word RTF, Markdown, or CSV{p_end}


{marker examples}{...}
{title:Examples}

{pstd}Time-series ARDL with structural break, HAC SEs, prediction, and bootstrap forecast:{p_end}
{phang2}{cmd:. tsset date}{p_end}
{phang2}{cmd:. ardlflex y x1 x2, lags(2) alags(1 2) breaks(2020q1) gapmode(skip) vce(hac nw 4)}{p_end}
{phang2}{cmd:. predict y_hat, xb}{p_end}
{phang2}{cmd:. predict ect, lr_eq}{p_end}
{phang2}{cmd:. ardlflex_fcast, steps(8) exog(drift) ci_method(bootstrap) reps(500)}{p_end}
{phang2}{cmd:. ardlflex_cf, nobreak horizon(8) reps(400)}{p_end}

{pstd}High-dimensional lag shrinkage with automatic EBIC tuning:{p_end}
{phang2}{cmd:. ardlflex y x1 x2 x3, lags(6) alags(6) autopen alpha(0.5) vce(robust)}{p_end}

{pstd}Panel ARDL with Pooled Mean Group estimation and cross-sectional averages:{p_end}
{phang2}{cmd:. xtset id period}{p_end}
{phang2}{cmd:. ardlflex y x1 x2, lags(2) alags(1) pmg csa gapmode(skip)}{p_end}
{phang2}{cmd:. ardlflex_fcast, steps(6) exog(hold) ci_method(analytic)}{p_end}

{pstd}Panel IV-DFE and Control-Function IV-PMG with external and internal lagged instruments:{p_end}
{phang2}{cmd:. ardlflex y x1 x2, lags(1) alags(1) dfe endog(x1) iv(z1 z2) vce(cluster id)}{p_end}
{phang2}{cmd:. ardlflex y x1 x2, lags(1) alags(1) pmg endog(x1) iv(z1 z2) ivlags(2 3) endog_ldv}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:ardlflex} stores the following in {cmd:e()}:

{synoptset 22 tabbed}{...}
{p2col 5 22 26 2: Scalars}{p_end}
{synopt:{cmd:e(N)}}number of estimation observations{p_end}
{synopt:{cmd:e(N_g)}}number of panel groups (1 for time series){p_end}
{synopt:{cmd:e(lags)}}autoregressive lag order {it:p}{p_end}
{synopt:{cmd:e(r2)}}R-squared (within R-squared for panel models){p_end}
{synopt:{cmd:e(rmse)}}root mean squared error{p_end}
{synopt:{cmd:e(phi)}}error-correction speed of adjustment{p_end}
{synopt:{cmd:e(phi_se)}}delta-method standard error of {cmd:e(phi)}{p_end}
{synopt:{cmd:e(halflife)}}equilibrium adjustment half-life in periods{p_end}
{synopt:{cmd:e(spec_rad)}}spectral radius of AR companion matrix{p_end}
{synopt:{cmd:e(bounds_F)}}bounds-style Wald F-statistic for long-run levels{p_end}
{synopt:{cmd:e(penalize)}}shrinkage lambda used{p_end}
{synopt:{cmd:e(n_gaps)}}number of time gaps detected{p_end}

{p2col 5 22 26 2: Macros}{p_end}
{synopt:{cmd:e(cmd)}}{cmd:ardlflex}{p_end}
{synopt:{cmd:e(predict)}}{cmd:ardlflex_p}{p_end}
{synopt:{cmd:e(model_type)}}{cmd:ts}, {cmd:dfe}, or {cmd:pmg}{p_end}
{synopt:{cmd:e(depvar)}}dependent variable{p_end}
{synopt:{cmd:e(indepvars)}}effective independent variables{p_end}
{synopt:{cmd:e(alags)}}distributed lag orders{p_end}
{synopt:{cmd:e(breaks)}}structural break period(s){p_end}
{synopt:{cmd:e(gapmode)}}gap handling mode{p_end}
{synopt:{cmd:e(vce)}}variance estimator type{p_end}

{p2col 5 22 26 2: Matrices}{p_end}
{synopt:{cmd:e(b)}}coefficient vector{p_end}
{synopt:{cmd:e(V)}}variance-covariance matrix{p_end}
{synopt:{cmd:e(theta)}}long-run equilibrium multipliers{p_end}
{synopt:{cmd:e(theta_se)}}delta-method standard errors of {cmd:e(theta)}{p_end}
{synopt:{cmd:e(fe)}}panel unit fixed effects (panel models){p_end}
{synopt:{cmd:e(resid_pool)}}estimation residuals stored for bootstrap forecasting{p_end}
{p2colreset}{...}

{title:Author}

{pstd}
Samuel Asumadu Sarkodie, Ph.D., Ph.D.{break}
El99Link Research and Technologies LTD, Kumasi, Ghana{break}
ORCID: {browse "https://orcid.org/0000-0001-5035-5983":https://orcid.org/0000-0001-5035-5983}{break}
Email: {browse "mailto:asumadusarkodiesamuel@yahoo.com":asumadusarkodiesamuel@yahoo.com}{break}
Repository: {browse "https://github.com/azontoghost/ardlflex":https://github.com/azontoghost/ardlflex}{break}
Web Hub: {browse "https://ardlflex.el99link.com":https://ardlflex.el99link.com}


{marker citation}{...}
{title:Suggested Citation}

{pstd}
If you use {cmd:ardlflex} in published research, please cite the archived software release:

{pstd}
Sarkodie, S. A. (2026). {it:ardlflex: A Unified Cross-Language Suite for Regularized, Nonlinear, Instrumental-Variable, and Spatial ARDL Econometrics} (Version 1.0.0) [Computer software]. Zenodo. {browse "https://doi.org/10.5281/zenodo.24721184":https://doi.org/10.5281/zenodo.24721184}

