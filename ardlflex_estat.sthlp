{smcl}
{* *! version 1.0.0  24nov2026}{...}
{title:Title}

{phang}
{bf:estat} {hline 2} Postestimation Diagnostics Suite for {helpb ardlflex}

{title:Syntax}

{p 8 17 2}{cmd:estat cd} {hline 2} 4-test Cross-Sectional Dependence battery (Pesaran CD, LM_adj, CD_w+, BKP exponent alpha){p_end}
{p 8 17 2}{cmd:estat moran} [{cmd:,} {opt wm:at(matname)}] {hline 2} Panel Moran's I test for residual spatial autocorrelation{p_end}
{p 8 17 2}{cmd:estat cusum} {hline 2} OLS-CUSUM, CUSUMSQ & Panel Cross-Unit Stability CUSUM{p_end}
{p 8 17 2}{cmd:estat verify} {hline 2} Residual verification battery (AR1 LM, ARCH, Jarque-Bera, Ramsey RESET){p_end}
{p 8 17 2}{cmd:estat bounds} [{cmd:,} {opt r:eps(#)} {opt s:eed(#)}] {hline 2} PSS/KS response-surface & residual bootstrap cointegration bounds test{p_end}
{p 8 17 2}{cmd:estat combined} [{varlist}] [{cmd:,} {opt w:eights(numlist)} {opt l:evel(#)}] {hline 2} All 3 standards: Joint Wald chi2, Net Sum, and 1-SD / Weighted LR & SR effects{p_end}
{p 8 17 2}{cmd:estat asymmetry} {hline 2} Joint & pairwise LR/SR Wald symmetry tests + regime elasticity ratios ({cmd:asymmetric()} / {cmd:qdecomp()}){p_end}
{p 8 17 2}{cmd:estat hausman} {hline 2} Hausman poolability test comparing PMG vs. DFE long-run multipliers{p_end}
{p 8 17 2}{cmd:estat backtest}{cmd:,} {opt o:rigin(spec)} {opt s:teps(#)} [{opt exog(rule)} {opt ci:_method(method)} {opt l:evel(#)} {opt p:anel(#)}]{p_end}
{p 8 17 2}{cmd:estat dm}{cmd:,} {opt o:rigin(spec)} {opt s:teps(#)} [{opt exog(rule)} {opt p:anel(#)}] {hline 2} Diebold-Mariano test vs. random walk{p_end}
{p 8 17 2}{cmd:estat all} {hline 2} Run all applicable diagnostics{p_end}

{title:Description}

{pstd}
{cmd:estat} after {helpb ardlflex} provides a comprehensive suite of postestimation diagnostic, specification, stability, and out-of-sample validation tests for both time-series and panel ARDL models:

{phang2}{cmd:estat cd} runs a 4-test cross-sectional dependence battery on panel residuals: Pesaran CD, Bias-Corrected Scaled LM (LM_adj), Power-Enhanced Weak CD (CD_w+), and the Bailey-Kapetanios-Pesaran exponent of cross-sectional dependence (alpha_hat).{p_end}
{phang2}{cmd:estat cusum} evaluates parameter mean and variance stability via OLS-CUSUM, CUSUMSQ, and (for panels) Panel Cross-Unit Stability CUSUM.{p_end}
{phang2}{cmd:estat verify} runs a residual verification battery covering AR(1) serial correlation LM, ARCH(1) heteroskedasticity, Jarque-Bera normality, and Ramsey RESET functional form.{p_end}
{phang2}{cmd:estat asymmetry} performs Wald tests of long-run pass-through symmetry (H0: theta+ = theta-) after {cmd:asymmetric()} estimation.{p_end}
{phang2}{cmd:estat hausman} tests long-run poolability between PMG and DFE panel estimators.{p_end}
{phang2}{cmd:estat backtest} and {cmd:estat dm} evaluate multi-step out-of-sample forecast accuracy (RMSE, MAE, MAPE, empirical CI coverage, and Diebold-Mariano significance vs. a random-walk benchmark).{p_end}

{title:Examples}

{phang2}{cmd:. estat cd}{p_end}
{phang2}{cmd:. estat hausman}{p_end}
{phang2}{cmd:. estat asymmetry}{p_end}
{phang2}{cmd:. estat backtest, origin(2022q4) steps(8) exog(drift) ci_method(conformal)}{p_end}

{title:Author}

{pstd}
Samuel Asumadu Sarkodie, Ph.D., Ph.D.{break}
El99Link Research and Technologies LTD, Kumasi, Ghana{break}
Email: {browse "mailto:asumadusarkodiesamuel@yahoo.com":asumadusarkodiesamuel@yahoo.com}
