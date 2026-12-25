{smcl}
{* *! version 1.0.0  24nov2026}{...}
{viewerjumpto "Syntax" "ardlflex_fcast##syntax"}{...}
{viewerjumpto "Description" "ardlflex_fcast##description"}{...}
{viewerjumpto "Options" "ardlflex_fcast##options"}{...}
{viewerjumpto "Examples" "ardlflex_fcast##examples"}{...}
{viewerjumpto "Stored results" "ardlflex_fcast##results"}{...}
{title:Title}

{phang}
{bf:ardlflex_fcast} {hline 2} Dynamic Multi-Step Scenario Forecasting after {helpb ardlflex}


{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmd:ardlflex_fcast}{cmd:,} {opt s:teps(#)} [{it:options}]

{synoptset 26 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt s:teps(#)}}number of forecast horizons (required){p_end}
{synopt:{opt o:rigin(spec)}}forecast origin period (default: last non-missing observation){p_end}
{synopt:{opt exog(rule)}}exogenous regressor rule: {cmd:hold} (default), {cmd:drift}, {cmd:ar}, {cmd:frame(name)}, or {cmd:var(spec)}{p_end}
{synopt:{opt ci:_method(method)}}forecast interval method: {cmd:analytic} (default) or {cmd:bootstrap}{p_end}
{synopt:{opt r:eps(#)}}number of bootstrap replications; default is {cmd:500}{p_end}
{synopt:{opt l:evel(#)}}confidence level; default is {cmd:95}{p_end}
{synopt:{opt p:anel(#)}}restrict panel forecast output to a single panel unit ID{p_end}
{synopt:{opt sav:ing(filename[, replace])}}save complete forecast results to a Stata dataset{p_end}
{synopt:{opt s:eed(#)}}random number seed for reproducible bootstrap intervals{p_end}
{synoptline}


{marker description}{...}
{title:Description}

{pstd}
{cmd:ardlflex_fcast} computes dynamic multi-step-ahead forecasts from the most recently estimated {helpb ardlflex} time-series or panel model. It automatically carries forward active structural break regime states, applies panel unit fixed effects ({cmd:e(fe)}), and propagates forecast uncertainty analytically via MA(infinity) impulse weights or via empirical residual bootstrapping.


{marker options}{...}
{title:Options}

{phang}
{opt steps(#)} specifies the number of periods {it:H} >= 1 to forecast forward.

{phang}
{opt origin(spec)} sets the forecast origin period (numeric or Stata date literal such as {cmd:2022q4}). Useful for out-of-sample rolling or backtesting validation.

{phang}
{opt exog(rule)} determines how future exogenous regressor paths {it:X_{T+h}} are generated:

{phang2}{cmd:hold} keeps each regressor constant at its last observed value {it:X_T}.{p_end}
{phang2}{cmd:drift} extrapolates each regressor linearly using its recent average period-to-period change.{p_end}
{phang2}{cmd:ar} fits an auxiliary AR(1) process to each regressor and iterates it forward dynamically.{p_end}
{phang2}{cmd:frame(framename)} reads user-supplied scenario paths from Stata frame {it:framename}.{p_end}
{phang2}{cmd:var(spec)} reads already-populated future regressor rows from the active dataset.{p_end}

{phang}
{opt ci_method(analytic|bootstrap)} chooses between asymptotic MA(infinity) variance propagation and empirical residual bootstrap percentile intervals.


{marker examples}{...}
{title:Examples}

{phang2}{cmd:. ardlflex y x1 x2, lags(2) alags(1 2) breaks(2020q1)}{p_end}
{phang2}{cmd:. ardlflex_fcast, steps(8) exog(drift) ci_method(bootstrap) reps(500) seed(42)}{p_end}
{phang2}{cmd:. ardlflex_fcast, steps(6) exog(frame(my_scenario)) saving(fcast_out.dta, replace)}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:ardlflex_fcast} stores the following in {cmd:r()}:

{synoptset 20 tabbed}{...}
{synopt:{cmd:r(forecast)}}matrix with columns {cmd:panel_id time step forecast se ci_lo ci_hi}{p_end}
{synopt:{cmd:r(steps)}}number of forecast steps{p_end}
{synopt:{cmd:r(level)}}confidence level{p_end}
{synopt:{cmd:r(exog)}}exogenous path rule used{p_end}
{synopt:{cmd:r(ci_method)}}confidence interval method used{p_end}
{p2colreset}{...}

{title:Author}

{pstd}
Samuel Asumadu Sarkodie, Ph.D., Ph.D.{break}
El99Link Research and Technologies LTD, Kumasi, Ghana{break}
Email: {browse "mailto:asumadusarkodiesamuel@yahoo.com":asumadusarkodiesamuel@yahoo.com}
