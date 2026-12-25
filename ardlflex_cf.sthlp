{smcl}
{* *! version 1.0.0  24nov2026}{...}
{viewerjumpto "Syntax" "ardlflex_cf##syntax"}{...}
{viewerjumpto "Description" "ardlflex_cf##description"}{...}
{viewerjumpto "Options" "ardlflex_cf##options"}{...}
{viewerjumpto "Examples" "ardlflex_cf##examples"}{...}
{viewerjumpto "Stored results" "ardlflex_cf##results"}{...}
{title:Title}

{phang}
{bf:ardlflex_cf} {hline 2} Dynamic Counterfactual Policy & Structural-Break Simulation after {helpb ardlflex}


{marker syntax}{...}
{title:Syntax}

{p 8 17 2}
{cmd:ardlflex_cf}{cmd:,} [{opt sh:ock(varname = #)} | {opt nobr:eak}] [{it:options}]

{synoptset 26 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt sh:ock(varname = #)}}apply a level (or percentage with {opt pct}) counterfactual shock to {it:varname}{p_end}
{synopt:{opt pct}}interpret shock magnitude as a percentage change (e.g., {cmd:10} = +10%){p_end}
{synopt:{opt dur:ation(#)}}duration of transitory shock in periods; {cmd:0} (default) = permanent shock{p_end}
{synopt:{opt nobr:eak}}counterfactual world in which estimated structural break(s) never occurred{p_end}
{synopt:{opt s:tart(spec)}}period when counterfactual begins (default: end+1 for shock, or break date for {cmd:nobreak}){p_end}
{synopt:{opt h:orizon(#)}}number of periods to simulate; default is {cmd:8}{p_end}
{synopt:{opt exog(hold|drift)}}baseline future exogenous path rule when simulating out-of-sample{p_end}
{synopt:{opt r:eps(#)}}parametric Monte Carlo draws from N(e(b), e(V)) for effect CIs; default is {cmd:300}{p_end}
{synopt:{opt l:evel(#)}}confidence level; default is {cmd:95}{p_end}
{synopt:{opt p:anel(#)}}restrict simulation to a single panel unit ID{p_end}
{synopt:{opt sav:ing(filename[, replace])}}save counterfactual paths and treatment effects to a Stata dataset{p_end}
{synopt:{opt s:eed(#)}}random number seed for reproducible Monte Carlo intervals{p_end}
{synoptline}


{marker description}{...}
{title:Description}

{pstd}
{cmd:ardlflex_cf} simulates dynamic baseline ({it:y_base}) and counterfactual ({it:y_cf}) trajectories from an estimated {helpb ardlflex} model. It computes the period-by-period {bf:counterfactual treatment effect} ({it:y_cf - y_base}), the {bf:cumulative impact}, and parametric Monte Carlo confidence intervals drawn from the estimated parameter covariance matrix {cmd:e(V)}.

{pstd}
Two core counterfactual experiments are supported (and may be combined):

{phang2}
1. {bf:Policy Shock Simulation ({opt shock()})}: Evaluates permanent or transitory level or percentage interventions on any exogenous regressor, either historically in-sample (using observed regressor paths as baseline) or forward out-of-sample.

{phang2}
2. {bf:No-Break Historical Counterfactual ({opt nobreak})}: Answers "what would {depvar} have been had the structural break(s) in {cmd:e(breaks)} never occurred?" by suppressing break regime shifts in the counterfactual world.


{marker examples}{...}
{title:Examples}

{pstd}Permanent +2 unit policy shock to x1 over 10 periods:{p_end}
{phang2}{cmd:. ardlflex_cf, shock(x1 = 2) horizon(10) reps(500) seed(123)}{p_end}

{pstd}Transitory +15% shock to x1 lasting 3 periods starting at 2019q1:{p_end}
{phang2}{cmd:. ardlflex_cf, shock(x1 = 15) pct duration(3) start(2019q1) horizon(12)}{p_end}

{pstd}Historical counterfactual removing the 2020q1 structural break:{p_end}
{phang2}{cmd:. ardlflex y x1 x2, lags(2) alags(1) breaks(2020q1)}{p_end}
{phang2}{cmd:. ardlflex_cf, nobreak horizon(8) reps(500) saving(nobreak_cf.dta, replace)}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:ardlflex_cf} stores the following in {cmd:r()}:

{synoptset 20 tabbed}{...}
{synopt:{cmd:r(cf)}}matrix with columns {cmd:panel_id time horizon y_base y_cf effect cum_effect effect_se effect_lo effect_hi}{p_end}
{synopt:{cmd:r(horizon)}}simulation horizon{p_end}
{synopt:{cmd:r(reps)}}number of Monte Carlo draws{p_end}
{synopt:{cmd:r(level)}}confidence level{p_end}
{p2colreset}{...}

{title:Author}

{pstd}
Samuel Asumadu Sarkodie, Ph.D., Ph.D.{break}
El99Link Research and Technologies LTD, Kumasi, Ghana{break}
Email: {browse "mailto:asumadusarkodiesamuel@yahoo.com":asumadusarkodiesamuel@yahoo.com}
