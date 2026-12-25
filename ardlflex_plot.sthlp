{smcl}
{* *! version 1.0.0  24nov2026}{...}
{title:Title}

{phang}
{bf:ardlflex_plot} {hline 2} Publication-Quality Graphics Engine for {helpb ardlflex}

{title:Syntax}

{p 8 17 2}
{cmd:ardlflex_plot}{cmd:,} {opt t:ype(plottype)} [{it:options}]

{synoptset 26 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt t:ype(plottype)}}required plot type: {cmd:multiplier}, {cmd:asymmetry}, {cmd:regimes}, {cmd:fcast}, {cmd:cf}, {cmd:tvp}, {cmd:fit}, {cmd:cusum}, {cmd:rebound}, {cmd:spillover}, or {cmd:displace}{p_end}
{synopt:{opt v:ar(varname)}}regressor for {cmd:multiplier}, {cmd:asymmetry}, or {cmd:tvp} plots{p_end}
{synopt:{opt h:orizon(#)}}horizon for multiplier, asymmetry, or counterfactual plots; default {cmd:16}{p_end}
{synopt:{opt s:teps(#)}}forecast horizon for {cmd:type(fcast)}; default {cmd:8}{p_end}
{synopt:{opt exog(rule)}}exogenous rule ({cmd:hold}, {cmd:drift}, {cmd:ar}, {cmd:frame()}); default {cmd:hold}{p_end}
{synopt:{opt ci:_method(method)}}fan-chart CI method: {cmd:analytic}, {cmd:bootstrap}, or {cmd:conformal}{p_end}
{synopt:{opt sh:ock(varname = #)}}policy shock for {cmd:type(cf)}{p_end}
{synopt:{opt nobr:eak}}no-break counterfactual for {cmd:type(cf)}{p_end}
{synopt:{opt p:anel(#)}}panel unit ID to plot after panel estimation{p_end}
{synopt:{opt ti:tle(string)}}custom figure title{p_end}
{synopt:{opt sav:ing(filename[, replace])}}save Stata {cmd:.gph} graph file{p_end}
{synopt:{opt exp:ort(filename[, replace])}}export publication-ready figure (PDF, PNG, EPS, SVG){p_end}
{synoptline}

{title:Description}

{pstd}
{cmd:ardlflex_plot} generates journal-ready, colorblind-safe publication graphics directly from the most recently estimated {helpb ardlflex} time-series or panel model. Ten visualization types are supported:

{phang2}{cmd:multiplier} plots period impulses alongside the cumulative dynamic multiplier path and dashed long-run equilibrium asymptote.{p_end}
{phang2}{cmd:asymmetry} plots positive vs. negative cumulative pass-through curves with a shaded asymmetry gap ribbon.{p_end}
{phang2}{cmd:fcast} produces a multi-horizon fan-chart forecast combining historical actuals with 50%, 80%, and 95% analytic, bootstrap, or conformal prediction bands.{p_end}
{phang2}{cmd:cf} produces a two-panel counterfactual figure comparing baseline vs. counterfactual trajectories (top) and dynamic treatment effects with Monte Carlo CIs (bottom).{p_end}
{phang2}{cmd:tvp} plots the Gaussian-kernel time-varying long-run elasticity trajectory against the constant-parameter benchmark.{p_end}
{phang2}{cmd:fit} produces a two-panel diagnostic figure of actual vs. fitted values (with structural break markers) and the long-run disequilibrium term (ECT).{p_end}
{phang2}{cmd:cusum} plots dual-panel standardized CUSUM and CUSUMSQ parameter/variance stability charts with 5% critical boundaries.{p_end}
{phang2}{cmd:rebound} plots dynamic rebound percentages with Monte Carlo CIs and 0% (super-conservation) / 100% (backfire/Jevons) threshold lines.{p_end}
{phang2}{cmd:spillover} plots direct own-unit vs. indirect cross-unit spillover bars overlaid with the total cumulative effect.{p_end}
{phang2}{cmd:displace} plots the Marginal Displacement Ratio (MDR) path with Monte Carlo CIs and crowding-in (0) / full-replacement (1) reference lines.{p_end}

{title:Examples}

{phang2}{cmd:. ardlflex_plot, type(multiplier) var(x1) horizon(16) export("fig_mult.pdf, replace")}{p_end}
{phang2}{cmd:. ardlflex_plot, type(fcast) steps(8) exog(drift) ci_method(conformal) export("fig_fcast.png, replace width(2400)")}{p_end}
{phang2}{cmd:. ardlflex_plot, type(cf) nobreak horizon(10) reps(300) export("fig_cf.pdf, replace")}{p_end}
{phang2}{cmd:. ardlflex_plot, type(tvp) var(x1) export("fig_tvp.pdf, replace")}{p_end}
{phang2}{cmd:. ardlflex_plot, type(fit) export("fig_fit.pdf, replace")}{p_end}

{title:Author}

{pstd}
Samuel Asumadu Sarkodie, Ph.D., Ph.D.{break}
El99Link Research and Technologies LTD, Kumasi, Ghana{break}
Email: {browse "mailto:asumadusarkodiesamuel@yahoo.com":asumadusarkodiesamuel@yahoo.com}
