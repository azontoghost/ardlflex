{smcl}
{* *! version 1.0.0  24nov2026}{...}
{title:Title}
{phang}{bf:ardlflex_spillover} {hline 2} Direct vs. Indirect Cross-Unit Spillover Decomposition after {helpb ardlflex}

{title:Syntax}
{p 8 17 2}{cmd:ardlflex_spillover}{cmd:,} {opt v:ar(varname)} [{opt sp:ill(varname)} {opt h:orizon(#)} {opt r:eps(#)} {opt l:evel(#)} {opt s:eed(#)}]

{title:Description}
{pstd}Decomposes Total Effect = Direct Own-Unit Effect + Indirect Cross-Unit Spillover Effect (auto-detecting {cmd:_ardl_csa_var} after CS-ARDL or accepting any spatial/network variable in {cmd:spill()}), reporting Spillover Share and Monte Carlo CIs.

{title:Examples}
{phang2}{cmd:. ardlflex y x1 x2, lags(1) alags(1) dfe csa}{p_end}
{phang2}{cmd:. ardlflex_spillover, var(x1) horizon(10) reps(400)}{p_end}
{phang2}{cmd:. ardlflex_plot, type(spillover) var(x1) horizon(10) export("fig_spillover.pdf, replace")}{p_end}

{title:Author}

{pstd}
Samuel Asumadu Sarkodie, Ph.D., Ph.D.{break}
El99Link Research and Technologies LTD, Kumasi, Ghana{break}
Email: {browse "mailto:asumadusarkodiesamuel@yahoo.com":asumadusarkodiesamuel@yahoo.com}
