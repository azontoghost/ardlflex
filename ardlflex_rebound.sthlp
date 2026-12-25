{smcl}
{* *! version 1.0.0  24nov2026}{...}
{title:Title}
{phang}{bf:ardlflex_rebound} {hline 2} Dynamic & Asymmetric Rebound Effect Estimator after {helpb ardlflex}

{title:Syntax}
{p 8 17 2}{cmd:ardlflex_rebound}{cmd:,} {opt v:ar(varname)} [{opt b:ench(#)} {opt h:orizon(#)} {opt r:eps(#)} {opt l:evel(#)} {opt s:eed(#)}]

{title:Description}
{pstd}Computes dynamic rebound elasticities R_h = 1 + M_{k,h} / benchmark across horizons 0..H with Monte Carlo CIs from N(e(b), e(V)), automatically classifying Super-Conservation (R < 0), Partial Rebound (0 <= R < 1), and Backfire / Jevons Paradox (R >= 1).

{title:Examples}
{phang2}{cmd:. ardlflex_rebound, var(eff_gain) bench(1.0) horizon(12) reps(500)}{p_end}
{phang2}{cmd:. ardlflex_plot, type(rebound) var(eff_gain) horizon(12) export("fig_rebound.pdf, replace")}{p_end}

{title:Author}

{pstd}
Samuel Asumadu Sarkodie, Ph.D., Ph.D.{break}
El99Link Research and Technologies LTD, Kumasi, Ghana{break}
Email: {browse "mailto:asumadusarkodiesamuel@yahoo.com":asumadusarkodiesamuel@yahoo.com}
