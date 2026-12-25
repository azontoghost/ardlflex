{smcl}
{* *! version 1.0.0  24nov2026}{...}
{title:Title}
{phang}{bf:ardlflex_displace} {hline 2} Replacement, Displacement & Crowding-Out/In Engine after {helpb ardlflex}

{title:Syntax}
{p 8 17 2}{cmd:ardlflex_displace}{cmd:,} {opt n:ew(varname)} {opt o:ld(varname)} [{opt h:orizon(#)} {opt r:eps(#)} {opt l:evel(#)} {opt s:eed(#)}]

{title:Description}
{pstd}Computes the Marginal Displacement Ratio MDR_h = -M_{new,h} / M_{old,h} and Net Substitution path across horizons 0..H with Monte Carlo CIs, classifying Crowding-In (MDR < 0), Partial Displacement (0 < MDR < 1), Full Replacement (MDR ~ 1), and Over-Displacement / Crowding-Out (MDR > 1).

{title:Examples}
{phang2}{cmd:. ardlflex_displace, new(clean_energy) old(fossil_energy) horizon(12) reps(500)}{p_end}
{phang2}{cmd:. ardlflex_plot, type(displace) new(clean_energy) old(fossil_energy) export("fig_displace.pdf, replace")}{p_end}

{title:Author}

{pstd}
Samuel Asumadu Sarkodie, Ph.D., Ph.D.{break}
El99Link Research and Technologies LTD, Kumasi, Ghana{break}
Email: {browse "mailto:asumadusarkodiesamuel@yahoo.com":asumadusarkodiesamuel@yahoo.com}
