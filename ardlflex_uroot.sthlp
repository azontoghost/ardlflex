{smcl}
{* *! version 1.0.0  24nov2026}{...}
{title:Title}
{phang}{bf:ardlflex_uroot} {hline 2} Novel Unit Root & Order-of-Integration Pre-Testing Suite for {helpb ardlflex}

{title:Syntax}
{p 8 17 2}{cmd:ardlflex_uroot} {varlist} {ifin} [{cmd:,} {opt l:ags(#)} {opt tr:end} {opt enet} {opt nobr:eak}]

{title:Description}
{pstd}Automatically checks ARDL I(0)/I(1) validity (and warns against I(2) variables) using 4 novel tests: Gap-Safe ADF, Zivot-Andrews Endogenous Break scan, Lag-Decay Elastic-Net Shrinkage ADF ({cmd:enet}), and second-generation Pesaran CIPS for {cmd:xtset} panels.

{title:Examples}
{phang2}{cmd:. ardlflex_uroot y x1 x2, lags(2) trend}{p_end}
{phang2}{cmd:. ardlflex_uroot y x1 x2, lags(4) enet}{p_end}

{title:Author}

{pstd}
Samuel Asumadu Sarkodie, Ph.D., Ph.D.{break}
El99Link Research and Technologies LTD, Kumasi, Ghana{break}
Email: {browse "mailto:asumadusarkodiesamuel@yahoo.com":asumadusarkodiesamuel@yahoo.com}
