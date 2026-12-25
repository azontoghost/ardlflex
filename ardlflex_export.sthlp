{smcl}
{* *! version 1.0.0  24nov2026}{...}
{title:Title}

{phang}
{bf:ardlflex_export} {hline 2} Publication-Ready Table Exporter for {helpb ardlflex}

{title:Syntax}

{p 8 17 2}
{cmd:ardlflex_export} {cmd:using} {it:filename} [{cmd:,} {opt f:ormat(tex|md|csv|rtf)} {opt ti:tle(string)} {opt d:ec(#)} {opt rep:lace}]

{title:Description}

{pstd}
{cmd:ardlflex_export} exports a complete three-panel publication table (Panel A: Long-Run Multipliers & EC Speed; Panel B: Short-Run ARDL Dynamics; Panel C: Model, Bounds, and Panel IV Diagnostics) with significance stars to LaTeX ({cmd:booktabs}), Word-compatible RTF, Markdown, or CSV. Format is auto-detected from the file extension if omitted.

{title:Examples}

{phang2}{cmd:. ardlflex_export using "table1_ardl.tex", title("Main ARDL Estimates") replace}{p_end}
{phang2}{cmd:. ardlflex_export using "table1_ardl.rtf", dec(3) replace}{p_end}
{phang2}{cmd:. ardlflex_export using "table1_ardl.md", replace}{p_end}

{title:Author}

{pstd}
Samuel Asumadu Sarkodie, Ph.D., Ph.D.{break}
El99Link Research and Technologies LTD, Kumasi, Ghana{break}
Email: {browse "mailto:asumadusarkodiesamuel@yahoo.com":asumadusarkodiesamuel@yahoo.com}
