{smcl}
{* *! version 1.0.0  24nov2026}{...}
{title:Title}

{phang}
{bf:ardlflex_export} {hline 2} Publication-Ready Table Exporter for {helpb ardlflex}

{title:Syntax}

{p 8 17 2}
{cmd:ardlflex_export} [{it:namelist}] {cmd:using} {it:filename} [{cmd:,} {opt f:ormat(tex|md|csv|rtf|docx)} {opt ti:tle(string)} {opt d:ec(#)} {opt rep:lace}]

{p 8 17 2}
{cmd:ardlflex_postlr} [{cmd:,} {opt sr} {opt eq:uations} {opt l:evel(#)}]

{title:Description}

{pstd}
{cmd:ardlflex_export} exports a complete three-panel publication table (Panel A: Long-Run Equilibrium Multipliers & EC Speed; Panel B: Short-Run ARDL Dynamics; Panel C: Error-Correction & Model Diagnostics including Bounds Wald {it:F}, Half-Life, Spectral Radius, and Panel IV diagnostics) with significance stars to LaTeX ({cmd:booktabs}), native Microsoft Word ({cmd:.docx} via {cmd:putdocx}), Word-compatible RTF ({cmd:.rtf} or {cmd:.doc}), Markdown, or CSV. Format is auto-detected from the file extension if omitted. Supplying stored estimation names ({it:namelist}) produces a side-by-side multi-model long-run comparison table.

{pstd}
{cmd:ardlflex_postlr} reposts the Error-Correction Speed ({cmd:e(phi)}) and Long-Run Equilibrium Multipliers ({cmd:e(theta)}, {cmd:e(theta_se)})—and optionally Short-Run ECM coefficients ({opt sr})—directly into {cmd:e(b)} and {cmd:e(V)} while preserving {cmd:e(bounds_F)}, {cmd:e(halflife)}, and {cmd:e(spec_rad)}. This allows third-party Word/LaTeX exporters such as {cmd:outreg2}, {cmd:asdoc}, and {cmd:esttab} to export long-run equilibrium tables directly.

{title:Examples}

{phang2}{cmd:. ardlflex_export using "table1_ardl.tex", title("Main ARDL Estimates") replace}{p_end}
{phang2}{cmd:. ardlflex_export using "table1_ardl.docx", dec(3) replace}{p_end}
{phang2}{cmd:. ardlflex_export m1 m2 using "comparison.docx", replace}{p_end}
{phang2}{cmd:. ardlflex_postlr}{p_end}
{phang2}{cmd:. outreg2 using "lr_table.doc", replace addstat(Bounds F, e(bounds_F), Half-Life, e(halflife))}{p_end}

{title:Author}

{pstd}
Samuel Asumadu Sarkodie, Ph.D., Ph.D.{break}
El99Link Research and Technologies LTD, Kumasi, Ghana{break}
Email: {browse "mailto:asumadusarkodiesamuel@yahoo.com":asumadusarkodiesamuel@yahoo.com}
