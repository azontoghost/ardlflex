{smcl}
{* *! version 1.0.0  24nov2026}{...}
{title:Title}

{phang}
{bf:ardlflex_export} {hline 2} Publication-Ready Table Exporter for {helpb ardlflex}

{title:Syntax}

{p 8 17 2}
{cmd:ardlflex_export} [{it:namelist}] {cmd:using} {it:filename} [{cmd:,} {opt f:ormat(tex|md|csv|rtf|docx)} {opt ti:tle(string)} {opt d:ec(#)} {opt rep:lace} {opt app:end} {opt lr:only} {opt side:way} {opt pv:alue}]

{p 8 17 2}
{cmd:ardlflex_postlr} [{cmd:,} {opt sr} {opt all} {opt eq:uations} {opt l:evel(#)}]

{title:Description}

{pstd}
{cmd:ardlflex_export} exports a complete three-panel publication table (Panel A: Long-Run Equilibrium Multipliers & EC Speed; Panel B: Short-Run ARDL Dynamics; Panel C: Error-Correction & Model Diagnostics including Bounds Wald {it:F}, Half-Life, Spectral Radius, and Panel IV diagnostics) with significance stars to LaTeX ({cmd:booktabs}), native Microsoft Word ({cmd:.docx} via {cmd:putdocx}), Word-compatible RTF ({cmd:.rtf} or {cmd:.doc}), Markdown, or CSV. Format is auto-detected from the file extension if omitted. Native {cmd:.docx}, {cmd:.tex}, {cmd:.md}, and {cmd:.csv} exports support {opt append} to stack multiple models into a single document. Supplying stored estimation names ({it:namelist}) produces a side-by-side multi-model comparison table; specify {opt sideway} to place standard errors—or {it:p}-values with {opt pvalue}—beside coefficients in adjacent columns, and {opt lronly} to omit Panel B.

{pstd}
{cmd:ardlflex_postlr} reposts the Error-Correction Speed ({cmd:e(phi)}) and Long-Run Equilibrium Multipliers ({cmd:e(theta)}, {cmd:e(theta_se)}) directly into {cmd:e(b)} and {cmd:e(V)} while preserving {cmd:e(bounds_F)}, {cmd:e(halflife)}, and {cmd:e(spec_rad)}. Specify {opt sr} to also include Short-Run ECM differences or {opt all} to include all Short-Run ARDL lags and intercept alongside Long-Run Multipliers in {cmd:outreg2}, {cmd:asdoc}, and {cmd:esttab}.

{title:Examples}

{phang2}{cmd:. ardlflex_export using "table1_ardl.tex", title("Main ARDL Estimates") replace}{p_end}
{phang2}{cmd:. ardlflex_export using "table1_ardl.docx", title("Model 1") replace}{p_end}
{phang2}{cmd:. ardlflex_export using "table1_ardl.docx", title("Model 2") append}{p_end}
{phang2}{cmd:. ardlflex_export Model1 Model2 using "comparison.docx", sideway pvalue replace}{p_end}
{phang2}{cmd:. ardlflex_postlr, all}{p_end}
{phang2}{cmd:. outreg2 using "lr_sr_table.doc", replace addstat(Bounds F, e(bounds_F), Half-Life, e(halflife), Spectral Radius, e(spec_rad))}{p_end}

{title:Author}

{pstd}
Samuel Asumadu Sarkodie, Ph.D., Ph.D.{break}
El99Link Research and Technologies LTD, Kumasi, Ghana{break}
Email: {browse "mailto:asumadusarkodiesamuel@yahoo.com":asumadusarkodiesamuel@yahoo.com}
