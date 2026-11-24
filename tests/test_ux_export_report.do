*! test_ux_export_report.do -- Unit tests for Multi-Model Export, Journal Plot Styles,
*! One-Command HTML Executive Report (ardlflex_report), and Interactive Demo (ardlflex_demo)
version 16.0
clear all
set seed 202612

di as txt "=== Running test_ux_export_report.do ==="

/* 1. Multi-model side-by-side comparison export (LaTeX, MD, CSV) */
set obs 100
gen date = tq(2000q1) + _n - 1
format date %tq
tsset date
gen double x1 = rnormal(0, 1)
gen double x2 = rnormal(0, 1)
gen double y  = 0
quietly replace y = 1.0 + 0.5*L.y + 0.7*x1 + 0.4*x2 + rnormal(0, 0.3) in 2/100

ardlflex y x1 x2, lags(1) alags(0)
assert e(df_r) > 0
estimates store M1_OLS

ardlflex y x1 x2, lags(2) alags(1) vce(hac nw 4)
estimates store M2_HAC

ardlflex_export M1_OLS M2_HAC using "tmp_multi.tex", title("Comparison") replace
ardlflex_export M1_OLS M2_HAC using "tmp_multi.md",  replace
ardlflex_export M1_OLS M2_HAC using "tmp_multi.csv", replace
confirm file "tmp_multi.tex"
confirm file "tmp_multi.md"
confirm file "tmp_multi.csv"
capture erase "tmp_multi.tex"
capture erase "tmp_multi.md"
capture erase "tmp_multi.csv"

/* 2. Journal plot theme presets (aer, nature, econometrica, bw) */
ardlflex_plot, type(multiplier) var(x1) horizon(8) style(bw) export("tmp_bw.png, replace width(1000)")
confirm file "tmp_bw.png"
capture erase "tmp_bw.png"

/* 3. One-command HTML Executive Empirical Report */
ardlflex_report using "tmp_exec_report.html", title("Test Report") replace
confirm file "tmp_exec_report.html"
capture erase "tmp_exec_report.html"

/* 4. Interactive Demo Showcase (noplot mode for headless test) */
ardlflex_demo, noplot

di as result "PASSED: test_ux_export_report.do"
