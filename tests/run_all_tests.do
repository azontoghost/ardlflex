*! run_all_tests.do -- Master unit test runner for the ardlflex Stata package
version 16.0
clear all
set more off

/* Prepend parent package directory to adopath and index compiled Mata library */
adopath ++ ".."
mata: mata mlib index

di as txt "{hline 70}"
di as txt "  Running ardlflex Complete Unit Test Suite"
di as txt "{hline 70}"

do test_ts_basic.do
do test_shrinkage.do
do test_breaks_gaps.do
do test_panel_pmg_dfe.do
do test_fcast_cf.do
do test_advanced_features.do
do test_novel_modules.do
do test_nonlinear_qdecomp.do
do test_spatial_panel.do
do test_ux_export_report.do

di as txt "{hline 70}"
di as result "  ALL 10 TEST SUITES PASSED SUCCESSFULLY!"
di as txt "{hline 70}"
