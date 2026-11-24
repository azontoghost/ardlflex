*! ardlflex_estat.ado -- Comprehensive Post-estimation Diagnostics & Verification Suite for ardlflex
*! Subcommands: estat cd | estat cusum | estat verify | estat asymmetry | estat hausman | estat backtest | estat dm | estat all
*! Version 1.1.0

program define ardlflex_estat, rclass
    version 16.0

    if "`e(cmd)'" != "ardlflex" {
        di as err "last estimates not found or not from {cmd:ardlflex}"
        exit 301
    }

    gettoken subcmd rest : 0, parse(" ,")
    local subcmd = lower(strtrim("`subcmd'"))

    if "`subcmd'" == "cd" {
        _ardlflex_estat_cd `rest'
        return add
    }
    else if "`subcmd'" == "cusum" {
        _ardlflex_estat_cusum `rest'
        return add
    }
    else if inlist("`subcmd'", "verify", "diag") {
        _ardlflex_estat_verify `rest'
        return add
    }
    else if inlist("`subcmd'", "asymmetry", "asym", "symmetry") {
        _ardlflex_estat_asym `rest'
        return add
    }
    else if inlist("`subcmd'", "bounds", "coint") {
        _ardlflex_estat_bounds `rest'
        return add
    }
    else if inlist("`subcmd'", "combined", "comb", "joint") {
        _ardlflex_estat_combined `rest'
        return add
    }
    else if inlist("`subcmd'", "moran", "spatial") {
        _ardlflex_estat_moran `rest'
        return add
    }
    else if inlist("`subcmd'", "hausman", "pool") {
        _ardlflex_estat_hausman `rest'
        return add
    }
    else if inlist("`subcmd'", "backtest", "bt") {
        _ardlflex_estat_backtest `rest'
        return add
    }
    else if "`subcmd'" == "dm" {
        _ardlflex_estat_dm `rest'
        return add
    }
    else if "`subcmd'" == "all" {
        _ardlflex_estat_verify
        return add
        _ardlflex_estat_cusum
        return add
        if "`e(panelvar)'" != "" {
            _ardlflex_estat_cd
            return add
            if inlist("`e(model_type)'", "pmg", "dfe") {
                _ardlflex_estat_hausman
                return add
            }
        }
        if "`e(asymmetric)'" != "" | "`e(qdecomp)'" != "" {
            _ardlflex_estat_asym
            return add
        }
    }
    else {
        di as err "unknown {cmd:estat} subcommand {cmd:`subcmd'}; use {cmd:cd}, {cmd:cusum}, {cmd:verify}, {cmd:bounds}, {cmd:asymmetry}, {cmd:hausman}, {cmd:backtest}, {cmd:dm}, or {cmd:all}"
        exit 198
    }
end

/* ----------------------------------------------------------------------------
   1. estat cd -- 4-Test Cross-Sectional Dependence Battery
   ---------------------------------------------------------------------------- */
program define _ardlflex_estat_cd, rclass
    if "`e(panelvar)'" == "" {
        di as err "{cmd:estat cd} requires panel {cmd:ardlflex} estimation"
        exit 198
    }

    tempvar e_res
    quietly predict double `e_res' if e(sample), residuals
    local idvar "`e(panelvar)'"
    local tvar  "`e(timevar)'"

    capture mata: mata which ardlflex_cd_battery()
    if _rc != 0 {
        capture findfile ardlflex_mata.mata
        if _rc == 0 quietly do "`r(fn)'"
    }

    mata: _ardlflex_estat_cd_run("`e_res'", "`idvar'", "`tvar'")

    local cd    = scalar(_ardlflex_cd_stat)
    local pval  = scalar(_ardlflex_cd_p)
    local arho  = scalar(_ardlflex_cd_rho)
    local lmadj = scalar(_ardlflex_cd_lm)
    local lmp   = scalar(_ardlflex_cd_lmp)
    local cdwp  = scalar(_ardlflex_cd_wp)
    local cdwpp = scalar(_ardlflex_cd_wpp)
    local ahat  = scalar(_ardlflex_cd_alpha)

    local str_cls "Weak (alpha < 0.5)"
    if !missing(`ahat') & `ahat' >= 0.75      local str_cls "Strong Common Factor (use csa)"
    else if !missing(`ahat') & `ahat' >= 0.50 local str_cls "Semi-Strong (consider csa)"

    di as txt ""
    di as txt "{hline 76}"
    di as txt "4-Test Cross-Sectional Dependence (CD) Battery on Panel Residuals"
    di as txt "{hline 76}"
    di as txt %36s "Test" " {c |}" %12s "Statistic" %12s "p-value"
    di as txt "{hline 37}{c +}{hline 38}"
    di as txt %36s "1. Pesaran CD" " {c |}" as res %12.4f `cd' %12.4f `pval'
    di as txt %36s "2. Bias-Corrected Scaled LM (LM_adj)" " {c |}" as res %12.4f `lmadj' %12.4f `lmp'
    di as txt %36s "3. Power-Enhanced Weak CD (CD_w+)" " {c |}" as res %12.4f `cdwp' %12.4f `cdwpp'
    di as txt "{hline 37}{c +}{hline 38}"
    di as txt "  Mean |rho_ij|       : " as res %8.4f `arho'
    di as txt "  4. BKP Exponent a^  : " as res %8.4f `ahat' as txt "   (" as res "`str_cls'" as txt ")"
    di as txt "{hline 76}"

    return scalar cd_stat  = `cd'
    return scalar cd_p     = `pval'
    return scalar cd_rho   = `arho'
    return scalar cd_lm    = `lmadj'
    return scalar cd_lmp   = `lmp'
    return scalar cd_wp    = `cdwp'
    return scalar cd_wpp   = `cdwpp'
    return scalar cd_alpha = `ahat'
    capture scalar drop _ardlflex_cd_stat _ardlflex_cd_p _ardlflex_cd_rho _ardlflex_cd_lm _ardlflex_cd_lmp _ardlflex_cd_wp _ardlflex_cd_wpp _ardlflex_cd_alpha
end

/* ----------------------------------------------------------------------------
   2. estat cusum -- OLS-CUSUM, CUSUMSQ & Panel Cross-Unit Stability CUSUM
   ---------------------------------------------------------------------------- */
program define _ardlflex_estat_cusum, rclass
    tempvar e_res
    quietly predict double `e_res' if e(sample), residuals
    local idvar "`e(panelvar)'"
    local tvar  "`e(timevar)'"

    capture mata: mata which ardlflex_cusum_engine()
    if _rc != 0 {
        capture findfile ardlflex_mata.mata
        if _rc == 0 quietly do "`r(fn)'"
    }

    mata: _ardlflex_estat_cusum_run("`e_res'", "`idvar'", "`tvar'")

    tempname C
    matrix `C' = _ardlflex_cusum_mat
    local max_c  = scalar(_ardlflex_cusum_max)
    local max_sq = scalar(_ardlflex_cusumsq_max)
    local stab_c = scalar(_ardlflex_cusum_ok)
    local stab_s = scalar(_ardlflex_cusumsq_ok)

    local lbl = cond("`idvar'" != "", "Panel Cross-Unit Stability CUSUM & CUSUMSQ", "Time-Series OLS-CUSUM & CUSUMSQ Stability Tests")
    di as txt ""
    di as txt "{hline 76}"
    di as txt "`lbl'"
    di as txt "{hline 76}"
    di as txt "  Max |CUSUM| excursion      : " as res %8.4f `max_c' ///
       as txt "   (5% bound = 1.358) -> " as res cond(`stab_c' == 1, "STABLE", "INSTABILITY DETECTED")
    di as txt "  Max |CUSUMSQ - t/T| dev.   : " as res %8.4f `max_sq' ///
       as txt "   -> " as res cond(`stab_s' == 1, "VARIANCE STABLE", "VARIANCE SHIFT DETECTED")
    di as txt "  Tip: Run {cmd:ardlflex_plot, type(cusum)} for publication stability charts."
    di as txt "{hline 76}"

    matrix colnames `C' = time cusum lo5 hi5 cusumsq sq_lo5 sq_hi5
    return matrix cusum_mat = `C'
    return scalar cusum_max    = `max_c'
    return scalar cusum_stable = `stab_c'
    return scalar cusumsq_max  = `max_sq'
    return scalar cusumsq_stable = `stab_s'
    capture matrix drop _ardlflex_cusum_mat
    capture scalar drop _ardlflex_cusum_max _ardlflex_cusumsq_max _ardlflex_cusum_ok _ardlflex_cusumsq_ok
end

/* ----------------------------------------------------------------------------
   3. estat verify -- Model Verification Battery (AR LM, ARCH, JB, RESET)
   ---------------------------------------------------------------------------- */
program define _ardlflex_estat_verify, rclass
    tempvar e_res y_hat
    quietly predict double `e_res' if e(sample), residuals
    quietly predict double `y_hat' if e(sample), xb
    local idvar "`e(panelvar)'"

    capture mata: mata which ardlflex_verify_resids()
    if _rc != 0 {
        capture findfile ardlflex_mata.mata
        if _rc == 0 quietly do "`r(fn)'"
    }

    mata: _ardlflex_estat_verify_run("`e_res'", "`y_hat'", "`idvar'")

    local ar_s = scalar(_ver_ar_s)
    local ar_p = scalar(_ver_ar_p)
    local ac_s = scalar(_ver_ac_s)
    local ac_p = scalar(_ver_ac_p)
    local jb_s = scalar(_ver_jb_s)
    local jb_p = scalar(_ver_jb_p)
    local rs_f = scalar(_ver_rs_f)
    local rs_p = scalar(_ver_rs_p)

    di as txt ""
    di as txt "{hline 76}"
    di as txt "Model Verification & Specification Diagnostics Battery"
    di as txt "{hline 76}"
    di as txt %34s "Diagnostic Test" " {c |}" %12s "Statistic" %11s "p-value" %14s "Verdict (5%)"
    di as txt "{hline 35}{c +}{hline 40}"
    di as txt %34s "1. Serial Correlation LM (AR1)" " {c |}" as res %12.4f `ar_s' %11.4f `ar_p' %14s cond(`ar_p' >= 0.05, "Pass", "Check lags")
    di as txt %34s "2. ARCH(1) Heteroskedasticity" " {c |}" as res %12.4f `ac_s' %11.4f `ac_p' %14s cond(`ac_p' >= 0.05, "Pass", "Use robust/HAC")
    di as txt %34s "3. Jarque-Bera Normality" " {c |}" as res %12.4f `jb_s' %11.4f `jb_p' %14s cond(`jb_p' >= 0.05, "Pass", "Use bootstrap")
    di as txt %34s "4. Ramsey RESET Functional Form" " {c |}" as res %12.4f `rs_f' %11.4f `rs_p' %14s cond(`rs_p' >= 0.05, "Pass", "Check nonlin.")
    di as txt "{hline 76}"

    return scalar ar1_lm   = `ar_s'
    return scalar ar1_p    = `ar_p'
    return scalar arch_lm  = `ac_s'
    return scalar arch_p   = `ac_p'
    return scalar jb_chi2  = `jb_s'
    return scalar jb_p     = `jb_p'
    return scalar reset_F  = `rs_f'
    return scalar reset_p  = `rs_p'
    capture scalar drop _ver_ar_s _ver_ar_p _ver_ac_s _ver_ac_p _ver_jb_s _ver_jb_p _ver_rs_f _ver_rs_p
end

/* ----------------------------------------------------------------------------
   4. estat asymmetry -- Joint & Pairwise Long-Run/Short-Run Symmetry + Ratios
      Supports both 2-regime asymmetric() and multi-regime qdecomp()
   ---------------------------------------------------------------------------- */
program define _ardlflex_estat_asym, rclass
    if "`e(asymmetric)'" == "" & "`e(qdecomp)'" == "" {
        di as err "{cmd:estat asymmetry} requires a model estimated with {cmd:asymmetric()} or {cmd:qdecomp()}"
        exit 198
    }

    tempname th
    matrix `th' = e(theta)
    local xnames : colnames `th'

    /* Collect all decomposed variables (2-regime asymmetric + R-regime qdecomp) */
    local qd_list  "`e(qdecomp)'"
    local all_vars "`qd_list' `e(asymmetric)'"
    local all_vars = strtrim("`all_vars'")

    foreach v of local all_vars {
        local is_qdec : list v in qd_list
        local reg_indices ""
        local reg_labels  ""

        if `is_qdec' {
            local R = e(qdecomp_R)
            forvalues r = 1/`R' {
                local vr "_ardl_`v'_q`r'"
                local idx : list posof "`vr'" in xnames
                if `idx' > 0 {
                    local reg_indices "`reg_indices' `idx'"
                    local reg_labels  "`reg_labels' Q`r'"
                }
            }
        }
        else {
            local vp "_ardl_`v'_pos"
            local vn "_ardl_`v'_neg"
            local ip : list posof "`vp'" in xnames
            local in : list posof "`vn'" in xnames
            if `ip' > 0 & `in' > 0 {
                local reg_indices "`ip' `in'"
                local reg_labels  "(+) (-)"
            }
        }

        local R_found : word count `reg_indices'
        if `R_found' < 2 continue

        tempname rkmat
        matrix `rkmat' = J(1, `R_found', 0)
        forvalues r = 1/`R_found' {
            local wi : word `r' of `reg_indices'
            matrix `rkmat'[1, `r'] = `wi'
        }

        capture matrix drop _sym_pairs
        capture scalar drop _sym_lr_chi2 _sym_lr_p _sym_sr_chi2 _sym_sr_p _sym_df
        mata: ardlflex_regime_symmetry(st_matrix("e(b)")', st_matrix("e(V)"), st_numscalar("e(lags)"), st_matrix("e(q_lags)"), st_matrix("`rkmat'"))

        local lr_c2 = scalar(_sym_lr_chi2)
        local lr_p  = scalar(_sym_lr_p)
        local sr_c2 = scalar(_sym_sr_chi2)
        local sr_p  = scalar(_sym_sr_p)
        local df_s  = scalar(_sym_df)

        tempname PR
        matrix `PR' = _sym_pairs
        local np = rowsof(`PR')

        di as txt ""
        di as txt "{hline 86}"
        di as txt "Nonlinear Regime Symmetry & Asymmetry Ratios: " as res "`v'" as txt " (" as res `R_found' as txt " regimes)"
        di as txt "  Joint Long-Run Symmetry  Wald chi2(" as res `df_s' as txt ") = " as res %9.3f `lr_c2' as txt "  (p = " as res %6.4f `lr_p' as txt ") -> " as res cond(`lr_p' < 0.05, "ASYMMETRIC", "Symmetric")
        di as txt "  Joint Short-Run Symmetry Wald chi2(" as res `df_s' as txt ") = " as res %9.3f `sr_c2' as txt "  (p = " as res %6.4f `sr_p' as txt ") -> " as res cond(`sr_p' < 0.05, "ASYMMETRIC", "Symmetric")
        di as txt "{hline 86}"
        di as txt %12s "Pair (r,s)" " {c |}" %10s "LR (r)" %10s "LR (s)" %10s "LR Diff" %9s "P>|z|" %10s "Ratio r/s" %9s "SR p-val"
        di as txt "{hline 13}{c +}{hline 72}"

        forvalues p = 1/`np' {
            local ri  = `PR'[`p', 1]
            local si  = `PR'[`p', 2]
            local tr  = `PR'[`p', 3]
            local ts  = `PR'[`p', 4]
            local dlr = `PR'[`p', 5]
            local plr = `PR'[`p', 7]
            local rat = `PR'[`p', 8]
            local psr = `PR'[`p', 10]
            local lr_lbl : word `ri' of `reg_labels'
            local ls_lbl : word `si' of `reg_labels'
            di as txt %12s "`lr_lbl' vs `ls_lbl'" " {c |}" ///
               as res %10.4f `tr' %10.4f `ts' %10.4f `dlr' %9.4f `plr' %10.3f `rat' %9.4f `psr'
        }
        di as txt "{hline 86}"

        matrix colnames `PR' = r s theta_r theta_s diff_lr diff_se diff_p ratio_lr diff_sr sr_p
        return matrix pairs_`v'   = `PR'
        return scalar lr_chi2_`v' = `lr_c2'
        return scalar lr_p_`v'    = `lr_p'
        return scalar sr_chi2_`v' = `sr_c2'
        return scalar sr_p_`v'    = `sr_p'
        return scalar asym_p_`v'  = `lr_p'
        capture matrix drop _sym_pairs
        capture scalar drop _sym_lr_chi2 _sym_lr_p _sym_sr_chi2 _sym_sr_p _sym_df
    }
end

/* ----------------------------------------------------------------------------
   4B. estat bounds -- PSS/KS Response-Surface & Residual Bootstrap Cointegration Test
   ---------------------------------------------------------------------------- */
program define _ardlflex_estat_bounds, rclass
    syntax [, Reps(integer 0) Seed(integer 0) ]

    capture confirm matrix e(theta)
    if _rc != 0 {
        di as err "bounds cointegration test requires at least one independent variable"
        exit 301
    }
    if `seed' != 0 set seed `seed'

    local K     = colsof(e(theta))
    local N     = e(N)
    local F_obs = e(bounds_F)
    local t_obs = cond(e(phi_se) > 0, e(phi) / e(phi_se), .)

    tempname CV
    mata: st_matrix("`CV'", ardlflex_bounds_cv(`K', `N'))

    local f_i0_10 = `CV'[1, 1]
    local f_i1_10 = `CV'[1, 2]
    local f_i0_05 = `CV'[1, 3]
    local f_i1_05 = `CV'[1, 4]
    local f_i0_01 = `CV'[1, 5]
    local f_i1_01 = `CV'[1, 6]

    local t_i0_10 = `CV'[2, 1]
    local t_i1_10 = `CV'[2, 2]
    local t_i0_05 = `CV'[2, 3]
    local t_i1_05 = `CV'[2, 4]
    local t_i0_01 = `CV'[2, 5]
    local t_i1_01 = `CV'[2, 6]

    local dec_5 "Inconclusive"
    if `F_obs' > `f_i1_05' & `t_obs' < `t_i1_05'      local dec_5 "COINTEGRATED (reject H0 at 5%)"
    else if `F_obs' > `f_i1_05'                       local dec_5 "F-test rejects H0 (check t-bound)"
    else if `F_obs' < `f_i0_05'                       local dec_5 "No Cointegration (below I(0) bound)"

    di as txt ""
    di as txt "{hline 82}"
    di as txt "ARDL Bounds Cointegration Test (PSS / Kripfganz-Schneider Case III, k = " as res `K' as txt ", N = " as res `N' as txt ")"
    di as txt "{hline 82}"
    di as txt %14s "Statistic" %10s "Observed" " {c |}" %16s "10% [I(0), I(1)]" %18s "5% [I(0), I(1)]" %18s "1% [I(0), I(1)]"
    di as txt "{hline 25}{c +}{hline 56}"
    di as txt %14s "Bounds F-stat" as res %10.3f `F_obs' as txt " {c |}" ///
       as res %8.2f `f_i0_10' %8.2f `f_i1_10' %9.2f `f_i0_05' %9.2f `f_i1_05' %9.2f `f_i0_01' %9.2f `f_i1_01'
    di as txt %14s "Bounds t-stat" as res %10.3f `t_obs' as txt " {c |}" ///
       as res %8.2f `t_i0_10' %8.2f `t_i1_10' %9.2f `t_i0_05' %9.2f `t_i1_05' %9.2f `t_i0_01' %9.2f `t_i1_01'
    di as txt "{hline 82}"
    di as txt "  5% PSS/KS Decision : " as res "`dec_5'"

    /* Optional Residual Bootstrap Bounds Test */
    if `reps' > 0 {
        mata: _ardlflex_estat_bounds_boot(`reps', `F_obs', `t_obs')
        local pf_b  = scalar(_bb_pf)
        local pt_b  = scalar(_bb_pt)
        local cvf_b = scalar(_bb_cvf)
        local cvt_b = scalar(_bb_cvt)
        di as txt "  Bootstrap Bounds (`reps' reps):"
        di as txt "    Bootstrap F p-value = " as res %6.4f `pf_b' as txt " (95% boot CV = " as res %7.3f `cvf_b' as txt ")"
        di as txt "    Bootstrap t p-value = " as res %6.4f `pt_b' as txt " (95% boot CV = " as res %7.3f `cvt_b' as txt ")"
        return scalar boot_F_p  = `pf_b'
        return scalar boot_t_p  = `pt_b'
        return scalar boot_F_cv = `cvf_b'
        return scalar boot_t_cv = `cvt_b'
        capture scalar drop _bb_pf _bb_pt _bb_cvf _bb_cvt
    }
    di as txt "{hline 82}"

    matrix rownames `CV' = F_bounds t_bounds
    matrix colnames `CV' = I0_10 I1_10 I0_05 I1_05 I0_01 I1_01
    return matrix cv       = `CV'
    return scalar F_stat   = `F_obs'
    return scalar t_stat   = `t_obs'
    return local  decision "`dec_5'"
end

/* ----------------------------------------------------------------------------
   4C. estat combined [varlist] -- All 3 Econometric Standards for Combined Effects:
       (1) Joint Wald chi2 (scale-invariant, immune to sign cancellation)
       (2) Net Sum LR, Net SR (ECM), & Impact (log-log / same-unit standard)
       (3) 1-SD Standardized OR Custom Policy-Mix Weighted LR & SR (mixed-unit standard)
   ---------------------------------------------------------------------------- */
program define _ardlflex_estat_combined, rclass
    syntax [varlist(numeric default=none)] [, Weights(numlist) Level(cilevel)]

    capture confirm matrix e(theta)
    if _rc != 0 {
        di as err "combined effects require at least one independent variable"
        exit 301
    }

    local xnames : colnames e(theta)
    if "`varlist'" == "" {
        local varlist "`xnames'"
    }

    local sel_idx ""
    foreach v of local varlist {
        local idx : list posof "`v'" in xnames
        if `idx' == 0 {
            di as err "variable {cmd:`v'} not found in model regressors ({cmd:`xnames'})"
            exit 111
        }
        local sel_idx "`sel_idx' `idx'"
    }
    local sel_idx = strtrim("`sel_idx'")
    local M : word count `sel_idx'

    tempname skmat wmat CM
    matrix `skmat' = J(1, `M', 0)
    matrix `wmat'  = J(1, `M', 1)

    local w_mode "1-SD Standardized"
    if "`weights'" != "" {
        local nw : word count `weights'
        if `nw' != `M' {
            di as err "option {cmd:weights()} must supply exactly `M' weights matching {it:varlist}"
            exit 198
        }
        local w_mode "Custom Policy-Mix Weighted"
        forvalues m = 1/`M' {
            local wi : word `m' of `sel_idx'
            local wv : word `m' of `weights'
            matrix `skmat'[1, `m'] = `wi'
            matrix `wmat'[1, `m']  = `wv'
        }
    }
    else {
        /* Default Standard 3 weights: sample SD of each regressor on e(sample) */
        forvalues m = 1/`M' {
            local wi : word `m' of `sel_idx'
            local vn : word `m' of `varlist'
            quietly summarize `vn' if e(sample)
            local sd_v = cond(!missing(r(sd)) & r(sd) > 0, r(sd), 1)
            matrix `skmat'[1, `m'] = `wi'
            matrix `wmat'[1, `m']  = `sd_v'
        }
    }

    capture matrix drop _comb_tbl
    capture scalar drop _comb_wlr_chi2 _comb_wlr_df _comb_wlr_p _comb_wsr_chi2 _comb_wsr_df _comb_wsr_p
    mata: ardlflex_combined_full(st_matrix("e(b)")', st_matrix("e(V)"), st_numscalar("e(lags)"), st_matrix("e(q_lags)"), st_matrix("`skmat'"), st_matrix("`wmat'"))

    matrix `CM' = _comb_tbl
    local wlr_c2 = scalar(_comb_wlr_chi2)
    local wlr_df = scalar(_comb_wlr_df)
    local wlr_p  = scalar(_comb_wlr_p)
    local wsr_c2 = scalar(_comb_wsr_chi2)
    local wsr_df = scalar(_comb_wsr_df)
    local wsr_p  = scalar(_comb_wsr_p)
    local zc = invnormal(1 - (1 - `level'/100)/2)

    di as txt ""
    di as txt "{hline 82}"
    di as txt "Combined Effects Evaluation (All 3 Econometric Standards) -- Vars: " as res "`varlist'"
    di as txt "{hline 82}"
    di as txt "1. Joint Wald Significance Tests (Scale-Invariant, No Sign Cancellation):"
    di as txt "   Joint Long-Run  H0: all theta_k = 0    | chi2(" as res `wlr_df' as txt ") = " as res %9.3f `wlr_c2' as txt "  (p = " as res %6.4f `wlr_p' as txt ")"
    di as txt "   Joint Short-Run H0: all delta_k,l = 0  | chi2(" as res `wsr_df' as txt ") = " as res %9.3f `wsr_c2' as txt "  (p = " as res %6.4f `wsr_p' as txt ")"
    di as txt "{hline 82}"
    di as txt %24s "Combined Effect" " {c |}" %10s "Coef." %10s "Std. Err." %8s "z" %8s "P>|z|" %18s "[`level'% Conf. Int.]"
    di as txt "{hline 25}{c +}{hline 56}"

    di as txt "2. Net Sum (Same-Unit / Log-Log):"
    local r1_lbl "  Net Sum Long-Run"
    local r2_lbl "  Net Sum Net SR (ECM)"
    local r3_lbl "  Net Sum Impact (D.)"
    forvalues r = 1/3 {
        local c  = `CM'[`r', 1]
        local s  = `CM'[`r', 2]
        local zv = `CM'[`r', 3]
        local pv = `CM'[`r', 4]
        local lo = `c' - `zc' * `s'
        local hi = `c' + `zc' * `s'
        di as txt %24s "`r`r'_lbl'" " {c |}" ///
           as res %10.4f `c' %10.4f `s' %8.2f `zv' %8.4f `pv' %9.4f `lo' %9.4f `hi'
    }

    di as txt "{hline 25}{c +}{hline 56}"
    di as txt "3. `w_mode' (Mixed-Unit Standard):"
    local r4_lbl = cond("`weights'" != "", "  Weighted Long-Run", "  1-SD Combined LR")
    local r5_lbl = cond("`weights'" != "", "  Weighted Net SR (ECM)", "  1-SD Combined Net SR")
    forvalues r = 4/5 {
        local c  = `CM'[`r', 1]
        local s  = `CM'[`r', 2]
        local zv = `CM'[`r', 3]
        local pv = `CM'[`r', 4]
        local lo = `c' - `zc' * `s'
        local hi = `c' + `zc' * `s'
        di as txt %24s "`r`r'_lbl'" " {c |}" ///
           as res %10.4f `c' %10.4f `s' %8.2f `zv' %8.4f `pv' %9.4f `lo' %9.4f `hi'
    }
    di as txt "{hline 82}"

    local lr_c  = `CM'[1, 1]
    local lr_s  = `CM'[1, 2]
    local sr_c  = `CM'[2, 1]
    local sr_s  = `CM'[2, 2]
    local im_c  = `CM'[3, 1]
    local im_s  = `CM'[3, 2]
    local wlr_v = `CM'[4, 1]
    local wlr_s = `CM'[4, 2]
    local wsr_v = `CM'[5, 1]
    local wsr_s = `CM'[5, 2]

    matrix rownames `CM' = sum_LR sum_SR sum_Impact scaled_LR scaled_SR
    matrix colnames `CM' = coef se z pvalue
    return matrix combined       = `CM'
    return scalar wald_lr_chi2   = `wlr_c2'
    return scalar wald_lr_df     = `wlr_df'
    return scalar wald_lr_p      = `wlr_p'
    return scalar wald_sr_chi2   = `wsr_c2'
    return scalar wald_sr_df     = `wsr_df'
    return scalar wald_sr_p      = `wsr_p'
    return scalar lr_comb        = `lr_c'
    return scalar lr_comb_se     = `lr_s'
    return scalar sr_comb        = `sr_c'
    return scalar sr_comb_se     = `sr_s'
    return scalar imp_comb       = `im_c'
    return scalar imp_comb_se    = `im_s'
    return scalar scaled_lr      = `wlr_v'
    return scalar scaled_lr_se   = `wlr_s'
    return scalar scaled_sr      = `wsr_v'
    return scalar scaled_sr_se   = `wsr_s'
    return local  vars           "`varlist'"
    return local  scale_mode     "`w_mode'"
    capture matrix drop _comb_tbl
    capture scalar drop _comb_wlr_chi2 _comb_wlr_df _comb_wlr_p _comb_wsr_chi2 _comb_wsr_df _comb_wsr_p
end

/* ----------------------------------------------------------------------------
   4D. estat moran [, wmat(name)] -- Panel Moran's I Spatial Autocorrelation Test
   ---------------------------------------------------------------------------- */
program define _ardlflex_estat_moran, rclass
    syntax [, WMat(name)]

    if "`e(panelvar)'" == "" {
        di as err "{cmd:estat moran} requires panel {cmd:ardlflex} estimation"
        exit 198
    }

    tempname Wm
    if "`wmat'" != "" {
        confirm matrix `wmat'
        matrix `Wm' = `wmat'
    }
    else {
        capture confirm matrix e(wmat_mat)
        if _rc != 0 {
            di as err "no spatial weight matrix stored; specify {cmd:wmat(matname)} or estimate with {cmd:wmat()}"
            exit 198
        }
        matrix `Wm' = e(wmat_mat)
    }

    tempvar e_res
    quietly predict double `e_res' if e(sample), residuals
    local idvar "`e(panelvar)'"
    local tvar  "`e(timevar)'"

    mata: _ardlflex_estat_moran_run("`e_res'", "`idvar'", "`tvar'", "`Wm'")

    local mi = scalar(_moran_I)
    local ei = scalar(_moran_E)
    local zs = scalar(_moran_z)
    local pv = scalar(_moran_p)

    di as txt ""
    di as txt "{hline 76}"
    di as txt "Panel Moran's I Test for Residual Spatial Autocorrelation"
    di as txt "{hline 76}"
    di as txt "  Moran's I         : " as res %9.4f `mi' as txt "   (E[I] = " as res %7.4f `ei' as txt ")"
    di as txt "  Normal z-stat     : " as res %9.4f `zs'
    di as txt "  p-value (2-sided) : " as res %9.4f `pv'
    if !missing(`pv') & `pv' < 0.05 {
        di as err "  Result: Significant residual spatial autocorrelation (p < 0.05)."
    }
    else if !missing(`pv') {
        di as txt "  Result: No significant residual spatial autocorrelation (p >= 0.05)."
    }
    di as txt "{hline 76}"

    return scalar moran_I = `mi'
    return scalar moran_E = `ei'
    return scalar moran_z = `zs'
    return scalar moran_p = `pv'
    capture scalar drop _moran_I _moran_E _moran_z _moran_p
end

/* ----------------------------------------------------------------------------
   5. estat hausman -- Poolability Test (PMG vs. DFE Long-Run Homogeneity)
   ---------------------------------------------------------------------------- */
program define _ardlflex_estat_hausman, rclass
    if "`e(panelvar)'" == "" {
        di as err "{cmd:estat hausman} requires panel {cmd:ardlflex} estimation"
        exit 198
    }

    tempname est_orig th1 se1 th2 se2
    quietly _estimates hold `est_orig', copy

    local dep   "`e(depvar)'"
    local xraw  "`e(indepvars_raw)'"
    local p_lag = e(lags)
    local alags "`e(alags)'"
    local gm    "`e(gapmode)'"
    local m1    "`e(model_type)'"
    local m2    = cond("`m1'" == "pmg", "dfe", "pmg")

    matrix `th1' = e(theta)
    matrix `se1' = e(theta_se)

    tempvar esamp
    quietly gen byte `esamp' = e(sample)
    quietly capture ardlflex `dep' `xraw' if `esamp', lags(`p_lag') alags(`alags') `m2' gapmode(`gm')
    if _rc != 0 {
        quietly _estimates unhold `est_orig'
        di as err "could not estimate companion `m2' model for Hausman poolability test"
        exit 498
    }
    matrix `th2' = e(theta)
    matrix `se2' = e(theta_se)

    quietly _estimates unhold `est_orig'

    local K = min(colsof(`th1'), colsof(`th2'))
    local chi2 = 0
    forvalues k = 1/`K' {
        local d = `th1'[1, `k'] - `th2'[1, `k']
        local v = abs(`se1'[1, `k']^2 - `se2'[1, `k']^2)
        if `v' < 1e-8 local v = `se1'[1, `k']^2 + `se2'[1, `k']^2
        if `v' > 1e-10 {
            local chi2 = `chi2' + (`d'^2) / `v'
        }
    }
    local pval = chi2tail(`K', `chi2')

    di as txt ""
    di as txt "{hline 72}"
    di as txt "Hausman Long-Run Poolability Test (`m1' vs. `m2')"
    di as txt "{hline 72}"
    di as txt "  Hausman chi2(`K')  : " as res %9.4f `chi2'
    di as txt "  Prob > chi2       : " as res %9.4f `pval'
    if `pval' >= 0.05 {
        di as txt "  Recommendation    : Long-run homogeneity not rejected; {cmd:pmg} is preferred."
    }
    else {
        di as txt "  Recommendation    : Significant divergence (p < 0.05); inspect {cmd:dfe}/{cmd:csa}."
    }
    di as txt "{hline 72}"

    return scalar hausman_chi2 = `chi2'
    return scalar hausman_df   = `K'
    return scalar hausman_p    = `pval'
end

/* ----------------------------------------------------------------------------
   6. estat backtest -- Out-of-Sample Multi-Step Forecast Validation
   ---------------------------------------------------------------------------- */
program define _ardlflex_estat_backtest, rclass
    syntax , Origin(string) Steps(integer) [ ///
        EXOG(string) ///
        CI_method(string) ///
        Reps(integer 200) ///
        Level(cilevel) ///
        Panel(string) ]

    if "`exog'" == ""      local exog "hold"
    if "`ci_method'" == "" local ci_method "conformal"

    local p_opt ""
    if "`panel'" != "" local p_opt "panel(`panel')"

    quietly ardlflex_fcast, steps(`steps') origin(`origin') exog(`exog') ///
        ci_method(`ci_method') reps(`reps') level(`level') `p_opt'

    tempname F
    matrix `F' = r(forecast)
    local dep  "`e(depvar)'"
    local tvar "`e(timevar)'"
    local idv  "`e(panelvar)'"

    mata: _ardlflex_estat_bt_eval(st_matrix("`F'"), "`dep'", "`idv'", "`tvar'")

    local n_ev = scalar(_ardlflex_bt_n)
    local rmse = scalar(_ardlflex_bt_rmse)
    local mae  = scalar(_ardlflex_bt_mae)
    local mape = scalar(_ardlflex_bt_mape)
    local cov  = scalar(_ardlflex_bt_cov)

    di as txt ""
    di as txt "{hline 72}"
    di as txt "Out-of-Sample Multi-Step Forecast Backtest  (Origin: `origin' | Steps: `steps')"
    di as txt "{hline 72}"
    di as txt "  Evaluated obs     : " as res %9.0f `n_ev'
    di as txt "  Forecast RMSE     : " as res %9.4f `rmse'
    di as txt "  Forecast MAE      : " as res %9.4f `mae'
    di as txt "  Forecast MAPE (%) : " as res %9.2f `mape'
    di as txt "  `level'% CI Coverage  : " as res %8.1f (`cov' * 100) as txt "%"
    di as txt "{hline 72}"

    return scalar bt_n    = `n_ev'
    return scalar bt_rmse = `rmse'
    return scalar bt_mae  = `mae'
    return scalar bt_mape = `mape'
    return scalar bt_cov  = `cov'
    capture scalar drop _ardlflex_bt_n _ardlflex_bt_rmse _ardlflex_bt_mae _ardlflex_bt_mape _ardlflex_bt_cov
end

/* ----------------------------------------------------------------------------
   7. estat dm -- Diebold-Mariano Forecast Accuracy Test vs. Naive Random Walk
   ---------------------------------------------------------------------------- */
program define _ardlflex_estat_dm, rclass
    syntax , Origin(string) Steps(integer) [ EXOG(string) Panel(string) ]
    if "`exog'" == "" local exog "hold"
    local p_opt ""
    if "`panel'" != "" local p_opt "panel(`panel')"

    quietly ardlflex_fcast, steps(`steps') origin(`origin') exog(`exog') ci_method(analytic) `p_opt'
    tempname F
    matrix `F' = r(forecast)
    local dep  "`e(depvar)'"
    local tvar "`e(timevar)'"
    local idv  "`e(panelvar)'"

    mata: _ardlflex_estat_dm_eval(st_matrix("`F'"), "`dep'", "`idv'", "`tvar'")

    local dm_s  = scalar(_dm_stat)
    local dm_p  = scalar(_dm_pval)
    local r_mod = scalar(_dm_rmse_m)
    local r_rw  = scalar(_dm_rmse_rw)

    di as txt ""
    di as txt "{hline 72}"
    di as txt "Diebold-Mariano Forecast Accuracy Test (ardlflex vs. Random Walk)"
    di as txt "{hline 72}"
    di as txt "  ardlflex RMSE     : " as res %9.4f `r_mod'
    di as txt "  Random-Walk RMSE  : " as res %9.4f `r_rw'
    di as txt "  DM statistic      : " as res %9.4f `dm_s' as txt "  (p = " as res %6.4f `dm_p' as txt ")"
    di as txt "{hline 72}"

    return scalar dm_stat    = `dm_s'
    return scalar dm_p       = `dm_p'
    return scalar rmse_model = `r_mod'
    return scalar rmse_rw    = `r_rw'
    capture scalar drop _dm_stat _dm_pval _dm_rmse_m _dm_rmse_rw
end

/* ============================================================================
   MATA HELPERS FOR ardlflex_estat
   ============================================================================ */

mata:
mata set matastrict on

void _ardlflex_estat_cd_run(string scalar resvar, string scalar idvar, string scalar tvar)
{
    real colvector r, id, t, ok
    real rowvector out

    r  = st_data(., resvar)
    id = st_data(., idvar)
    t  = st_data(., tvar)
    ok = selectindex(r :< .)

    out = ardlflex_cd_battery(r[ok], id[ok], t[ok])
    st_numscalar("_ardlflex_cd_stat",  out[1])
    st_numscalar("_ardlflex_cd_p",     out[2])
    st_numscalar("_ardlflex_cd_rho",   out[3])
    st_numscalar("_ardlflex_cd_lm",    out[4])
    st_numscalar("_ardlflex_cd_lmp",   out[5])
    st_numscalar("_ardlflex_cd_wp",    out[6])
    st_numscalar("_ardlflex_cd_wpp",   out[7])
    st_numscalar("_ardlflex_cd_alpha", out[8])
}

void _ardlflex_estat_cusum_run(string scalar resvar, string scalar idvar, string scalar tvar)
{
    real colvector r, id, t, ok, dev_sq
    real matrix C
    real scalar max_c, max_sq, ok_c, ok_s

    r  = st_data(., resvar)
    t  = st_data(., tvar)
    id = (idvar != "" ? st_data(., idvar) : J(rows(r), 1, 1))
    ok = selectindex(r :< .)

    C = ardlflex_cusum_engine(r[ok], t[ok], id[ok])
    max_c  = max(abs(C[., 2]))
    dev_sq = abs(C[., 5] - (1::rows(C)) :/ rows(C))
    max_sq = max(dev_sq)
    ok_c   = (max_c <= C[1, 4] ? 1 : 0)
    ok_s   = (sum(C[., 5] :> C[., 7] :| C[., 5] :< C[., 6]) == 0 ? 1 : 0)

    st_matrix("_ardlflex_cusum_mat", C)
    st_numscalar("_ardlflex_cusum_max",   max_c)
    st_numscalar("_ardlflex_cusumsq_max", max_sq)
    st_numscalar("_ardlflex_cusum_ok",    ok_c)
    st_numscalar("_ardlflex_cusumsq_ok",  ok_s)
}

void _ardlflex_estat_verify_run(string scalar resvar, string scalar xbvar, string scalar idvar)
{
    real colvector r, xb, id, ok
    real rowvector out

    r  = st_data(., resvar)
    xb = st_data(., xbvar)
    id = (idvar != "" ? st_data(., idvar) : J(rows(r), 1, 1))
    ok = selectindex(r :< . :& xb :< .)

    out = ardlflex_verify_resids(r[ok], xb[ok], id[ok])
    st_numscalar("_ver_ar_s", out[1])
    st_numscalar("_ver_ar_p", out[2])
    st_numscalar("_ver_ac_s", out[3])
    st_numscalar("_ver_ac_p", out[4])
    st_numscalar("_ver_jb_s", out[5])
    st_numscalar("_ver_jb_p", out[6])
    st_numscalar("_ver_rs_f", out[7])
    st_numscalar("_ver_rs_p", out[8])
}

void _ardlflex_estat_bt_eval(real matrix F, string scalar depvar, string scalar idvar, string scalar tvar)
{
    real colvector Y, ID, T, idx, err, aerr, ape, covered
    real scalar nr, r, n_eval, y_act, yh, lo, hi

    Y  = st_data(., depvar)
    T  = st_data(., tvar)
    ID = (idvar != "" ? st_data(., idvar) : J(rows(Y), 1, 1))
    nr = rows(F)

    err     = J(0, 1, .)
    aerr    = J(0, 1, .)
    ape     = J(0, 1, .)
    covered = J(0, 1, .)

    for (r = 1; r <= nr; r++) {
        idx = selectindex(ID :== F[r, 1] :& abs(T :- F[r, 2]) :< 1e-8)
        if (rows(idx) == 0) continue
        y_act = Y[idx[1]]
        if (missing(y_act)) continue
        yh = F[r, 4]
        lo = F[r, 6]
        hi = F[r, 7]
        err     = (err \ (y_act - yh))
        aerr    = (aerr \ abs(y_act - yh))
        if (abs(y_act) > 1e-8) ape = (ape \ (100 * abs(y_act - yh) / abs(y_act)))
        covered = (covered \ (y_act >= lo & y_act <= hi ? 1 : 0))
    }

    n_eval = rows(err)
    st_numscalar("_ardlflex_bt_n",    n_eval)
    st_numscalar("_ardlflex_bt_rmse", (n_eval > 0 ? sqrt(mean(err :^ 2)) : .))
    st_numscalar("_ardlflex_bt_mae",  (n_eval > 0 ? mean(aerr) : .))
    st_numscalar("_ardlflex_bt_mape", (rows(ape) > 0 ? mean(ape) : .))
    st_numscalar("_ardlflex_bt_cov",  (n_eval > 0 ? mean(covered) : .))
}

void _ardlflex_estat_dm_eval(real matrix F, string scalar depvar, string scalar idvar, string scalar tvar)
{
    real colvector Y, ID, T, idx, idx_pre, d_vec, e_m, e_rw
    real scalar nr, r, y_act, y_orig, dm_s, dm_p, sd_d

    Y  = st_data(., depvar)
    T  = st_data(., tvar)
    ID = (idvar != "" ? st_data(., idvar) : J(rows(Y), 1, 1))
    nr = rows(F)

    e_m  = J(0, 1, .)
    e_rw = J(0, 1, .)

    for (r = 1; r <= nr; r++) {
        idx = selectindex(ID :== F[r, 1] :& abs(T :- F[r, 2]) :< 1e-8)
        if (rows(idx) == 0) continue
        y_act = Y[idx[1]]
        if (missing(y_act)) continue

        /* Random-walk benchmark: value at forecast origin */
        idx_pre = selectindex(ID :== F[r, 1] :& T :< F[r, 2] :& Y :< .)
        if (rows(idx_pre) == 0) continue
        y_orig = Y[idx_pre[rows(idx_pre)]]

        e_m  = (e_m  \ (y_act - F[r, 4]))
        e_rw = (e_rw \ (y_act - y_orig))
    }

    if (rows(e_m) >= 2) {
        d_vec = (e_m :^ 2) - (e_rw :^ 2)
        sd_d  = sqrt(max((variance(d_vec) / rows(d_vec), 1e-12)))
        dm_s  = mean(d_vec) / sd_d
        dm_p  = 2 * normal(-abs(dm_s))
    }
    else {
        dm_s = .
        dm_p = .
    }

    st_numscalar("_dm_stat",    dm_s)
    st_numscalar("_dm_pval",    dm_p)
    st_numscalar("_dm_rmse_m",  (rows(e_m) > 0 ? sqrt(mean(e_m :^ 2)) : .))
    st_numscalar("_dm_rmse_rw", (rows(e_rw) > 0 ? sqrt(mean(e_rw :^ 2)) : .))
}

void _ardlflex_estat_bounds_boot(real scalar reps, real scalar F_obs, real scalar t_obs)
{
    string scalar yname, idvar, tvar, gapmode, model_type
    string rowvector xnames
    real colvector Y_raw, id_raw, t_raw, esamp
    real matrix X_raw
    real rowvector q_lags, breaks, out
    real scalar N, K, p_lag, delta_t, breakslope, add_const
    struct ardlflex_design scalar D

    yname      = st_global("e(depvar)")
    xnames     = tokens(st_global("e(all_xvars)"))
    idvar      = st_global("e(panelvar)")
    tvar       = st_global("e(timevar)")
    gapmode    = st_global("e(gapmode)")
    model_type = st_global("e(model_type)")
    delta_t    = st_numscalar("e(tdelta)")
    p_lag      = st_numscalar("e(lags)")
    breakslope = st_numscalar("e(breakslope)")

    Y_raw  = st_data(., yname)
    N      = rows(Y_raw)
    K      = cols(xnames)
    X_raw  = st_data(., xnames)
    id_raw = (idvar != "" ? st_data(., idvar) : J(N, 1, 1))
    t_raw  = st_data(., tvar)
    esamp  = J(N, 1, 1)
    q_lags = st_matrix("e(q_lags)")
    breaks = (st_global("e(breaks)") != "" ? st_matrix("e(breaks_mat)") : J(1, 0, .))
    add_const = (model_type == "ts" ? 1 : 0)

    D = ardlflex_build_design(Y_raw, X_raw, id_raw, t_raw, esamp, delta_t,
                              p_lag, q_lags, breaks, breakslope, gapmode,
                              add_const, 0, xnames, yname)

    out = ardlflex_bounds_boot(D.y, D.X, p_lag, q_lags, F_obs, t_obs, reps)
    st_numscalar("_bb_pf",  out[1])
    st_numscalar("_bb_pt",  out[2])
    st_numscalar("_bb_cvf", out[3])
    st_numscalar("_bb_cvt", out[4])
}

void _ardlflex_estat_moran_run(string scalar resvar, string scalar idvar, string scalar tvar, string scalar wname)
{
    real colvector r, id, t, ok
    real matrix W
    real rowvector out

    r  = st_data(., resvar)
    id = st_data(., idvar)
    t  = st_data(., tvar)
    W  = st_matrix(wname)
    ok = selectindex(r :< .)

    out = ardlflex_moran_panel(r[ok], id[ok], t[ok], W)
    st_numscalar("_moran_I", out[1])
    st_numscalar("_moran_E", out[2])
    st_numscalar("_moran_z", out[3])
    st_numscalar("_moran_p", out[4])
}

end
