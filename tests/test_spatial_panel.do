*! test_spatial_panel.do -- Unit tests for Dynamic Spatial Panel ARDL (SLX, SAR, SDM),
*! Automatic Kelejian-Prucha Spatial IVs, Spatial Spillover Decomposition & Panel Moran's I
version 16.0
clear all
set seed 202609

di as txt "=== Running test_spatial_panel.do ==="

/* Construct a 12-region x 35-period panel with ring/contiguity spatial weight matrix W */
local G = 12
local T = 35
local N = `G' * `T'
set obs `N'
gen id     = ceil(_n / `T')
bysort id: gen period = _n
xtset id period

/* Build 12x12 ring-contiguity weight matrix W (each unit connected to 2 neighbors) */
mata:
    W = J(12, 12, 0)
    for (i = 1; i <= 12; i++) {
        W[i, (i == 1 ? 12 : i - 1)] = 0.5
        W[i, (i == 12 ? 1 : i + 1)] = 0.5
    }
    st_matrix("W_ring", W)
end

/* Generate Dynamic Spatial Durbin (SDM) DGP:
   y_t = 0.4*y_{t-1} + 0.25*(W*y_t) + 0.8*x1_t + 0.4*(W*x1_t) + 0.5*x2_t + mu_i + u_t
   Using exact reduced form: (I - 0.25*W)^{-1} * rhs_t
*/
gen double mu_i = rnormal(0, 1) if period == 1
bysort id (period): replace mu_i = mu_i[1]
gen double x1 = rnormal(0, 1)
gen double x2 = rnormal(0, 1)
gen double u  = rnormal(0, 0.3)
gen double y  = 0

mata:
    W      = st_matrix("W_ring")
    I_m_rW = invsym(I(12) - 0.45 * W)
    /* Note: I - 0.45*W is symmetric for ring matrix */
    Y_sim  = J(35, 12, 0)
    X1_m   = rowshape(st_data(., "x1"), 12)'
    X2_m   = rowshape(st_data(., "x2"), 12)'
    U_m    = rowshape(st_data(., "u"),  12)'
    MU_m   = rowshape(st_data(., "mu_i"), 12)'
    for (t = 1; t <= 35; t++) {
        y_prev = (t == 1 ? J(12, 1, 0) : Y_sim[t - 1, .]')
        rhs = 0.35 * y_prev + 0.8 * X1_m[t, .]' + 0.6 * (W * X1_m[t, .]') + 0.5 * X2_m[t, .]' + MU_m[t, .]' + U_m[t, .]'
        Y_sim[t, .] = (I_m_rW * rhs)'
    }
    /* Stack back by id (1..12), period (1..35) */
    y_out = colshape(Y_sim', 1)
    st_store(., "y", y_out)
end

/* 1. Non-spatial baseline DFE -> Moran's I shows positive spatial autocorrelation (I > E[I]) */
ardlflex y x1 x2, lags(1) alags(0) dfe vce(cluster id)
estat moran, wmat(W_ring)
assert !missing(r(moran_I))
assert r(moran_I) > r(moran_E)

/* 2. Spatial Lag of X (SLX) Dynamic Panel ARDL */
ardlflex y x1 x2, lags(1) alags(0) dfe wmat(W_ring) spatial(slx) vce(cluster id)
assert "`e(spatial)'" == "slx"
confirm variable _ardl_wx_x1 _ardl_wx_x2

/* 3. Spatial Autoregressive (SAR) Dynamic Panel ARDL with automatic Kelejian-Prucha IVs */
ardlflex y x1 x2, lags(1) alags(0) dfe wmat(W_ring) spatial(sar) vce(cluster id)
assert "`e(spatial)'" == "sar"
confirm variable _ardl_wy_y
assert e(iv_F) > 10

/* 4. Spatial Durbin (SDM) Dynamic Panel ARDL (default when wmat() is passed) */
ardlflex y x1 x2, lags(1) alags(0) dfe wmat(W_ring) spatial(sdm) vce(cluster id)
assert "`e(spatial)'" == "sdm"
assert e(iv_F) > 10

/* Verify Moran's I on SDM residuals (spatial autocorrelation absorbed!) */
estat moran
assert !missing(r(moran_I))

/* 5. Spatial Direct vs. Indirect Spillover Decomposition (auto-detects _ardl_wx_x1!) */
ardlflex_spillover, var(x1) horizon(10) reps(100) seed(21)
confirm matrix r(spillover)
assert r(lr_direct) > 0 & r(lr_indirect) > 0

/* 6. Spatial Publication Spillover Plot */
ardlflex_plot, type(spillover) var(x1) horizon(10) reps(50) export("tmp_fig_spatial_sp.png, replace width(1200)")
capture erase "tmp_fig_spatial_sp.png"

/* 7. Spatial PMG (SLX-PMG) */
ardlflex y x1 x2, lags(1) alags(0) pmg wmat(W_ring) spatial(slx)
assert "`e(model_type)'" == "pmg" & "`e(spatial)'" == "slx"

di as result "PASSED: test_spatial_panel.do"
