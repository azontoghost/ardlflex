\name{ardlflex}
\alias{ardlflex}
\alias{ardlflex_fcast}
\alias{ardlflex_cf}
\alias{ardlflex_combined}
\title{Flexible Unified Time-Series, Panel, Nonlinear, IV, and Spatial ARDL}
\description{
Estimates unified Time-Series and Panel Autoregressive Distributed Lag (ARDL)
models with Dynamic Fixed Effects (DFE), Pooled Mean Group (PMG), CS-ARDL,
Elastic-Net lag-elasticity shrinkage with EBIC auto-tuning, gap-safe lag
construction, Sup-Wald structural break detection, multi-threshold
quantile-decomposed nonlinear ARDL, Panel 2SLS / Post-Lasso IV, Dynamic Spatial
Panel ARDL (SLX/SAR/SDM), Kernel TVP-ARDL, AICc Model Averaging, exact ECM
short-run/long-run and 3-standard combined effects, dynamic forecasting, and
policy counterfactual simulations.
}
\usage{
ardlflex(data, depvar, indepvars, timevar, panelvar = NULL,
         lags = 1L, alags = 1L, model_type = NULL,
         penalize = 0, alpha = 0.5, autopen = FALSE, pen_all = FALSE,
         breaks = NULL, breakslope = FALSE, gapmode = "skip",
         vce = NULL, hac_lags = 0L,
         asymmetric = NULL, qdecomp = NULL, nq = 4L, qcuts = NULL,
         lagselect = NULL, maxlags = 3L,
         endog = NULL, iv = NULL, ivlags = NULL, ivmethod = "2sls",
         wmat = NULL, spatial = NULL,
         quantile = NULL, tvp = FALSE, bw = 0, aicavg = FALSE,
         tdelta = 1)
}
\arguments{
  \item{data}{A \code{data.frame} containing time-series or panel observations.}
  \item{depvar}{Character name of the dependent variable.}
  \item{indepvars}{Character vector of independent variable names.}
  \item{timevar}{Character name of the time index variable.}
  \item{panelvar}{Optional character name of the panel identifier variable.}
  \item{lags}{Integer autoregressive lag order \eqn{p}.}
  \item{alags}{Integer or integer vector of distributed lag orders \eqn{q_k}.}
  \item{model_type}{One of \code{"ts"}, \code{"dfe"}, \code{"pmg"}, \code{"csardl"}.}
  \item{...}{Additional options for regularization, breaks, gaps, IV, spatial W, QARDL, TVP, and AICc averaging.}
}
\value{
An object of S3 class \code{"ardlflex"} supporting \code{print}, \code{summary}, and \code{predict}.
}
\author{
Samuel Asumadu Sarkodie, Ph.D., Ph.D. (\email{asumadusarkodiesamuel@yahoo.com})
}
