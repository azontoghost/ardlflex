\name{ardlflex_fcast}
\alias{ardlflex_fcast}
\alias{ardlflex_cf}
\alias{ardlflex_rcp}
\title{Dynamic Forecasting, Counterfactual Simulation, and IPCC RCP Pathways}
\description{
Generates dynamic multi-step forecasts with analytic, residual bootstrap, or
distribution-free conformal prediction intervals, simulates permanent or
transitory policy shocks and historical no-break counterfactuals, and constructs
standardized IPCC AR5 RCP2.6, RCP4.5, RCP6.0, and RCP8.5 trajectories through 2100.
}
\usage{
ardlflex_fcast(object, steps = 8L, origin = NULL, exog = "hold",
  ci_method = c("analytic", "bootstrap", "conformal"), reps = 200L,
  level = 0.95, panel = NULL, seed = 42L, rcp = NULL, rcp_vars = NULL,
  rcp_metric = "forcing", rcp_start_year = NULL, rcp_log = FALSE)

ardlflex_cf(object, shock = NULL, pct = FALSE, duration = NULL,
  nobreak = FALSE, start = NULL, horizon = 12L, exog = "hold",
  reps = 200L, level = 0.95, panel = NULL, seed = 42L)

ardlflex_rcp(rcp = "rcp45", start_year = 2025, steps = 25L, step_years = 1,
  metric = c("forcing", "co2eq", "temp"))
}
\arguments{
  \item{object}{An object of S3 class \code{"ardlflex"}.}
  \item{steps}{Integer number of forecast periods.}
  \item{origin}{Optional forecast origin time index.}
  \item{exog}{Exogenous extrapolation rule (\code{"hold"}, \code{"drift"}, \code{"ar"}) or scenario matrix/data.frame.}
  \item{ci_method}{Confidence interval method: \code{"analytic"}, \code{"bootstrap"}, or \code{"conformal"}.}
  \item{reps}{Integer number of bootstrap or Monte Carlo replications.}
  \item{level}{Numeric confidence level in \eqn{(0, 1)}.}
  \item{panel}{Optional panel unit identifier for panel forecasting/counterfactuals.}
  \item{seed}{Integer random seed for reproducibility.}
  \item{rcp}{Character IPCC RCP pathway: \code{"rcp26"}, \code{"rcp45"}, \code{"rcp60"}, or \code{"rcp85"}.}
  \item{rcp_vars}{Optional character vector of regressors driven by the selected RCP pathway.}
  \item{rcp_metric}{Character RCP metric: \code{"forcing"}, \code{"co2eq"}, or \code{"temp"}.}
  \item{rcp_start_year}{Optional numeric starting calendar year for RCP interpolation.}
  \item{rcp_log}{Logical; if \code{TRUE}, scales log-transformed regressors multiplicatively.}
  \item{shock}{Named numeric vector specifying regressor shocks.}
  \item{pct}{Logical; if \code{TRUE}, interprets \code{shock} as percentage changes.}
  \item{duration}{Optional integer shock duration (default permanent).}
  \item{nobreak}{Logical; if \code{TRUE}, computes a historical no-break counterfactual.}
  \item{start}{Optional starting period for counterfactual simulation.}
  \item{horizon}{Integer counterfactual horizon.}
  \item{start_year}{Numeric start year for \code{ardlflex_rcp}.}
  \item{step_years}{Numeric step size in years between periods.}
  \item{metric}{Character RCP metric: \code{"forcing"}, \code{"co2eq"}, or \code{"temp"}.}
}
\value{
\code{ardlflex_fcast} and \code{ardlflex_cf} return lists containing forecast or
counterfactual tables, confidence bands, and metadata. \code{ardlflex_rcp}
returns a \code{data.frame} of interpolated IPCC RCP trajectories.
}
\examples{
rcp45 <- ardlflex_rcp("rcp45", start_year = 2025, steps = 10L)
head(rcp45)
}
