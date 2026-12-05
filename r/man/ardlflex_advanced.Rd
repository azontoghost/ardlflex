\name{ardlflex_advanced}
\alias{ardlflex_decompose}
\alias{ardlflex_decouple}
\alias{ardlflex_policy}
\alias{ardlflex_endog}
\alias{ardlflex_causality}
\alias{ardlflex_shocks}
\title{Variance Decomposition, Tapio Decoupling, Endogeneity Audits, and Causality}
\description{
Implements exact covariance variance decomposition, 8-state Tapio
decoupling/coupling diagnostics, policy intervention AUC simulation, Oster
omitted-variable bias and reverse-causality audits, hybrid omnibus causality,
and pre-NARDL large-shock screening.
}
\usage{
ardlflex_decompose(object)

ardlflex_decouple(object, driver_var, horizon = 12L, driver_growth = NULL)

ardlflex_policy(object, policy_var = NULL, shock_mag = 1, pct = FALSE,
  nobreak = FALSE, horizon = 12L, reps = 200L, seed = 42L)

ardlflex_endog(object, var, rmax_mult = 1.3)

ardlflex_causality(data, cause, effect, timevar, panelvar = NULL,
  lags = 2L, dmax = 1L, controls = NULL)

ardlflex_shocks(data, var, timevar, panelvar = NULL, depvar = NULL,
  threshold_sd = 2)
}
\arguments{
  \item{object}{An object of S3 class \code{"ardlflex"}.}
  \item{driver_var}{Character name of the economic or activity driver variable.}
  \item{horizon}{Integer dynamic horizon.}
  \item{driver_growth}{Optional numeric driver growth rate for Tapio classification.}
  \item{policy_var}{Optional character name of the policy shock variable.}
  \item{shock_mag}{Numeric magnitude of the policy shock.}
  \item{pct}{Logical; if \code{TRUE}, interprets \code{shock_mag} as a percentage shock.}
  \item{nobreak}{Logical; if \code{TRUE}, evaluates a historical no-break intervention.}
  \item{reps}{Integer number of Monte Carlo replications.}
  \item{seed}{Integer random seed.}
  \item{var}{Character name of the regressor to audit or screen.}
  \item{rmax_mult}{Numeric Oster \eqn{R_{\max}} multiplier (default \code{1.3}).}
  \item{data}{A \code{data.frame} containing time-series or panel data.}
  \item{cause}{Character name of the candidate causal variable.}
  \item{effect}{Character name of the outcome variable.}
  \item{timevar}{Character name of the time index variable.}
  \item{panelvar}{Optional character name of the panel identifier variable.}
  \item{lags}{Integer VAR/ARDL lag order.}
  \item{dmax}{Integer maximum order of integration for Toda-Yamamoto augmentation.}
  \item{controls}{Optional character vector of control variables.}
  \item{depvar}{Optional character name of the dependent variable for Terasvirta screening.}
  \item{threshold_sd}{Numeric standard-deviation outlier threshold (default \code{2}).}
}
\value{
A list containing decomposition shares, decoupling trajectories, intervention
AUC metrics, Oster breakdown statistics, omnibus causality p-values, or
pre-NARDL shock screening diagnostics.
}
\examples{
set.seed(7)
n <- 50
df <- data.frame(t = seq_len(n), x = cumsum(rnorm(n)))
df$y <- 0
for (i in 2:n) df$y[i] <- 0.4 * df$y[i - 1] + 0.5 * df$x[i] + rnorm(1, sd = 0.2)
ardlflex_shocks(df, var = "x", timevar = "t", depvar = "y")
}
