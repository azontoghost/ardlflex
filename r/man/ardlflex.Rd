\name{ardlflex}
\alias{ardlflex}
\alias{print.ardlflex}
\alias{summary.ardlflex}
\alias{predict.ardlflex}
\title{Regularized, Nonlinear, IV, and Spatial ARDL Estimation}
\description{
Estimates unified time-series and dynamic panel Autoregressive Distributed Lag
(ARDL) and Error-Correction Models (ECMs), supporting Dynamic Fixed Effects
(DFE), Pooled Mean Group (PMG), Cross-Sectionally Augmented ARDL (CS-ARDL),
adaptive Elastic-Net lag shrinkage with EBIC tuning, gap-safe lag construction,
Sup-Wald structural break scanning, asymmetric NARDL and multi-threshold
quantile-decomposed ARDL, Panel 2SLS / Post-Lasso IV, Dynamic Spatial Panel
ARDL (SLX/SAR/SDM), Quantile ARDL, Kernel TVP-ARDL, and AICc model averaging.
}
\usage{
ardlflex(data, depvar, indepvars, timevar, panelvar = NULL,
  lags = 1L, alags = 1L, model_type = NULL, penalize = 0, alpha = 0.5,
  autopen = FALSE, pen_all = FALSE, breaks = NULL, breakslope = FALSE,
  gapmode = "skip", vce = NULL, hac_lags = 0L, asymmetric = NULL,
  qdecomp = NULL, nq = 4L, qcuts = NULL, lagselect = NULL,
  maxlags = 3L, endog = NULL, iv = NULL, ivlags = NULL, ivmethod = "2sls",
  wmat = NULL, spatial = NULL, quantile = NULL, tvp = FALSE,
  bw = 0, aicavg = FALSE, tdelta = 1)

\method{print}{ardlflex}(x, ...)

\method{summary}{ardlflex}(object, ...)

\method{predict}{ardlflex}(object, type = c("xb", "residuals", "lr_eq", "cum_mult"),
  var = NULL, horizon = 12L, ...)
}
\arguments{
  \item{data}{A \code{data.frame} containing time-series or panel observations.}
  \item{depvar}{Character name of the dependent variable.}
  \item{indepvars}{Character vector of independent variable names.}
  \item{timevar}{Character name of the time index variable.}
  \item{panelvar}{Optional character name of the panel identifier variable.}
  \item{lags}{Integer autoregressive lag order \eqn{p}.}
  \item{alags}{Integer or integer vector of distributed lag orders \eqn{q_k}.}
  \item{model_type}{Optional character string: \code{"ts"}, \code{"dfe"}, \code{"pmg"}, or \code{"csardl"}.}
  \item{penalize}{Non-negative numeric Elastic-Net penalty \eqn{\lambda}.}
  \item{alpha}{Numeric Elastic-Net mixing parameter in \eqn{[0, 1]}.}
  \item{autopen}{Logical; if \code{TRUE}, selects \eqn{\lambda} automatically via EBIC.}
  \item{pen_all}{Logical; if \code{TRUE}, penalizes all regressors including first lags.}
  \item{breaks}{Optional numeric vector of break dates or \code{"auto"} for Sup-Wald scanning.}
  \item{breakslope}{Logical; if \code{TRUE}, interacts structural break indicators with regressors.}
  \item{gapmode}{Character gap-handling mode: \code{"skip"}, \code{"regime"}, or \code{"interpolate"}.}
  \item{vce}{Optional covariance estimator: \code{"ols"}, \code{"robust"}, \code{"hac"}, or \code{"cluster"}.}
  \item{hac_lags}{Integer Newey-West HAC bandwidth (0 selects automatic plug-in bandwidth).}
  \item{asymmetric}{Optional character vector of regressors for 2-regime NARDL partial sums.}
  \item{qdecomp}{Optional character vector of regressors for multi-threshold quantile decomposition.}
  \item{nq}{Integer number of quantile regimes for \code{qdecomp}.}
  \item{qcuts}{Optional numeric vector of custom quantile thresholds for \code{qdecomp}.}
  \item{lagselect}{Optional character criterion (\code{"aic"} or \code{"bic"}) for per-regime lag selection.}
  \item{maxlags}{Integer maximum lag order when \code{lagselect} is active.}
  \item{endog}{Optional character vector of endogenous regressors for Panel IV.}
  \item{iv}{Optional character vector of external excluded instruments.}
  \item{ivlags}{Optional integer vector of internal lagged instrument orders.}
  \item{ivmethod}{Character IV estimator: \code{"2sls"} or \code{"lasso"}.}
  \item{wmat}{Optional numeric \eqn{N \times N} spatial weight matrix.}
  \item{spatial}{Optional spatial panel specification: \code{"slx"}, \code{"sar"}, or \code{"sdm"}.}
  \item{quantile}{Optional numeric quantile level in \eqn{(0, 1)} for Quantile ARDL.}
  \item{tvp}{Logical; if \code{TRUE}, estimates Kernel Time-Varying Parameter ARDL.}
  \item{bw}{Numeric kernel bandwidth for TVP-ARDL (0 selects automatic bandwidth).}
  \item{aicavg}{Logical; if \code{TRUE}, computes Burnham-Anderson AICc model averaging.}
  \item{tdelta}{Numeric time step between consecutive observations.}
  \item{x, object}{An object of S3 class \code{"ardlflex"}.}
  \item{type}{Prediction type: \code{"xb"}, \code{"residuals"}, \code{"lr_eq"}, or \code{"cum_mult"}.}
  \item{var}{Optional regressor name required when \code{type = "cum_mult"}.}
  \item{horizon}{Integer horizon for cumulative dynamic multipliers.}
  \item{...}{Additional arguments passed to S3 methods.}
}
\value{
\code{ardlflex} returns an object of S3 class \code{"ardlflex"} containing
estimated coefficients, variance-covariance matrix, exact ECM long-run and
short-run tables, fit statistics (AIC, BIC, RMSE, R-squared), and diagnostic
metadata. \code{print} and \code{summary} return \code{x} or \code{object}
invisibly; \code{predict} returns a numeric vector or \code{data.frame}.
}
\examples{
set.seed(42)
n <- 60
df <- data.frame(t = seq_len(n), x = cumsum(rnorm(n)))
df$y <- 0
for (i in 2:n) df$y[i] <- 0.5 * df$y[i - 1] + 0.4 * df$x[i] + rnorm(1, sd = 0.2)
fit <- ardlflex(df, depvar = "y", indepvars = "x", timevar = "t", lags = 1L, alags = 1L)
print(fit)
head(predict(fit, type = "xb"))
}
\author{
Samuel Asumadu Sarkodie (\email{asumadusarkodiesamuel@yahoo.com})
}
