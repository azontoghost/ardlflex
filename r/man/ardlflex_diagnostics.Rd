\name{ardlflex_diagnostics}
\alias{ardlflex_uroot}
\alias{ardlflex_bounds}
\alias{ardlflex_verify}
\alias{ardlflex_cusum}
\alias{ardlflex_cd}
\alias{ardlflex_moran}
\alias{ardlflex_symmetry}
\alias{ardlflex_combined}
\alias{ardlflex_rebound}
\alias{ardlflex_spillover}
\alias{ardlflex_displace}
\title{Econometric Diagnostics, Cointegration, Combined Effects, and Policy Engines}
\description{
Provides gap-safe unit root tests (ADF, Zivot-Andrews, ENET-ADF, Panel CIPS),
bounds cointegration tests, residual verification (AR(1), ARCH(1), Jarque-Bera,
RESET), CUSUM/CUSUMSQ stability tests, cross-sectional dependence and Panel
Moran's I tests, NARDL symmetry tests, three-standard combined effects, and
rebound, spillover, and displacement policy transmission diagnostics.
}
\usage{
ardlflex_uroot(data, var, timevar, panelvar = NULL, maxlags = 4L,
  trend = FALSE, method = c("adf", "za", "enet", "cips"))

ardlflex_bounds(object, bootstrap = FALSE, reps = 200L, seed = 42L)

ardlflex_verify(object)

ardlflex_cusum(object, level = 0.95)

ardlflex_cd(object)

ardlflex_moran(object, wmat = NULL)

ardlflex_symmetry(object, var)

ardlflex_combined(object, vars = NULL, weights = NULL)

ardlflex_rebound(object, var, horizon = 12L, engineering_elasticity = -1)

ardlflex_spillover(object, direct_var, indirect_var, horizon = 12L)

ardlflex_displace(object, var, horizon = 12L)
}
\arguments{
  \item{data}{A \code{data.frame} containing time-series or panel data.}
  \item{var}{Character name of the target variable.}
  \item{timevar}{Character name of the time index variable.}
  \item{panelvar}{Optional character name of the panel identifier variable.}
  \item{maxlags}{Integer maximum augmentation lag order.}
  \item{trend}{Logical; if \code{TRUE}, includes a deterministic linear trend.}
  \item{method}{Unit root method: \code{"adf"}, \code{"za"}, \code{"enet"}, or \code{"cips"}.}
  \item{object}{An object of S3 class \code{"ardlflex"}.}
  \item{bootstrap}{Logical; if \code{TRUE}, computes bootstrap p-values for bounds cointegration.}
  \item{reps}{Integer number of bootstrap replications.}
  \item{seed}{Integer random seed.}
  \item{level}{Numeric confidence level for CUSUM/CUSUMSQ bands.}
  \item{wmat}{Optional numeric \eqn{N \times N} spatial weight matrix.}
  \item{vars}{Optional character vector of regressors to combine.}
  \item{weights}{Optional numeric vector of custom weights for combined effects.}
  \item{horizon}{Integer dynamic horizon.}
  \item{engineering_elasticity}{Numeric baseline engineering elasticity (default \code{-1}).}
  \item{direct_var}{Character name of the direct-effect regressor.}
  \item{indirect_var}{Character name of the indirect-effect regressor.}
}
\value{
A list containing test statistics, p-values, critical bounds, or policy
transmission tables specific to each diagnostic function.
}
\examples{
set.seed(123)
n <- 50
df <- data.frame(t = seq_len(n), x = cumsum(rnorm(n)))
df$y <- 0
for (i in 2:n) df$y[i] <- 0.4 * df$y[i - 1] + 0.5 * df$x[i] + rnorm(1, sd = 0.2)
fit <- ardlflex(df, "y", "x", timevar = "t", lags = 1L, alags = 1L)
ardlflex_bounds(fit)
ardlflex_verify(fit)
}
