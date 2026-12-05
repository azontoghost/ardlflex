\name{ardlflex_plotting}
\alias{ardlflex_plot}
\alias{ardlflex_export}
\title{Publication-Grade Graphics and Regression Table Export}
\description{
Renders journal-themed base-R figures (dynamic multipliers, forecast fans,
counterfactual panels, nonlinear regime profiles, dot-whisker coefficient
forest plots, named panel group-comparison plots, variance decomposition, Tapio
decoupling zones, and IPCC RCP trajectories) and exports formatted estimation
tables to Markdown, LaTeX, CSV, or HTML.
}
\usage{
ardlflex_plot(x, type = c("multiplier", "fcast", "counterfactual", "regimes",
  "rebound", "spillover", "displace", "cusum", "coef", "groups", "decompose",
  "decouple", "rcp"), var = NULL, horizon = 12L, theme = "default",
  save = NULL, which = "lr", exp_scale = FALSE, ref = NULL, names = NULL,
  group_labels = NULL, history = NULL)

ardlflex_export(models, names = NULL, fmt = c("markdown", "latex", "csv",
  "html"), path = NULL, title = "ARDL-Flex Estimation Results", digits = 3L)
}
\arguments{
  \item{x}{An \code{"ardlflex"} object, list of models, or forecast/diagnostic result.}
  \item{type}{Character plot type.}
  \item{var}{Optional character name of the target regressor.}
  \item{horizon}{Integer dynamic horizon.}
  \item{theme}{Character journal theme: \code{"default"}, \code{"aer"}, \code{"nature"}, \code{"econometrica"}, or \code{"bw"}.}
  \item{save}{Optional file path (PDF/PNG) to save the figure.}
  \item{which}{Character coefficient set for forest plots (\code{"lr"} or \code{"sr"}).}
  \item{exp_scale}{Logical; if \code{TRUE}, exponentiates coefficients.}
  \item{ref}{Optional numeric reference line value.}
  \item{names}{Optional character vector of model labels.}
  \item{group_labels}{Optional named character vector of panel unit labels.}
  \item{history}{Optional list or data.frame of historical observations to prepend to RCP plots.}
  \item{models}{An \code{"ardlflex"} object or list of \code{"ardlflex"} objects.}
  \item{fmt}{Character export format: \code{"markdown"}, \code{"latex"}, \code{"csv"}, or \code{"html"}.}
  \item{path}{Optional output file path.}
  \item{title}{Character table title.}
  \item{digits}{Integer number of decimal digits.}
}
\value{
\code{ardlflex_plot} draws a figure on the active or saved graphics device and
returns \code{invisible(NULL)}. \code{ardlflex_export} returns the formatted
table string (invisibly when \code{path} is supplied).
}
\examples{
set.seed(10)
n <- 50
df <- data.frame(t = seq_len(n), x = cumsum(rnorm(n)))
df$y <- 0
for (i in 2:n) df$y[i] <- 0.4 * df$y[i - 1] + 0.5 * df$x[i] + rnorm(1, sd = 0.2)
fit <- ardlflex(df, "y", "x", timevar = "t", lags = 1L, alags = 1L)
cat(ardlflex_export(fit, fmt = "markdown"))
}
