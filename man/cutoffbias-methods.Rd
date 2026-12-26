\name{cutoffbias-methods}
\alias{cutoffbias-methods}
\alias{print.cutoffbias}
\alias{summary.cutoffbias}
\alias{plot.cutoffbias}
\alias{coef.cutoffbias}
\alias{vcov.cutoffbias}
\alias{confint.cutoffbias}
\title{Methods for a corrected meta-analysis}
\usage{
\method{print}{cutoffbias}(x, digits = 1, ...)

\method{summary}{cutoffbias}(object, digits = 1, ...)

\method{plot}{cutoffbias}(x, ...)

\method{coef}{cutoffbias}(object, ...)

\method{vcov}{cutoffbias}(object, ...)

\method{confint}{cutoffbias}(object, parm, level = object$level, ...)
}
\arguments{
\item{x, object}{An object from \code{\link[=correct_cutoff]{correct_cutoff()}}.}

\item{digits}{Decimal places of the percentages.}

\item{...}{Further graphical arguments for \code{plot()}, otherwise ignored.}

\item{parm}{Which measures to give, by name or number. Both by default.}

\item{level}{Confidence level.}
}
\value{
\code{print()}, \code{summary()} and \code{plot()} return the object invisibly.
}
\description{
\code{print()} shows the pooled results in percent, \code{summary()} adds the
correction of each study, \code{plot()} draws the reported and the corrected
accuracy, \code{coef()} and \code{vcov()} give the corrected estimates and their
covariance matrix, and \code{confint()} gives the model-based interval.
}
\examples{
fit <- correct_cutoff(
  tp = c(18, 25, 40), fp = c(20, 15, 60), fn = c(4, 7, 9), tn = c(80, 95, 240),
  scale = discrete_scale(0, 27, mean = 5, sd = 4), draws = 500
)
summary(fit)
plot(fit)
confint(fit, level = 0.9)
}
