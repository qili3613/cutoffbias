\name{check_rule}
\alias{check_rule}
\title{Check that each study fits its stated selection rule}
\usage{
check_rule(fit, draws = 4000, seed = 1)
}
\arguments{
\item{fit}{An object from \code{\link[=correct_cutoff]{correct_cutoff()}}.}

\item{draws}{Simulated studies for each study.}

\item{seed}{Seed of the simulation.}
}
\value{
A data frame with the study, its rule, the reported Youden index,
\code{possible} and the reason in \code{conflict}, the number \code{hits} of simulated
studies at or below the reported index, their share as \code{probability}, and an
exact 95\% interval for the simulation error of that share. The interval takes
the fitted accuracy as known.
}
\description{
Two checks are made for each study that selected its cutoff. The first says
whether its table can come from the stated rule at all, under the search
described in \code{\link[=correct_cutoff]{correct_cutoff()}}. The second gives the simulated share of studies
of the same size with a Youden index at or below the reported one, if the study
used its rule and had the pooled corrected accuracy.
}
\details{
A very low share suggests that the cutoff was not selected by that rule. It can
also mean that the test was weaker in that study, so it is a reason to read the
study again and not to change its label. A share of zero means that no simulated
study was as low, and not that the result is impossible. The share says most
about \code{"youden"} and \code{"corner"}. Under \code{"sensitivity"} the rule does not aim for
a high index, so the first check is the one to read.

Only a table of a continuous score can fail the first check, as a discrete score
can give any table. A table that does not fit may come from tied scores, from a search over fewer
cutoffs or from another rule.
}
\examples{
fit <- correct_cutoff(
  tp = c(18, 25, 40), fp = c(20, 15, 60), fn = c(4, 7, 9), tn = c(80, 95, 240),
  scale = discrete_scale(0, 27, mean = 5, sd = 4), draws = 500
)
check_rule(fit, draws = 500)
}
