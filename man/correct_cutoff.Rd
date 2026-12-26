\name{correct_cutoff}
\alias{correct_cutoff}
\title{Correct pooled sensitivity and specificity for selected cutoffs}
\usage{
correct_cutoff(
  tp,
  fp,
  fn,
  tn,
  selected = TRUE,
  rule = "youden",
  scale = continuous_scale(),
  study = NULL,
  data = NULL,
  min_sensitivity = 0.9,
  level = 0.95,
  draws = NULL,
  seed = 1,
  cores = 1
)
}
\arguments{
\item{tp, fp, fn, tn}{True positives, false positives, false negatives and true
negatives, one value for each study.}

\item{selected}{\code{TRUE} for each study that selected its cutoff in its own
data, and \code{FALSE} for each study with a cutoff set in advance. One value or
one for each study. By default all studies count as selected, and a column of
\code{data} is used only if it is named here.}

\item{rule}{How the cutoff was selected, as one value or one for each study.
\code{"youden"} maximises the sum of sensitivity and specificity, \code{"corner"}
takes the point nearest perfect accuracy, and \code{"sensitivity"} takes the
highest cutoff with a sensitivity of at least \code{min_sensitivity}. The value of
a preset study is ignored and may be missing.}

\item{scale}{The score of the test, from \code{\link[=discrete_scale]{discrete_scale()}} or
\code{\link[=continuous_scale]{continuous_scale()}}.}

\item{study}{Study names.}

\item{data}{A data frame in which the arguments above are looked up.}

\item{min_sensitivity}{The limit used by the rule \code{"sensitivity"}.}

\item{level}{Confidence level.}

\item{draws}{Simulated studies for each study size and separation, at least 10.
The default is 20,000 for a discrete score. For a continuous score it is
8,000, or 2,000 for a study with more than 200 people.}

\item{seed}{Seed of the simulation. Study number i uses \code{seed + i}, so results
do not depend on \code{cores} but change slightly with the order of the studies.
The state of the random numbers of the session is restored afterwards. With
the Box-Muller generator of \code{\link[=RNGkind]{RNGkind()}} one stored normal value is lost.}

\item{cores}{Number of processes.}
}
\value{
An object of class \code{cutoffbias}, a list with
\describe{
\item{estimates}{Corrected estimates with the model-based interval and the
t interval, and the uncorrected average, as proportions.}
\item{studies}{Reported values, the optimism that was subtracted and the
corrected values of each study. The column \code{conflict} says why a table
cannot come from the stated rule, and is missing if it can.}
\item{covariance}{Covariance matrix behind the model-based interval.}
\item{lowest_slope}{Lower bound for the slope of the average optimism
against the Youden index. A value above -1 means that the correction has
one solution.}
\item{notes}{The warnings of the analysis, which are also printed.}
}
The function stops with an error if the equation for the pooled index has more
than one solution, or if the simulated accuracy of a study cannot be matched to
that index. This can
happen under the rule \code{"sensitivity"} on a score with few possible values, where
the usual cutoff jumps from one score to the next as the test gets better.
}
\description{
Estimates the average sensitivity and specificity that the reported cutoffs
would show in new patients. It uses the published 2 by 2 tables, the scale of
the score, the selection rule and the list of studies that selected their
cutoff. The expected error from selecting the cutoff is simulated for each
study size over a grid of separations between people with and without the
disease. It is read off at the pooled Youden index and subtracted, and the
pooled index solves the resulting equation.
}
\details{
The target is the average accuracy at the cutoffs that the studies used. It
is not the accuracy at one best cutoff, and the interval describes the
studies in the review and not a new clinic. All studies have equal weight.

The scale, the rule and the list of studies that selected their cutoff must
come from the reviewer. Where these are uncertain, repeat the analysis under
each plausible choice and report all of the results. \code{\link[=check_rule]{check_rule()}} helps to
find studies that do not fit their stated rule.

The corrected values of single studies are signed contributions to the
average. They can lie below 0 or above 1 and are not estimates of the accuracy
of that study. They are not cut to the range, as this would bias the average.
}
\section{How the search is simulated}{

Higher scores point to the disease. A discrete score is a normal score with
the stated mean and standard deviation, rounded and cut to its range
afterwards, and the search covers every cutoff from \code{min + 1} to \code{max}. A
continuous search covers every gap between two neighbouring scores and the two
ends, and the cutoff lies midway in the gap on the normal scale. The midpoint
can differ after a change of units that is not linear, such as a logarithm.
Cutoffs whose values differ by less than about 0.00002 are tied, and a tie is
broken at random. If no cutoff of a discrete
score reaches \code{min_sensitivity}, the lowest cutoff is used.
}

\section{What the intervals assume}{

Both intervals are approximate. The model-based interval treats the working
model, the scale, the rule and the list of studies as right. It is a first
order normal approximation. It includes the random error at the selected cutoff.
It leaves out the error from using one common Youden index for all studies, and
the effect of the change in the target from one set of studies to the next on
that index. Bias can stay when accuracy is related to study size,
even if the model is right.

The variance of a preset study uses the pooled accuracy, held between 0.01 and
0.99. With few people or an accuracy near 0 or 1 the interval can be far too
narrow. For two preset studies with five diseased people each and a true
sensitivity of 0.90, the nominal 95\% interval covers the truth in 65\% of cases.
A warning is given when a cell of the summed table holds fewer than 10 people.
No warning is given when one small study with a different accuracy sits among
large ones. Such a study can dominate the variance, and the interval can then be
too narrow as well.

The t interval also contains the differences between studies. It is often too
wide for the target here, but it can be too narrow under the rule
\code{"sensitivity"}.
}

\section{Repeating an analysis}{

\code{update(fit, rule = "corner")} runs the call again with one change. The data must
still be found under the same names, so it fails for a fit that was made inside a
function with data that exist only there.
}

\note{
The example uses few draws to keep it short. Use the default in a real analysis.
}
\examples{
fit <- correct_cutoff(
  tp = c(18, 25, 40), fp = c(20, 15, 60), fn = c(4, 7, 9), tn = c(80, 95, 240),
  selected = c(TRUE, TRUE, FALSE),
  scale = discrete_scale(0, 27, mean = 5, sd = 4), draws = 500
)
fit
}
\references{
Li Q. Selection-induced optimism in diagnostic accuracy
meta-analysis, asymptotic theory and aggregate-data correction. 2026.
Code and results at \doi{10.5281/zenodo.25652442}.
}
