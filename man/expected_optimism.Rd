\name{expected_optimism}
\alias{expected_optimism}
\title{Large sample size of the optimism}
\usage{
expected_optimism(n1, n0, d)
}
\arguments{
\item{n1, n0}{Number of people with and without the disease.}

\item{d}{Separation of the two groups in standard deviations. Each argument has
one value or the same number of values as the others.}
}
\value{
A data frame with the optimism in sensitivity, in specificity and in
their sum, as proportions.
}
\description{
Gives the expected error in sensitivity and in specificity of a study that
maximises the Youden index of a continuous score, with sensitivity and
specificity counted equally. The scores are normal with equal variances and
means \code{d} standard deviations apart.
}
\details{
With \code{f} the common density at the best cutoff and \code{h} the curvature of the
Youden index there, the sum of the two errors is
\eqn{1.3283 \{f (1/n_1 + 1/n_0)\}^{2/3} h^{-1/3}}{1.3283 (f (1/n1 + 1/n0))^(2/3) h^(-1/3)}.
Sensitivity carries the share \eqn{n_0 / (n_1 + n_0)}{n0 / (n1 + n0)}.

The formula is the leading term in large studies. It is too high in small ones,
and it grows without limit as \code{d} goes to zero, so it fails for a test that
hardly separates the groups. A sum above 1 is impossible and gives a warning.

The function covers only the unweighted Youden index. The same share holds in
large samples for a weighted index and for the point nearest perfect accuracy,
under the conditions of the article, and in some cases of a discrete score, but
the sum can differ. A limit on sensitivity needs its own calculation.
\code{\link[=correct_cutoff]{correct_cutoff()}} uses simulation at the actual study size instead.
}
\examples{
expected_optimism(n1 = c(10, 50, 500), n0 = c(90, 450, 4500), d = 1.6)
}
