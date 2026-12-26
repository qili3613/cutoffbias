\name{discrete_scale}
\alias{discrete_scale}
\alias{continuous_scale}
\title{Describe the score of the test}
\usage{
discrete_scale(min, max, mean, sd)

continuous_scale()
}
\arguments{
\item{min, max}{Lowest and highest possible score, whole numbers.}

\item{mean, sd}{Typical mean and standard deviation of the score in people
without the disease. They describe the normal score before it is rounded and
cut to the range, which is close to the published values unless many people
have the lowest or highest score.}
}
\value{
An object of class \code{cutoff_scale}, for the argument \code{scale} of
\code{\link[=correct_cutoff]{correct_cutoff()}}.
}
\description{
The working model has normal scores with the same spread in people with and
without the disease. A discrete score is a rounded normal score cut to its
range, and a person tests positive at or above the cutoff. A continuous
score needs no further information, as the correction does not depend on its
units.
}
\examples{
discrete_scale(0, 27, mean = 5, sd = 4)
continuous_scale()
}
