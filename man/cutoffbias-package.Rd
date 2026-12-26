\docType{package}
\name{cutoffbias-package}
\alias{cutoffbias}
\alias{cutoffbias-package}
\title{cutoffbias: Correct Pooled Diagnostic Accuracy for Cutoffs Selected in the Study Data}
\description{
Studies of diagnostic tests often report sensitivity and specificity at the cutoff that performed best in their own data. Their sum is then too high on average, and a meta-analysis inherits the error. This package corrects the pooled sensitivity and specificity from the published 2 by 2 tables, the scale of the score, the selection rule and the list of studies that selected their cutoff. The expected error is simulated for each study size under a normal working model and is subtracted at the pooled accuracy. An approximate model-based confidence interval, a large sample formula for the size of the error, and a check of the stated selection rule are included.
}
\seealso{
Useful links:
\itemize{
  \item \url{https://github.com/qili3613/cutoffbias}
  \item Report bugs at \url{https://github.com/qili3613/cutoffbias/issues}
}

}
\author{
\strong{Maintainer}: Qingbin Li \email{qingbin.li@sydney.edu.au} (\href{https://orcid.org/0009-0003-7882-1319}{ORCID}) [copyright holder]

Authors:
\itemize{
  \item Qingbin Li \email{qingbin.li@sydney.edu.au} (\href{https://orcid.org/0009-0003-7882-1319}{ORCID}) [copyright holder]
}

}
\keyword{internal}
