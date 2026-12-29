\name{adaplan_gaussian}
\alias{adaplan_gaussian}
\alias{adaplan_matched}
\alias{adaplan_pch}
\alias{adaplan_dose}
\title{Adaptive sample splitting for a single study design}
\usage{
adaplan_gaussian(
  data,
  known_sd = 1,
  null = 0,
  alternative = "greater",
  columns = NULL,
  ...
)

adaplan_matched(
  data,
  gamma = 1,
  clip = 1,
  statistic = c("huber", "signed_rank"),
  alternative = "pilot",
  columns = NULL,
  ...
)

adaplan_pch(
  studies,
  r = NULL,
  known_sd = 1,
  null = 0,
  alternative = "greater",
  columns = NULL,
  ...
)

adaplan_dose(dz, dr, gamma = 1, columns = NULL, ...)
}
\arguments{
\item{data}{Numeric matrix or data frame of outcomes or paired differences.}

\item{known_sd}{Known positive population SD. For partial conjunction,
supply one common value or a vector in view order. If named, provide
the names of the views and the values will be aligned by name.}

\item{null}{Finite common null boundary in the original measurement units.}

\item{alternative}{Direction of the test. The matched default \code{"pilot"}
uses the sign of the mean difference in the first pilot set.
Partial conjunction requires a prespecified direction, either
\code{"greater"} or \code{"less"}.}

\item{columns}{Optional unique column names. Defaults to every outcome.
For a single wide table, \code{\link[=pch_test]{pch_test()}} takes the names of the view
columns for \strong{one} hypothesis. Name that test in a list to combine
it with other hypotheses. For a list of studies, use outcome names.}

\item{...}{Other \code{\link[=adaplan]{adaplan()}} arguments, such as \code{step}, \code{grid}, \code{seed},
\code{alpha}, \code{shuffle}, or \code{warmup}.}

\item{gamma}{Sensitivity parameter \eqn{\Gamma}{Gamma} in the matched
design, at least one. Supply the bound itself on the odds scale.}

\item{clip}{Prespecified positive clipping scale for Huber scores.}

\item{statistic}{\code{"huber"} or \code{"signed_rank"} for matched differences.}

\item{studies}{List of study matrices or data frames, or an array
indexed by row, outcome and study.}

\item{r}{Minimum number of studies in which the alternative must hold.
Defaults to all studies. Must be at least two.}

\item{dz}{Numeric vector of positive exposure gaps.}

\item{dr}{Matrix or data frame of high-minus-low outcome differences.}
}
\value{
The same \code{adaplan_fit} object as \code{\link[=adaplan]{adaplan()}}.
}
\description{
These functions call \code{\link[=adaplan]{adaplan()}} with the corresponding
\link[=gaussian_test]{test specification}. Use \code{\link[=adaplan]{adaplan()}} directly
to combine several types of hypotheses in one screened set.
}
\examples{
set.seed(7)
y <- matrix(rnorm(160), 80)
identical(adaplan_gaussian(y, seed = 5), adaplan(y, gaussian_test(), seed = 5))
}
