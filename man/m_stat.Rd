\name{m_stat}
\alias{m_stat}
\alias{u_stat}
\alias{mean_tests}
\alias{huber_test}
\alias{signed_rank_test}
\title{M-statistics and U-statistics for adaptive sample splitting}
\usage{
m_stat(
  score,
  null = 0,
  alternative = "greater",
  known_sd = NULL,
  confirm = NULL,
  scale = 1
)

u_stat(
  kernel = NULL,
  degree = 2L,
  null = 0,
  alternative = "greater",
  confirm = NULL,
  scale = 1,
  projection = NULL
)

mean_tests(
  columns,
  null = 0,
  alternative = "greater",
  known_sd = NULL,
  scale = 1
)

huber_test(column, clip = 1, gamma = 1, alternative = "pilot")

signed_rank_test(column, gamma = 1, alternative = "pilot")
}
\arguments{
\item{score}{A column name or a function of a data frame returning a
numeric vector of fixed row scores, one value per independent row.}

\item{null}{Null boundary on the scale of the score or kernel mean.}

\item{alternative}{One of \code{"greater"}, \code{"less"} or \code{"pilot"}. The latter
freezes the sign of the first pilot estimate minus the null (positive
on ties). Matched tests use the first pilot mean of raw differences.}

\item{known_sd}{Fixed positive population SD of an individual score.
Omit for a Student t test with reestimated sample SD.}

\item{confirm}{Optional function called as \code{confirm(data, null, alternative)}
once per retained hypothesis on the confirmatory set. Return a single
unadjusted one-sided p-value or an \code{htest} object. The direction is
resolved to \code{"greater"} or \code{"less"} before the call.}

\item{scale}{Positive fixed unit for pooling effects in the working prior.
The package divides the centered effect and both planning scales by this
number. Estimates and tests stay in original units.}

\item{kernel}{A symmetric, vectorized function with one data frame argument
for each of the \code{degree} positions. Return one finite number per tuple.
The function may be called in batches. Do not use other tuples to
compute a value. Supply exactly one of \code{kernel} and \code{projection}.}

\item{degree}{Order of the U-statistic, an integer of at least two.}

\item{projection}{Optional fast alternative to enumerating tuples. A
function of one data frame returning one number per row. Each must
equal the mean kernel value over all tuples containing that row.
Return uncentered values without a degree multiplier. Use this when
a closed-form expression or efficient algorithm is available.}

\item{columns}{Unique names of numeric columns. Other arguments of
\code{mean_tests()} are shared across the columns.}

\item{column}{Name of a numeric column of ordered paired differences.}

\item{clip}{Fixed positive clipping scale for paired differences.}

\item{gamma}{Sensitivity parameter \eqn{\Gamma}{Gamma} for matched
pairs, at least one.}
}
\value{
A test specification for \code{\link[=adaplan]{adaplan()}}. \code{mean_tests()} returns
a named list of specifications.
}
\description{
Specify a test statistic for each hypothesis and pass the named list
of tests to \code{\link[=adaplan]{adaplan()}}. All hypotheses share one pilot set. The
Bonferroni correction applies to the hypotheses retained by screening.
}
\details{
\strong{M-statistics.} \code{m_stat()} averages independent scores. Each score
depends only on the corresponding row and prespecified constants. With
a known score standard deviation, the confirmatory test uses a Gaussian
reference distribution. Otherwise it uses Student's t distribution.
\code{mean_tests()} constructs one such test per outcome column.

\strong{U-statistics.} \code{u_stat()} averages a symmetric kernel over all
unordered tuples of distinct observations. The estimated sampling
scale is the degree times the sample standard deviation of the mean
kernel contributions for individual rows. The one-sided Gaussian
approximation requires a nondegenerate first projection and a sufficiently
large sample. Direct enumeration is limited to ten million tuples per
set and test. To avoid enumeration, supply \code{projection} and verify it
against the kernel on a small independent example.

\strong{Matched pairs.} \code{huber_test()} averages the paired differences
divided by \code{clip} and truncated to \verb{[-1, 1]}. An outcome with all
pilot differences equal to zero is ineligible at that split.

\code{signed_rank_test()}
averages the sign of the sum of two paired differences over all
distinct pairs of rows. This statistic requires at least four pairs
on each side of the split, nonzero differences and no ties in absolute
value within either set. Both tests use Gaussian sensitivity
calibrations. When \code{gamma} exceeds one, the reference mean depends on
the chosen direction and, for Huber scores, the average absolute score
in the current set.

\strong{User-supplied confirmatory tests.} A \code{confirm} function replaces
only the confirmatory test. AdaPlan still uses a Gaussian approximation
to estimate the reward and continuation values. Use only the supplied
rows and prespecified constants. See \code{\link[=adaplan]{adaplan()}} for the conditions
required for FWER control.
}
\references{
Gui Y, Engelman M, Herd P, Sicinski K, Small D and Ren Z (2026).
\href{https://arxiv.org/abs/2612.44988}{Adaptive sample
splitting for large-scale testing of composite hypotheses}.
arXiv:2612.44988.
}
\examples{
tests <- list(
  gain = m_stat(function(d) d$after - d$before),
  concordance = u_stat(function(a, b)
    sign((a$x - b$x) * (a$y - b$y))),
  robust = huber_test("difference", gamma = 1.2),
  rank = signed_rank_test("difference", alternative = "greater")
)
mean_tests(c("x", "y"), known_sd = 1)
}
