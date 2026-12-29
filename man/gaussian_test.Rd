\name{gaussian_test}
\alias{gaussian_test}
\alias{matched_test}
\alias{pch_test}
\alias{dose_test}
\title{Test specifications for matched designs, Gaussian means and partial conjunction}
\usage{
gaussian_test(columns = NULL, known_sd = 1, null = 0, alternative = "greater")

matched_test(
  columns = NULL,
  statistic = c("huber", "signed_rank"),
  gamma = 1,
  clip = 1,
  alternative = "pilot"
)

pch_test(
  columns = NULL,
  r = NULL,
  known_sd = 1,
  null = 0,
  alternative = "greater"
)

dose_test(exposure, columns = NULL, gamma = 1)
}
\arguments{
\item{columns}{Optional unique column names. Defaults to every outcome.
For a single wide table, \code{\link[=pch_test]{pch_test()}} takes the names of the view
columns for \strong{one} hypothesis. Name that test in a list to combine
it with other hypotheses. For a list of studies, use outcome names.}

\item{known_sd}{Known positive population SD. For partial conjunction,
supply one common value or a vector in view order. If named, provide
the names of the views and the values will be aligned by name.}

\item{null}{Finite common null boundary in the original measurement units.}

\item{alternative}{Direction of the test. The matched default \code{"pilot"}
uses the sign of the mean difference in the first pilot set.
Partial conjunction requires a prespecified direction, either
\code{"greater"} or \code{"less"}.}

\item{statistic}{\code{"huber"} or \code{"signed_rank"} for matched differences.}

\item{gamma}{Sensitivity parameter \eqn{\Gamma}{Gamma} in the matched
design, at least one. Supply the bound itself on the odds scale.}

\item{clip}{Prespecified positive clipping scale for Huber scores.}

\item{r}{Minimum number of studies in which the alternative must hold.
Defaults to all studies. Must be at least two.}

\item{exposure}{Column name or numeric vector of strictly positive
within-pair exposure gaps, in the original row order.}
}
\value{
A test or family specification for \code{\link[=adaplan]{adaplan()}}.
}
\description{
Pass the chosen specification to \code{\link[=adaplan]{adaplan()}} as its \code{tests} argument.
Each outcome defines one hypothesis. In partial conjunction testing,
all studies of the same outcome contribute to a single hypothesis.
}
\details{
\strong{Outcome-wide analysis in matched designs.} For a binary treatment,
supply one row per matched pair and one column of treated-minus-control
differences per outcome. \code{matched_test()} tests the sharp null of no
treatment effect for any unit under the specified sensitivity model.
Choose the Huber M-statistic or the degree-two signed-rank U-statistic.
For the score definitions, see \code{\link[=huber_test]{huber_test()}} and \code{\link[=signed_rank_test]{signed_rank_test()}}.

\strong{Extension to continuous exposures.} For \code{dose_test()}, supply
high-minus-low outcome differences and the positive dose gap for each
pair. The sensitivity bound for pair \eqn{i} is
\eqn{\Gamma^{\Delta Z_i}}{gamma^exposure[i]}. A unit gap recovers
the bound for a binary treatment. The first pilot set determines the
direction from the slope through the origin. After Sens-Val screening
(Bekerman et al., 2026) at level \code{alpha}, a studentized sensitivity
analysis tests the weak null of a nonpositive slope in the chosen
direction. These tests share one exposure and sensitivity bound. Run
them separately from other tests. Only \code{dose_test()} allows missing
outcome differences. It uses the complete pairs for each outcome.

\strong{Composite Gaussian mean testing.} For each outcome,
\code{gaussian_test()} by default tests
\eqn{H_0:\theta \le 0}{H0: mean <= 0} against
\eqn{H_1:\theta > 0}{H1: mean > 0} with known marginal variance one.
Rows are independent and outcomes within each row may be dependent.
No exposure variable is required. Use \code{\link[=mean_tests]{mean_tests()}} for Student t tests
when the marginal variances are unknown.

\strong{Partial conjunction testing.} Supply \eqn{J} independent Gaussian
studies with the same sample size and corresponding outcomes. For each
outcome, \code{pch_test()} tests the null that the specified alternative holds
in fewer than \eqn{r} studies. When \eqn{r = J}, the
combined p-value is the largest one-sided study p-value. More generally,
multiply the r-th smallest p-value by \eqn{J-r+1} and cap the result at
one. The pilot screen uses the same combination rule. AdaPlan fits a
joint prior across studies.
}
\references{
Gui Y, Engelman M, Herd P, Sicinski K, Small D and Ren Z (2026).
\href{https://arxiv.org/abs/2612.44988}{Adaptive sample
splitting for large-scale testing of composite hypotheses}.
arXiv:2612.44988.

Bekerman W, Dalal A, del Ninno C and Small DS (2026). Planning for gold:
Hypothesis screening with split samples for valid powerful testing in
matched observational studies. \emph{Biometrika}, 113(1), asaf078.
\doi{10.1093/biomet/asaf078}.
}
\examples{
set.seed(11)
y <- matrix(rnorm(300), nrow = 100)
z <- matrix(rnorm(300), nrow = 100)
adaplan(y, gaussian_test(), grid = c(20, 40), seed = 8)
adaplan(y, matched_test(gamma = 2), warmup = 0.2,
        grid = c(20, 40), seed = 8)
adaplan(list(site1 = y, site2 = z), pch_test(), grid = c(20, 40), seed = 8)
adaplan(y, dose_test(seq(0.5, 1.5, length.out = 100), gamma = 1.1),
        grid = c(20, 40), seed = 8)
}
